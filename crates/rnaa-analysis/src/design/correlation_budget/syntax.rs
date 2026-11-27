//! Allocation-free structural bounds for the pinned engine's formula operators.
use crate::metadata::{FrozenColumn, FrozenMetadata};
use anyhow::{Context, Result, bail};
use rnaa_runtime::{Fence, error::Condition};

const MAX_SOURCE: usize = 64 * 1024;
const MAX_DEPTH: usize = 64;

#[derive(Default)]
struct State {
    depth: usize,
    quote: Option<u8>,
    escaped: bool,
}
impl State {
    fn advance(&mut self, byte: u8) -> Result<()> {
        if let Some(quote) = self.quote {
            if self.escaped {
                self.escaped = false;
            } else if byte == b'\\' {
                self.escaped = true;
            } else if byte == quote {
                self.quote = None;
            }
        } else {
            match byte {
                b'\'' | b'"' | b'`' => self.quote = Some(byte),
                b'(' => {
                    self.depth += 1;
                    if self.depth > MAX_DEPTH {
                        bail!("model formula nesting exceeds {MAX_DEPTH}");
                    }
                }
                b')' => {
                    self.depth = self
                        .depth
                        .checked_sub(1)
                        .context("unbalanced model formula parentheses")?;
                }
                _ => {}
            }
        }
        Ok(())
    }
}

pub(super) fn validate_source(formula: &str) -> Result<()> {
    if formula.len() > MAX_SOURCE {
        bail!("model formula exceeds its {MAX_SOURCE} byte source limit");
    }
    let mut state = State::default();
    let mut separators = 0;
    for byte in formula.bytes() {
        if byte == b'~' && state.quote.is_none() {
            separators += 1;
        }
        state.advance(byte)?;
    }
    if separators > 1 {
        bail!("model formula must contain exactly one unquoted '~'");
    }
    if state.depth != 0 || state.quote.is_some() {
        bail!("unbalanced model formula parentheses or quotes");
    }
    Ok(())
}

#[derive(Debug, Clone, Copy)]
pub(super) struct Dimensions {
    pub terms: u128,
    pub columns: u128,
}
impl Dimensions {
    fn atom(columns: u128) -> Self {
        Self {
            terms: 1,
            columns: columns.max(1),
        }
    }
    fn combine(self, other: Self, operator: Op, maximum: u128) -> Result<Self> {
        let calculate = |a: u128, b: u128| -> Option<u128> {
            match operator {
                Op::Add => a.checked_add(b),
                Op::Star => a
                    .checked_add(1)?
                    .checked_mul(b.checked_add(1)?)?
                    .checked_sub(1),
                Op::Colon | Op::In => a.checked_mul(b),
                // Every prefix may be emitted for every product, even when
                // native deduplication later removes repeated terms.
                Op::Slash => a.checked_add(a.checked_mul(b)?),
                _ => None,
            }
        };
        Self {
            terms: calculate(self.terms, other.terms)
                .context("correlation formula term expansion overflow")?,
            columns: calculate(self.columns, other.columns)
                .context("correlation formula column expansion overflow")?,
        }
        .checked(maximum)
    }
    fn checked(self, maximum: u128) -> Result<Self> {
        if self.terms > maximum || self.columns > maximum {
            return Err(Condition::ResourceRefused.with_message(
                "correlation formula expansion exceeds its byte budget before native construction",
            ));
        }
        Ok(self)
    }
}

#[derive(Clone, Copy)]
enum Op {
    Add,
    Power,
    In,
    Star,
    Colon,
    Slash,
    Comma,
}
impl Op {
    fn length(self) -> usize {
        if matches!(self, Self::In) { 4 } else { 1 }
    }
    fn matches(self, input: &str, index: usize, begin: usize) -> bool {
        let byte = input.as_bytes()[index];
        match self {
            Self::Add => {
                matches!(byte, b'+' | b'-')
                    && !input[begin..index]
                        .trim_matches(|c: char| c.is_whitespace() || matches!(c, '+' | '-'))
                        .is_empty()
            }
            Self::Power => byte == b'^',
            Self::In => input[index..].starts_with("%in%"),
            Self::Star => byte == b'*',
            Self::Colon => byte == b':',
            Self::Slash => byte == b'/',
            Self::Comma => byte == b',',
        }
    }
}

fn split(input: &str, op: Op) -> impl Iterator<Item = &str> {
    let (mut index, mut begin, mut done) = (0, 0, false);
    let mut state = State::default();
    std::iter::from_fn(move || {
        if done {
            return None;
        }
        while index < input.len() {
            if state.depth == 0
                && state.quote.is_none()
                && input.is_char_boundary(index)
                && op.matches(input, index, begin)
            {
                let start = begin;
                let end = index;
                index += op.length();
                begin = index;
                return Some(&input[start..end]);
            }
            // The complete source was validated before parsing any substring.
            state
                .advance(input.as_bytes()[index])
                .expect("validated formula substring");
            index += 1;
        }
        done = true;
        Some(&input[begin..])
    })
}

fn strip_groups(mut input: &str) -> &str {
    loop {
        input = input
            .trim()
            .trim_start_matches(|c: char| c.is_whitespace() || matches!(c, '+' | '-'));
        if !input.starts_with('(') {
            return input;
        }
        let mut state = State::default();
        let close = input.bytes().position(|byte| {
            state.advance(byte).expect("validated formula group");
            state.depth == 0 && state.quote.is_none()
        });
        if close != Some(input.len() - 1) {
            return input;
        }
        input = &input[1..input.len() - 1];
    }
}

pub(super) fn bound(
    formula: &str,
    metadata: &FrozenMetadata,
    maximum: u128,
    fence: &Fence<'_>,
) -> Result<(Dimensions, u128)> {
    let (lhs, rhs) = formula
        .split_once('~')
        .context("correlation formula must begin with '~'")?;
    if !lhs.trim().is_empty() || rhs.trim().is_empty() {
        bail!("correlation formula must have a right-hand side and no response");
    }
    let mut names = super::names::FrameNames::new(metadata, fence)?;
    let mut dot = Dimensions {
        terms: metadata.columns.len().max(1) as u128,
        columns: metadata.columns.values().map(width).sum::<u128>().max(1),
    };
    // Native transforms are installed in the frame before dot expansion, even
    // when the dot occurs earlier in the formula. Include every syntactic call;
    // later native deduplication can only reduce this conservative frame.
    let mut state = State::default();
    let bytes = rhs.as_bytes();
    let mut index = 0;
    while index < bytes.len() {
        fence.check()?;
        if state.quote.is_none() && (bytes[index].is_ascii_alphabetic() || bytes[index] == b'_') {
            let start = index;
            index += 1;
            while index < bytes.len()
                && (bytes[index].is_ascii_alphanumeric() || matches!(bytes[index], b'_' | b'.'))
            {
                index += 1;
            }
            let mut open = index;
            while open < bytes.len() && bytes[open].is_ascii_whitespace() {
                open += 1;
            }
            if bytes.get(open) == Some(&b'(') {
                let mut nested = State::default();
                let close = rhs[open..]
                    .bytes()
                    .position(|byte| {
                        nested.advance(byte).expect("validated transform");
                        nested.depth == 0 && nested.quote.is_none()
                    })
                    .context("unbalanced formula transform")?
                    + open;
                let name = &rhs[start..index];
                names.observe_transform(name, &rhs[start..=close])?;
                let size = transform(name, &rhs[open + 1..close], metadata);
                dot = dot.combine(size, Op::Add, maximum)?;
            }
            continue;
        }
        state.advance(bytes[index]).expect("validated formula");
        index += 1;
    }
    let output = expression(rhs, metadata, dot, maximum, fence)?;
    // The native transform frame exists before term selection/subtraction. Its
    // size must be paid for even when those columns never reach the final model.
    let dimensions = Dimensions {
        terms: output.terms.max(dot.terms),
        columns: output.columns.max(dot.columns),
    }
    .checked(maximum)?;
    Ok((dimensions, names.coefficient_bytes()))
}

fn expression(
    input: &str,
    metadata: &FrozenMetadata,
    dot: Dimensions,
    maximum: u128,
    fence: &Fence<'_>,
) -> Result<Dimensions> {
    fence.check()?;
    let input = strip_groups(input);
    // This is the native formula expander's order, not numeric precedence.
    for operator in [Op::Add, Op::Power, Op::In, Op::Star, Op::Colon, Op::Slash] {
        let mut pieces = split(input, operator);
        let first = pieces.next().context("empty correlation formula term")?;
        let Some(second) = pieces.next() else {
            continue;
        };
        let mut result = expression(first, metadata, dot, maximum, fence)?;
        if matches!(operator, Op::Power) {
            if pieces.next().is_some() {
                bail!("formula power requires one integer exponent");
            }
            let exponent = second
                .trim()
                .parse::<u128>()
                .context("formula power requires a positive integer exponent")?;
            if exponent == 0 {
                bail!("formula power must be positive");
            }
            let order = exponent.min(result.terms);
            let power = |base: u128| -> Result<u128> {
                let mut product = 1_u128;
                for _ in 0..order {
                    fence.check()?;
                    product = product
                        .checked_mul(base.checked_add(1).context("formula power overflow")?)
                        .context("correlation formula power expansion overflow")?;
                    if product > maximum {
                        return Err(Condition::ResourceRefused.with_message(
                            "correlation formula power expansion exceeds its byte budget before native construction"
                        ));
                    }
                }
                Ok(product)
            };
            return Dimensions {
                terms: power(result.terms)?,
                columns: power(result.columns)?,
            }
            .checked(maximum);
        }
        for piece in std::iter::once(second).chain(pieces) {
            result = result.combine(
                expression(piece, metadata, dot, maximum, fence)?,
                operator,
                maximum,
            )?;
        }
        return Ok(result);
    }
    if input == "." {
        return dot.checked(maximum);
    }
    if let Some(open) = input.find('(') {
        let body = call_body(input, open)?;
        return transform(input[..open].trim(), body, metadata).checked(maximum);
    }
    Ok(Dimensions::atom(
        metadata
            .columns
            .get(input.trim_matches('`'))
            .map_or(1, width),
    ))
}

fn call_body(input: &str, open: usize) -> Result<&str> {
    let tail = &input[open..];
    let mut state = State::default();
    for (index, byte) in tail.bytes().enumerate() {
        state.advance(byte)?;
        if state.depth == 0 && state.quote.is_none() {
            if index + 1 != tail.len() {
                bail!("invalid trailing syntax after correlation formula transform");
            }
            return Ok(&tail[1..index]);
        }
    }
    bail!("invalid correlation formula transform parentheses or quotes")
}

fn transform(name: &str, body: &str, metadata: &FrozenMetadata) -> Dimensions {
    let polynomial = name.eq_ignore_ascii_case("poly");
    let factor = [
        "factor",
        "ordered",
        "as.factor",
        "as.ordered",
        "droplevels",
        "relevel",
    ]
    .iter()
    .any(|candidate| name.eq_ignore_ascii_case(candidate));
    let columns = if polynomial {
        split(body, Op::Comma)
            .filter_map(|arg| {
                arg.trim()
                    .split_once('=')
                    .map_or(Some(arg.trim()), |(key, value)| {
                        (key.trim() == "degree").then_some(value.trim())
                    })
            })
            .filter_map(|arg| arg.parse::<u32>().ok())
            .filter(|value| (1..=16).contains(value))
            .max()
            .unwrap_or(16) as u128
    } else if factor {
        metadata
            .columns
            .values()
            .map(width)
            .max()
            .unwrap_or(1)
            .max(body.len() as u128)
    } else {
        // Other supported numeric transforms return one derived covariate.
        // Unsupported transforms are still rejected by the native engine.
        1
    };
    Dimensions {
        terms: if polynomial { columns } else { 1 },
        columns,
    }
}

fn width(column: &FrozenColumn) -> u128 {
    match column {
        FrozenColumn::Numeric { .. } => 1,
        FrozenColumn::Factor { levels, .. } => levels.len().max(1) as u128,
    }
}
