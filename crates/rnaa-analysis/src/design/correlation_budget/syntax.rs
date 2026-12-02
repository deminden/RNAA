//! Allocation-free structural bounds for the pinned engine's formula operators.
use crate::metadata::{
    FrozenColumn, FrozenMetadata,
    formula::{after_space, name_end, quoted_end},
};
use anyhow::{Context, Result, bail};
use rnaa_runtime::{Fence, error::Condition};

const MAX_SOURCE: usize = 64 * 1024;
const MAX_DEPTH: usize = 64;

#[derive(Default)]
struct Scan {
    next: usize,
    depth: usize,
}
impl Scan {
    fn advance(&mut self, bytes: &[u8]) -> Result<Option<(usize, u8)>> {
        while let Some(&byte) = bytes.get(self.next) {
            let index = self.next;
            self.next += 1;
            match byte {
                b'\'' | b'"' | b'`' => {
                    self.next = quoted_end(bytes, index)
                        .context("unbalanced model formula parentheses or quotes")?;
                    continue;
                }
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
            return Ok(Some((index, byte)));
        }
        Ok(None)
    }
}

fn group_close(input: &str) -> Result<Option<usize>> {
    let mut scan = Scan::default();
    while let Some((index, _)) = scan.advance(input.as_bytes())? {
        if scan.depth == 0 {
            return Ok(Some(index));
        }
    }
    Ok(None)
}

pub(super) fn validate_source(formula: &str) -> Result<()> {
    if formula.len() > MAX_SOURCE {
        bail!("model formula exceeds its {MAX_SOURCE} byte source limit");
    }
    let mut scan = Scan::default();
    let mut separators = 0;
    while let Some((_, byte)) = scan.advance(formula.as_bytes())? {
        separators += usize::from(byte == b'~');
    }
    if separators > 1 {
        bail!("model formula must contain exactly one unquoted '~'");
    }
    if scan.depth != 0 {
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
    let (mut begin, mut done) = (0, false);
    let mut scan = Scan::default();
    std::iter::from_fn(move || {
        if done {
            return None;
        }
        while let Some((index, _)) = scan
            .advance(input.as_bytes())
            .expect("validated formula substring")
        {
            if scan.depth == 0 && input.is_char_boundary(index) && op.matches(input, index, begin) {
                let start = begin;
                scan.next = index + op.length();
                begin = scan.next;
                return Some(&input[start..index]);
            }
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
        if group_close(input).expect("validated formula group") != Some(input.len() - 1) {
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
    let mut scan = Scan::default();
    let bytes = rhs.as_bytes();
    while let Some((start, byte)) = scan.advance(bytes)? {
        fence.check()?;
        if !byte.is_ascii_alphabetic() && byte != b'_' {
            continue;
        }
        scan.next = name_end(bytes, start);
        let open = after_space(bytes, scan.next);
        if bytes.get(open) == Some(&b'(') {
            let close = group_close(&rhs[open..])?.context("unbalanced formula transform")? + open;
            let name = &rhs[start..scan.next];
            names.observe_transform(name, &rhs[start..=close])?;
            dot = dot.combine(
                transform(name, &rhs[open + 1..close], metadata),
                Op::Add,
                maximum,
            )?;
        }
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
    let close = group_close(tail)?
        .context("invalid correlation formula transform parentheses or quotes")?;
    if close + 1 != tail.len() {
        bail!("invalid trailing syntax after correlation formula transform");
    }
    Ok(&tail[1..close])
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
