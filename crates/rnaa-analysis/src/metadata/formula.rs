//! Discover metadata references; rsdeseq2 remains the formula syntax validator.
use super::{ColumnType, MetadataConfig};
use anyhow::{Context, Result, bail};
use rnaa_runtime::error::Condition;
use std::collections::BTreeSet;

pub fn variables(
    formula: &str,
    headers: &[String],
    schema: &MetadataConfig,
) -> Result<BTreeSet<String>> {
    let (lhs, rhs) = formula
        .split_once('~')
        .ok_or_else(|| anyhow::anyhow!("design formula must start with '~'"))?;
    if !lhs.trim().is_empty() || rhs.trim().is_empty() {
        bail!("design must have a nonempty right-hand side and no response variable");
    }
    let bytes = rhs.as_bytes();
    let mut i = 0;
    let mut result = BTreeSet::new();
    while i < bytes.len() {
        match bytes[i] {
            b'\'' | b'"' => {
                i = quoted_end(bytes, i).context("unterminated string in design formula")?;
            }
            b'%' if rhs[i..].starts_with("%in%") => i += 4,
            b'0'..=b'9' => i = number_end(bytes, i),
            b'A'..=b'Z' | b'a'..=b'z' | b'_' => {
                let begin = i;
                i = name_end(bytes, i);
                let name = &rhs[begin..i];
                if matches!(bytes.get(after_space(bytes, i)), Some(b'(' | b'=')) {
                    continue;
                }
                if !matches!(name, "TRUE" | "FALSE") {
                    result.insert(name.to_string());
                }
            }
            b'.' if i + 1 < bytes.len() && bytes[i + 1].is_ascii_digit() => {
                i = number_end(bytes, i)
            }
            b'~' => bail!("design formula must contain exactly one unquoted '~'"),
            b'.' => {
                for name in headers {
                    if schema.column(name).is_some_and(|column| {
                        matches!(column.kind, ColumnType::Factor | ColumnType::Numeric)
                    }) {
                        result.insert(name.clone());
                    }
                }
                i += 1;
            }
            byte if !byte.is_ascii() => {
                bail!("design identifiers must use ASCII letters, digits and underscores")
            }
            _ => i += 1,
        }
    }
    let missing = result
        .iter()
        .filter(|name| !headers.contains(name))
        .cloned()
        .collect::<Vec<_>>();
    if !missing.is_empty() {
        return Err(Condition::InvalidInput.with_message(format!(
            "design formula '{formula}' references missing samplesheet columns: {}",
            missing.join(", ")
        )));
    }
    for name in &result {
        let column = schema.column(name).ok_or_else(|| anyhow::anyhow!("undeclared covariate '{name}'; declare metadata.columns.{name}.type as factor or numeric"))?;
        if !matches!(column.kind, ColumnType::Factor | ColumnType::Numeric) {
            bail!("identifier/ignored metadata '{name}' cannot be a model covariate");
        }
    }
    Ok(result)
}

pub(crate) fn quoted_end(bytes: &[u8], start: usize) -> Option<usize> {
    let quote = bytes[start];
    let mut index = start + 1;
    while let Some(&byte) = bytes.get(index) {
        index += 1;
        if byte == quote {
            return Some(index);
        }
        index += usize::from(byte == b'\\');
    }
    None
}

pub(crate) fn name_end(bytes: &[u8], start: usize) -> usize {
    start
        + bytes[start..]
            .iter()
            .take_while(|&&byte| byte.is_ascii_alphanumeric() || matches!(byte, b'_' | b'.'))
            .count()
}

pub(crate) fn after_space(bytes: &[u8], start: usize) -> usize {
    start
        + bytes[start..]
            .iter()
            .take_while(|byte| byte.is_ascii_whitespace())
            .count()
}

fn number_end(bytes: &[u8], mut index: usize) -> usize {
    while index < bytes.len() && (bytes[index].is_ascii_digit() || bytes[index] == b'.') {
        index += 1;
    }
    if index < bytes.len() && matches!(bytes[index], b'e' | b'E') {
        index += 1;
        if index < bytes.len() && matches!(bytes[index], b'+' | b'-') {
            index += 1;
        }
        while index < bytes.len() && bytes[index].is_ascii_digit() {
            index += 1;
        }
    }
    index
}
