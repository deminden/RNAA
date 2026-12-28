//! Say in terms of the sample table why a design cannot be fitted.
use crate::metadata::{FrozenColumn, FrozenMetadata};
use std::collections::BTreeSet;

/// Levels named in a message.
const NAMED: usize = 5;

/// Whether the formula only adds columns, so that each of them has effects of
/// its own that `explain` can judge before anything is fitted.
pub fn only_adds_columns(formula: &str) -> bool {
    formula
        .trim()
        .strip_prefix('~')
        .is_some_and(|terms| terms.split('+').all(|term| is_name(term.trim())))
}

fn is_name(term: &str) -> bool {
    !term.is_empty()
        && !term.starts_with(|c: char| c.is_ascii_digit())
        && term.chars().all(|c| c.is_ascii_alphanumeric() || c == '_')
}

/// Name a factor with one level, or two factors whose effects no sample separates.
pub fn explain(metadata: &FrozenMetadata) -> Option<String> {
    let factors = metadata
        .columns
        .iter()
        .filter_map(|(name, column)| match column {
            FrozenColumn::Factor { values, levels, .. } => Some((name, values, levels)),
            FrozenColumn::Numeric { .. } => None,
        })
        .collect::<Vec<_>>();
    if let Some((name, _, levels)) = factors.iter().find(|(_, _, levels)| levels.len() == 1) {
        return Some(format!(
            "every sample has {name} '{}', so {name} has no effect to estimate; remove it from the design",
            levels[0]
        ));
    }
    factors.iter().enumerate().find_map(|(index, first)| {
        factors[index + 1..].iter().find_map(|second| {
            let (one, other) = separate_group(first.1, second.1)?;
            let (a, b) = (first.0, second.0);
            Some(format!(
                "{a} {} and {b} {} occur only with each other, so the effects of {a} and {b} cannot be told apart; leave these samples out, give them another {a} or {b}, or remove one of the two from the design",
                list(&one),
                list(&other)
            ))
        })
    })
}

/// Two factors can be told apart if their levels are all connected by samples.
/// Return the levels of the smallest group without a connection to the rest.
fn separate_group<'a>(
    first: &'a [String],
    second: &'a [String],
) -> Option<(BTreeSet<&'a str>, BTreeSet<&'a str>)> {
    let mut groups: Vec<(BTreeSet<&str>, BTreeSet<&str>)> = Vec::new();
    let pairs = first
        .iter()
        .zip(second)
        .map(|(a, b)| (a.as_str(), b.as_str()))
        .collect::<BTreeSet<_>>();
    for (a, b) in pairs {
        let mut joined = (BTreeSet::from([a]), BTreeSet::from([b]));
        groups.retain_mut(|group| {
            let connected = group.0.contains(a) || group.1.contains(b);
            if connected {
                joined.0.append(&mut group.0);
                joined.1.append(&mut group.1);
            }
            !connected
        });
        groups.push(joined);
    }
    if groups.len() < 2 {
        return None;
    }
    groups
        .into_iter()
        .min_by_key(|(one, other)| one.len() + other.len())
}

fn list(levels: &BTreeSet<&str>) -> String {
    let named = levels
        .iter()
        .take(NAMED)
        .map(|level| format!("'{level}'"))
        .collect::<Vec<_>>()
        .join(", ");
    match levels.len().saturating_sub(NAMED) {
        0 => named,
        more => format!("{named} and {more} more"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::metadata::MetadataConfig;

    fn table(rows: &[[&str; 2]]) -> FrozenMetadata {
        let rows = rows
            .iter()
            .map(|row| row.map(str::to_owned).to_vec())
            .collect::<Vec<_>>();
        let headers = ["batch", "condition"].map(str::to_owned);
        let schema = MetadataConfig::default();
        FrozenMetadata::resolve(&headers, &rows, "~ batch + condition", &schema).unwrap()
    }

    #[test]
    fn only_levels_without_any_connection_are_confounded() {
        // A batch with one condition is no problem if others have that condition too.
        let connected = [["1", "ctrl"], ["2", "ctrl"], ["2", "kd"], ["3", "kd"]];
        assert_eq!(explain(&table(&connected)), None);
        let apart = [
            ["1", "untreated"],
            ["5", "untreated"],
            ["2", "ctrl"],
            ["2", "kd"],
            ["3", "ctrl"],
        ];
        let text = explain(&table(&apart)).unwrap();
        assert!(
            text.starts_with("batch '1', '5' and condition 'untreated' occur only"),
            "{text}"
        );
        let same = explain(&table(&[["1", "ctrl"], ["1", "kd"]])).unwrap();
        assert!(same.starts_with("every sample has batch '1'"), "{same}");
    }

    #[test]
    fn interactions_and_models_without_intercept_are_not_judged_early() {
        assert!(only_adds_columns("~ batch + condition"));
        for formula in ["~ 0 + condition", "~ a*b", "~ a + a:b", "~ log(age)", "~ 1"] {
            assert!(!only_adds_columns(formula), "{formula}");
        }
    }
}
