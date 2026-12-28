//! Say in terms of the sample table why a design cannot be fitted.
use crate::metadata::{FrozenColumn, FrozenMetadata};
use std::collections::{BTreeMap, BTreeSet};

/// Levels or groups named in a message.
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
            let groups = separate_groups(first.1, second.1);
            let (a, b) = (first.0, second.0);
            // The largest group is the one that the others would have to join.
            let apart = groups.get(1..).filter(|apart| !apart.is_empty())?;
            let mut named = apart
                .iter()
                .take(NAMED)
                .map(|group| {
                    let (one, other) = (list(&group.first), list(&group.second));
                    format!("{a} {one} with {b} {other} ({} of {} samples)", group.samples, first.1.len())
                })
                .collect::<Vec<_>>()
                .join("; ");
            if apart.len() > NAMED {
                named += &format!("; and {} more", apart.len() - NAMED);
            }
            Some(format!(
                "the effects of {a} and {b} cannot be told apart, because these share no {a} or {b} with the other samples: {named}. Leave them out, give them another {a} or {b}, or remove one of the two from the design"
            ))
        })
    })
}

#[derive(Default)]
struct Group<'a> {
    first: BTreeSet<&'a str>,
    second: BTreeSet<&'a str>,
    samples: usize,
}

/// Two factors can be told apart if samples connect all of their levels. Return
/// the connected groups, the largest first.
fn separate_groups<'a>(first: &'a [String], second: &'a [String]) -> Vec<Group<'a>> {
    let mut pairs = BTreeMap::<_, usize>::new();
    for (a, b) in first.iter().zip(second) {
        *pairs.entry((a.as_str(), b.as_str())).or_default() += 1;
    }
    let mut groups: Vec<Group<'_>> = Vec::new();
    for ((a, b), samples) in pairs {
        let mut joined = Group {
            first: BTreeSet::from([a]),
            second: BTreeSet::from([b]),
            samples,
        };
        groups.retain_mut(|group| {
            let connected = group.first.contains(a) || group.second.contains(b);
            if connected {
                joined.first.append(&mut group.first);
                joined.second.append(&mut group.second);
                joined.samples += group.samples;
            }
            !connected
        });
        groups.push(joined);
    }
    groups.sort_by_key(|group| std::cmp::Reverse(group.samples));
    groups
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
            text.contains(": batch '1', '5' with condition 'untreated' (2 of 5 samples). Leave"),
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
