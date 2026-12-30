//! Paired-end runs in which no pair shows how long its fragment is.
use anyhow::Result;
use rnaa_storage::Database;
use serde::Serialize;
use serde_json::{Value, json};
use std::{collections::BTreeMap, path::Path};

const STAGE: &str = "quant";
const EVENT: &str = "fragment length assumed";
pub(crate) const CAUSES: &str = "a mate may hold barcodes, the mates may come from different fragments, or the reads may not be pairs";

/// The length that such a run was counted with.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub(crate) struct Assumed {
    pub mean: f64,
    pub sd: f64,
}

impl Assumed {
    /// From `run_info.json`. Releases before 0.14.2 do not name the length there.
    pub fn of(info: &Value) -> Option<Self> {
        let quant = &info["rnaa_quant"];
        let named = &quant["assumed_fragment_length"];
        let number = |name: &str| named[name].as_f64();
        if let (Some(mean), Some(sd)) = (number("mean"), number("sd")) {
            return Some(Self { mean, sd });
        }
        let observed = quant["fragment_length_hist"].as_array();
        let none = observed.is_none_or(|counts| counts.iter().all(|n| n.as_u64() == Some(0)));
        let paired = quant.is_object() && quant["single_fragment_length"].is_null();
        (paired && none && info["n_pseudoaligned"].as_u64() > Some(0)).then_some(Self {
            mean: rnaa_ingest::quant::ASSUMED_FRAGMENTS.0,
            sd: rnaa_ingest::quant::ASSUMED_FRAGMENTS.1,
        })
    }

    fn from_event(value: &Value) -> Option<Self> {
        Some(Self {
            mean: value["mean"].as_f64()?,
            sd: value["sd"].as_f64()?,
        })
    }
}

/// Warn about a run that was counted now, and keep it for `status`.
pub(crate) fn note(db: &Database, run: &str, run_info: &Path) -> Result<()> {
    let info: Value = serde_json::from_slice(&std::fs::read(run_info)?)?;
    match Assumed::of(&info) {
        Some(Assumed { mean, sd }) => {
            let causes = CAUSES;
            eprintln!(
                "warning: no read pair of {run} shows the length of its fragment, so {mean} \u{b1} {sd} bases were assumed: {causes}"
            );
            db.append_event(STAGE, Some(run), EVENT, json!({"mean": mean, "sd": sd}))
        }
        // Counted again, and this time with lengths.
        None if db.last_event_context(run, STAGE, EVENT)?.is_some() => {
            db.append_event(STAGE, Some(run), EVENT, Value::Null)
        }
        None => Ok(()),
    }
}

/// Runs of the project with an assumed length.
pub(crate) fn all(db: &Database) -> Result<BTreeMap<String, Assumed>> {
    let events = db.last_event_contexts(STAGE, EVENT)?;
    let known = events
        .into_iter()
        .filter_map(|(run, value)| Some((run, Assumed::from_event(&value)?)));
    Ok(known.collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn runs_without_lengths_are_known_also_from_earlier_releases() {
        let info = |quant: Value| json!({"n_pseudoaligned": 9, "rnaa_quant": quant});
        let usual = Some(Assumed {
            mean: 200.0,
            sd: 20.0,
        });
        let named = json!({"assumed_fragment_length": {"mean": 180.0, "sd": 9.0}});
        let given = Some(Assumed {
            mean: 180.0,
            sd: 9.0,
        });
        for (quant, assumed) in [
            (named, given),
            (json!({"fragment_length_hist": null}), usual),
            (json!({"fragment_length_hist": [0, 0]}), usual),
            (json!({"fragment_length_hist": [0, 3]}), None),
            (json!({"single_fragment_length": 200.0}), None),
        ] {
            assert_eq!(Assumed::of(&info(quant)), assumed);
        }
        assert_eq!(Assumed::of(&json!({})), None);
    }
}
