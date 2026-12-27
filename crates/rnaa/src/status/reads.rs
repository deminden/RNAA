//! Where the reads of every run went, from trimming to genes.
use anyhow::Result;
use rnaa_storage::Database;
use serde_json::Value;

/// Reads of trimming; mates count separately.
const TRIMMING: [&str; 5] = [
    "reads_before_trimming",
    "dropped_low_quality",
    "dropped_low_complexity",
    "dropped_too_many_n",
    "dropped_too_short",
];
/// Fragments, that is pairs or single reads, as named in `run_info.json`.
const MAPPING: [&str; 9] = [
    "processed",
    "unmapped",
    "mapped",
    "one_gene",
    "several_genes",
    "without_gene",
    "one_transcript",
    "genes_detected",
    "transcripts_detected",
];

/// Print one tab-separated row per run. Unknown values are empty.
pub(crate) fn print(db: &Database) -> Result<()> {
    let fence = db.job_fence();
    let columns = TRIMMING.into_iter().map(str::to_owned);
    let columns = columns.chain(MAPPING.map(|name| match name {
        "genes_detected" | "transcripts_detected" => name.to_owned(),
        _ => format!("fragments_{name}"),
    }));
    let header: Vec<_> = columns.collect();
    println!(
        "run\tstate\t{}\tfragment_length_mean\tfragment_length_sd",
        header.join("\t")
    );
    for run in db.report_runs(&fence)? {
        let mut row = vec![run.run_accession, run.state.as_str().to_owned()];
        match &run.qc {
            Some(qc) => row.extend(
                [
                    qc.reads,
                    qc.low_quality,
                    qc.low_complexity,
                    qc.too_many_n,
                    qc.too_short,
                ]
                .map(|count| count.to_string()),
            ),
            None => row.extend(TRIMMING.map(|_| String::new())),
        }
        let info: Value = match run.quantification {
            Some((_, Some(source))) => source.read_required_json(&fence)?,
            _ => Value::Null,
        };
        let reads = &info["rnaa_quant"]["reads"];
        let text = |value: &Value| match value {
            Value::Null => String::new(),
            value => value.to_string(),
        };
        // Runs counted without a summary still have the first totals.
        let processed = info["n_processed"].as_u64();
        let mapped = info["n_pseudoaligned"].as_u64();
        row.extend(MAPPING.map(|name| {
            match (&reads[name], name) {
                (Value::Null, "processed") => processed.map_or_else(String::new, |n| n.to_string()),
                (Value::Null, "mapped") => mapped.map_or_else(String::new, |n| n.to_string()),
                (Value::Null, "unmapped") => processed
                    .zip(mapped)
                    .and_then(|(processed, mapped)| processed.checked_sub(mapped))
                    .map_or_else(String::new, |n| n.to_string()),
                (Value::Null, "one_transcript") => text(&info["n_unique"]),
                (value, _) => text(value),
            }
        }));
        row.extend(["mean", "sd"].map(|name| text(&reads["fragment_length"][name])));
        println!("{}", row.join("\t"));
    }
    Ok(())
}
