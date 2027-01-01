//! The runs that trimming excluded, and why.
use super::*;
use std::path::Path;

/// Print a line for each run that trimming excluded: the limit that it crossed,
/// what became of its reads, and where the report is. Returns the number of
/// runs that are not eligible.
pub(crate) fn report_excluded(
    db: &Database,
    config: &ProjectConfig,
    runs: &[RunRecord],
) -> Result<usize> {
    let blocked = blocked_count(db, config, runs)?;
    if blocked == 0 {
        return Ok(0);
    }
    let accessions = || runs.iter().map(|run| run.run_accession.as_str());
    let mut decisions = db.eligibilities_for(accessions())?;
    decisions.retain(|_, decision| decision.descriptor.state == EligibilityState::Rejected);
    for run in db.report_runs(&db.job_fence())? {
        let Some(decision) = decisions.get(&run.run_accession) else {
            continue;
        };
        eprintln!(
            "excluded: {} after trimming: {}{}",
            run.run_accession,
            why_excluded(decision, run.qc.as_ref()),
            decision
                .descriptor
                .evidence
                .as_ref()
                .map_or_else(String::new, |evidence| format!(
                    " [report: {}]",
                    evidence.report.path
                )),
        );
        if let Some(evidence) = &decision.descriptor.evidence
            && let Some(hint) = short_mate_hint(Path::new(&evidence.report.path))
        {
            eprintln!("note: {}: {hint}", run.run_accession);
        }
    }
    if !decisions.is_empty() {
        eprintln!(
            "note: the limits are under [quant.qc_gate] in rnaa.toml. After changing them run `rnaa qc reevaluate`, which reads the kept reports, and `rnaa quant`"
        );
    }
    Ok(blocked)
}

/// The limits that a run crossed, and what trimming did with its reads.
fn why_excluded(
    decision: &eligibility::StoredEligibility,
    qc: Option<&rnaa_storage::ReportRunQc>,
) -> String {
    let reason = decision.descriptor.reason.as_deref();
    format!(
        "{}{}",
        reason.unwrap_or("no reason was recorded"),
        qc.map_or_else(String::new, |qc| format!(". {}", trimming_rates(qc))),
    )
}

/// The runs that trimming excluded by the present limits, and why. They stay excluded
/// until a limit changes.
pub(crate) fn exclusions(
    db: &Database,
    config: &ProjectConfig,
    runs: &[RunRecord],
) -> Result<BTreeMap<String, String>> {
    if !config.quant.preprocess {
        return Ok(BTreeMap::new());
    }
    let policy = QcPolicy::from_config(config);
    let candidates = qc_candidates(runs).filter(|run| run.state != RunState::QuantDone);
    let mut decisions = db.eligibilities_for(candidates.map(|run| run.run_accession.as_str()))?;
    decisions.retain(|_, decision| {
        decision.descriptor.state == EligibilityState::Rejected
            && decision.descriptor.policy == policy
    });
    if decisions.is_empty() {
        return Ok(BTreeMap::new());
    }
    let reported = db.report_runs(&db.job_fence())?;
    let explained = decisions.into_iter().map(|(run, decision)| {
        let qc = reported
            .iter()
            .find(|reported| reported.run_accession == run)
            .and_then(|reported| reported.qc.as_ref());
        let mut why = why_excluded(&decision, qc);
        if let Some(evidence) = &decision.descriptor.evidence
            && let Some(hint) = short_mate_hint(Path::new(&evidence.report.path))
        {
            why = format!("{why}. {hint}");
        }
        (run, why)
    });
    Ok(explained.collect())
}

/// Name the likely library if one mate of nearly all pairs is only a tag.
fn short_mate_hint(report: &Path) -> Option<String> {
    let report: serde_json::Value = serde_json::from_slice(&std::fs::read(report).ok()?).ok()?;
    let number = |pointer| report.pointer(pointer).and_then(serde_json::Value::as_f64);
    let first = number("/summary/before_filtering/read1_mean_length")?;
    let second = number("/summary/before_filtering/read2_mean_length")?;
    let too_short = number("/filtering_result/too_short_reads")?;
    let reads = number("/summary/before_filtering/total_reads")?;
    if too_short <= reads / 2.0 {
        return None;
    }
    rnaa_ingest::preprocess::short_mate_advice([first, second])
}

/// What trimming did with the reads of a run.
fn trimming_rates(qc: &rnaa_storage::ReportRunQc) -> String {
    let share = |count: u64| 100.0 * count as f64 / qc.reads.max(1) as f64;
    format!(
        "Of {} reads, {:.1}% passed; {:.1}% had low quality, {:.1}% were too short, {:.1}% had too many N, {:.1}% had low complexity",
        qc.reads,
        100.0 * qc.pass_rate,
        share(qc.low_quality),
        share(qc.too_short),
        share(qc.too_many_n),
        share(qc.low_complexity),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_mate_that_is_only_a_barcode_is_named() -> Result<()> {
        let report = |first: u32, second: u32, too_short: u32| -> Result<Option<String>> {
            let file = tempfile::NamedTempFile::new()?;
            let report = serde_json::json!({
                "summary": {"before_filtering": {"total_reads": 1000,
                    "read1_mean_length": first, "read2_mean_length": second}},
                "filtering_result": {"too_short_reads": too_short},
            });
            std::fs::write(file.path(), report.to_string())?;
            Ok(short_mate_hint(file.path()))
        };
        let hint = report(68, 8, 976)?.context("no hint")?;
        assert!(hint.contains("mate 1 has 68") && hint.contains("mate 2 has 8"));
        assert!(hint.contains("the file of mate 1 alone"));
        assert!(report(26, 98, 900)?.is_some_and(|hint| hint.contains("mate 2 alone")));
        assert!(report(76, 76, 976)?.is_none());
        assert!(report(68, 8, 100)?.is_none());
        assert!(short_mate_hint(Path::new("/nonexistent")).is_none());
        Ok(())
    }
}
