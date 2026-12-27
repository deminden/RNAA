//! FASTQ files from ENA in place of an archive whose spots lack reads.
use super::*;
use crate::extract::IncompleteSpot;
use rnaa_storage::model::{LibraryLayout, RemoteFileKind};

const STAGE: &str = "download";
const MESSAGE: &str = "archive with incomplete spots replaced by FASTQ";
const ENA: &str = "https://www.ebi.ac.uk/ena/portal/api/filereport";

#[derive(serde::Serialize, serde::Deserialize)]
struct Replacement {
    /// Address of the archive that lacks reads.
    archive: String,
    reason: String,
}

/// The files of a run that hold its complete reads. ENA puts reads without
/// their mate into a third file, which is left out.
fn complete_reads(run: &RunRecord) -> Option<Vec<RemoteFile>> {
    let kinds: &[RemoteFileKind] = match run.library_layout {
        LibraryLayout::Paired => &[RemoteFileKind::FastqR1, RemoteFileKind::FastqR2],
        LibraryLayout::Single => &[RemoteFileKind::Fastq],
        _ => return None,
    };
    kinds
        .iter()
        .map(|kind| {
            let mut files = run.remote_files.iter().filter(|file| file.kind == *kind);
            files.next().filter(|_| files.next().is_none()).cloned()
        })
        .collect()
}

fn archive(run: &RunRecord) -> Option<&RemoteFile> {
    run.remote_files
        .iter()
        .find(|file| file.kind == RemoteFileKind::Sra)
}

/// Spots that ENA counted when it wrote its files.
pub(crate) fn ena_spots(db: &Database, run: &str) -> Result<Option<u64>> {
    if let Some(count) = db.run_metadata_value(run, "read_count")? {
        return Ok(count.parse().ok());
    }
    let mut url = reqwest::Url::parse(ENA)?;
    url.query_pairs_mut()
        .append_pair("accession", run)
        .append_pair("result", "read_run")
        .append_pair("format", "json")
        .append_pair("fields", "read_count");
    let body = crate::metadata_http_client()?
        .get(url)
        .send()
        .and_then(reqwest::blocking::Response::error_for_status)
        .and_then(reqwest::blocking::Response::text)
        .context("cannot ask ENA for the read count of the run")?;
    let rows: Vec<serde_json::Value> = serde_json::from_str(&body).unwrap_or_default();
    Ok(rows
        .first()
        .and_then(|row| row["read_count"].as_str()?.parse().ok()))
}

/// Select the FASTQ files of a run whose archive lacks reads, if ENA has them and
/// made them from the same number of spots. Return what to tell the user.
pub fn replace_incomplete_archive(
    db: &Database,
    run: &str,
    problem: &IncompleteSpot,
) -> Result<Option<String>> {
    let Some(stored) = db.get_run_for_ingest(run)? else {
        return Ok(None);
    };
    let (Some(files), Some(archive)) = (complete_reads(&stored), archive(&stored)) else {
        return Ok(None);
    };
    let spots = ena_spots(db, run)?;
    if spots != Some(problem.total) {
        tracing::warn!(run, ena = ?spots, archive = problem.total, "the FASTQ files at ENA describe another number of spots than the archive, so they do not replace it");
        return Ok(None);
    }
    let replacement = Replacement {
        archive: archive.url.clone(),
        reason: format!(
            "using the FASTQ files from ENA instead of the archive, without reads that lack their mate: {problem}"
        ),
    };
    db.atomic(|db| {
        db.set_remote_files(run, &files)?;
        db.set_run_state(run, RunState::Resolved, None)?;
        db.append_event(
            STAGE,
            Some(run),
            MESSAGE,
            serde_json::to_value(&replacement)?,
        )
    })?;
    Ok(Some(replacement.reason))
}

fn replacement(db: &Database, run: &str) -> Result<Option<Replacement>> {
    let context = db.last_event_context(run, STAGE, MESSAGE)?;
    Ok(context.and_then(|context| serde_json::from_value(context).ok()))
}

/// Why this run does not use its archive, if that was found while decoding it.
pub(super) fn replacement_reason(db: &Database, run: &RunRecord) -> Result<Option<String>> {
    if archive(run).is_some() {
        return Ok(None);
    }
    Ok(replacement(db, &run.run_accession)?.map(|replacement| replacement.reason))
}

/// Keep the choice when the run is resolved again and its archive is the same.
pub(crate) fn keep_replacements(db: &Database, runs: &mut [RunRecord]) -> Result<()> {
    for run in runs {
        if let Some(listed) = archive(run)
            && let Some(replacement) = replacement(db, &run.run_accession)?
            && replacement.archive == listed.url
            && let Some(files) = complete_reads(run)
        {
            run.remote_files = files;
        }
    }
    Ok(())
}

#[cfg(test)]
#[test]
fn a_replaced_archive_stays_replaced_until_another_one_is_listed() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let file = |name: &str, kind| RemoteFile {
        url: format!("https://reads.example/{name}"),
        md5: None,
        bytes: None,
        kind,
        basename: name.into(),
        layout_change: None,
    };
    let mut run = crate::test_support::run_record(
        db.project_id(),
        "RUN1",
        LibraryLayout::Paired,
        RunState::ExtractFailed,
    );
    run.remote_files = vec![
        file("RUN1_1.fastq.gz", RemoteFileKind::FastqR1),
        file("RUN1_2.fastq.gz", RemoteFileKind::FastqR2),
        file("RUN1.fastq.gz", RemoteFileKind::Fastq),
        file("RUN1.sra", RemoteFileKind::Sra),
    ];
    run.metadata.insert("read_count".into(), "9".into());
    db.upsert_run(&run)?;
    let problem = IncompleteSpot::one_mate(5, 9);
    let other = IncompleteSpot::one_mate(5, 10);
    assert!(replace_incomplete_archive(&db, "RUN1", &other)?.is_none());
    let reason = replace_incomplete_archive(&db, "RUN1", &problem)?.unwrap();
    let stored = db.get_run_for_ingest("RUN1")?.unwrap();
    assert_eq!(stored.remote_files, run.remote_files[..2]);
    assert_eq!(stored.state, RunState::Resolved);
    let choice = SourceChoice::recorded(&db, &stored, DownloadPreference::Sra)?;
    assert_eq!(choice.used, DownloadPreference::Fastq);
    assert_eq!(choice.reason, Some(reason));

    // ENA lists the same archive again, and later a new one.
    let mut resolved = [run.clone(), run];
    resolved[1].remote_files[3].url += "?version=2";
    let newer = resolved[1].clone();
    keep_replacements(&db, &mut resolved)?;
    assert_eq!(resolved[0].remote_files, stored.remote_files);
    assert_eq!(resolved[1].remote_files, newer.remote_files);
    Ok(())
}
