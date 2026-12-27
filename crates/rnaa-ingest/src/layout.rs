//! Use the layout that the reads of a run show, where the settings allow it.
use crate::resolver::{layout_is_set, remote_file_kind};
use anyhow::Result;
use rnaa_storage::{
    Database, Fence, ProjectConfig, RemoteFile, RemoteFileKind, RunRecord, RunState,
    error::find,
    layout::{LayoutAdvice, LayoutChange, LayoutEvidence, LayoutMismatch, LayoutRule},
};

const CHANGED: &str = "library layout taken from the reads";

/// How to give a layout by hand.
pub(crate) const BY_HAND: &str = "add a metadata table with the columns run_accession and library_layout using `rnaa add --metadata FILE`, then run `rnaa resolve`";

/// Reads that cannot be two mates of a fragment.
pub(crate) fn not_mates(run: &str, evidence: LayoutEvidence, reason: &str) -> anyhow::Error {
    LayoutMismatch {
        message: format!(
            "{run} is {evidence}, and {reason}. One of the reads is probably a barcode, a molecular identifier or an index read, not a mate, so RNAA does not pair them. Reads that an archive marks as technical are left out before this comparison"
        ),
        advice: LayoutAdvice {
            evidence,
            suggested_layout: None,
        },
        rule: None,
    }
    .into_error()
}

/// Change the layout of a run that failed because of it, if the settings allow
/// the suggested one and no metadata table gives the layout. The run is ready for
/// another attempt then.
pub fn adopt(
    db: &Database,
    config: &ProjectConfig,
    run: &RunRecord,
    error: &anyhow::Error,
) -> Result<bool> {
    let Some(mismatch) = find::<LayoutMismatch>(error) else {
        return Ok(false);
    };
    let (Some(layout), Some(rule)) = (mismatch.advice.suggested_layout, mismatch.rule) else {
        return Ok(false);
    };
    if !config.extract.layout_mismatch.allows(layout) || layout_is_set(db, run)? {
        return Ok(false);
    }
    let Some(stored) = db.get_run_for_ingest(&run.run_accession)? else {
        return Ok(false);
    };
    if stored.library_layout != run.library_layout {
        return Ok(false);
    }
    let change = LayoutChange {
        rule,
        evidence: mismatch.advice.evidence.clone(),
    };
    let from_archive = matches!(
        rule,
        LayoutRule::TwoReadsPerSpot | LayoutRule::OneReadPerSpot
    ) || rule == LayoutRule::JoinedMates
        && stored
            .remote_files
            .iter()
            .any(|file| file.kind == RemoteFileKind::Sra);
    let files: Vec<RemoteFile> = stored
        .remote_files
        .iter()
        .filter(|file| (file.kind == RemoteFileKind::Sra) == from_archive)
        .map(|file| RemoteFile {
            kind: if from_archive {
                file.kind
            } else {
                remote_file_kind(&file.basename, layout, false)
            },
            layout_change: Some(change.clone()),
            ..file.clone()
        })
        .collect();
    let state = if from_archive {
        RunState::ExtractPending
    } else {
        RunState::Resolved
    };
    db.atomic(|db| {
        db.change_layout(&stored, layout, &files)?;
        db.set_run_state(&run.run_accession, state, None)?;
        db.append_event(
            "extract",
            Some(&run.run_accession),
            CHANGED,
            serde_json::json!({"layout_used": layout.as_str(), "change": change}),
        )
    })?;
    eprintln!(
        "note: {}: using it as {layout} ({}); {}",
        run.run_accession, change.evidence, change.rule
    );
    Ok(true)
}

/// Keep layouts that were taken from the reads when a run is resolved again,
/// while its files are the same. A layout from a metadata table replaces them.
pub(crate) fn keep_changes(db: &Database, runs: &mut [RunRecord], fence: &Fence<'_>) -> Result<()> {
    for run in runs {
        fence.check()?;
        let Some(stored) = db.get_run_for_ingest(&run.run_accession)? else {
            continue;
        };
        let Some(change) = stored.layout_change() else {
            continue;
        };
        let listed = |kept: &RemoteFile| {
            let mut files = run.remote_files.iter();
            files.any(|file| file.url == kept.url && file.md5 == kept.md5)
        };
        if change.evidence.declared_layout != run.library_layout
            || !stored.remote_files.iter().all(listed)
            || layout_is_set(db, run)?
        {
            continue;
        }
        run.metadata
            .entry(RunRecord::DECLARED_LAYOUT.into())
            .or_insert_with(|| run.library_layout.to_string());
        run.library_layout = stored.library_layout;
        run.remote_files = stored.remote_files;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::run_record;
    use rnaa_storage::LibraryLayout;
    use rnaa_storage::config::{LayoutPolicy, MetadataMergeStrategy};

    struct Fixture {
        root: tempfile::TempDir,
        db: Database,
        config: ProjectConfig,
        listed: RunRecord,
    }

    impl Fixture {
        /// A run that is declared single, with an archive and its FASTQ files.
        fn new() -> Result<Self> {
            let root = tempfile::tempdir()?;
            let mut config = ProjectConfig::default();
            config.extract.layout_mismatch = LayoutPolicy::Archive;
            let db = Database::create(root.path(), &config)?;
            let single = LibraryLayout::Single;
            let mut listed = run_record(db.project_id(), "RUN1", single, RunState::ExtractFailed);
            let file = |name: &str, kind| RemoteFile {
                url: format!("https://reads.example/{name}"),
                md5: Some("0".repeat(32)),
                bytes: None,
                kind,
                basename: name.into(),
                layout_change: None,
            };
            listed.remote_files = vec![
                file("RUN1_1.fastq.gz", RemoteFileKind::Fastq),
                file("RUN1_2.fastq.gz", RemoteFileKind::Fastq),
                file("RUN1.sra", RemoteFileKind::Sra),
            ];
            db.upsert_run(&listed)?;
            Ok(Self {
                root,
                db,
                config,
                listed,
            })
        }

        fn set_layout(&self, layout: &str) -> Result<()> {
            let table = self.root.path().join("layouts.tsv");
            std::fs::write(
                &table,
                format!("run_accession\tlibrary_layout\nRUN1\t{layout}\n"),
            )?;
            let strategy = MetadataMergeStrategy::PreferLocal;
            self.db.add_metadata_override(&table, &table, strategy)?;
            Ok(())
        }

        fn stored(&self) -> Result<RunRecord> {
            Ok(self.db.get_run_for_ingest("RUN1")?.unwrap())
        }

        fn resolved_again(&self) -> Result<RunRecord> {
            let mut runs = [self.listed.clone()];
            keep_changes(&self.db, &mut runs, &Fence::never())?;
            let [run] = runs;
            Ok(run)
        }
    }

    fn two_reads() -> anyhow::Error {
        LayoutMismatch {
            message: "two reads".into(),
            advice: LayoutAdvice {
                evidence: LayoutEvidence::new(LibraryLayout::Single)
                    .with_reads([(2, 200), (2, 200)]),
                suggested_layout: Some(LibraryLayout::Paired),
            },
            rule: Some(LayoutRule::TwoReadsPerSpot),
        }
        .into_error()
    }

    #[test]
    fn a_layout_from_the_archive_keeps_the_download_and_survives_resolving() -> Result<()> {
        let f = Fixture::new()?;
        let request = |run: &RunRecord| {
            crate::download::source_request_digest(
                run,
                rnaa_storage::config::DownloadPreference::Sra,
            )
        };
        let before = request(&f.listed)?;
        assert!(adopt(&f.db, &f.config, &f.listed, &two_reads())?);
        let run = f.stored()?;
        assert_eq!(run.library_layout, LibraryLayout::Paired);
        assert_eq!(run.state, RunState::ExtractPending);
        assert_eq!(run.remote_files.len(), 1, "the archive that was looked at");
        assert_eq!(request(&run)?, before);
        let declared =
            f.db.run_metadata_value("RUN1", RunRecord::DECLARED_LAYOUT)?;
        assert_eq!(declared.as_deref(), Some("SINGLE"));

        let again = f.resolved_again()?;
        assert_eq!(again.library_layout, LibraryLayout::Paired);
        assert_eq!(again.remote_files, run.remote_files);
        assert_eq!(again.metadata[RunRecord::DECLARED_LAYOUT], "SINGLE");
        // Another archive needs another look.
        let mut other = [f.listed.clone()];
        other[0].remote_files[2].md5 = Some("1".repeat(32));
        keep_changes(&f.db, &mut other, &Fence::never())?;
        assert_eq!(other[0].library_layout, LibraryLayout::Single);
        Ok(())
    }

    #[test]
    fn a_metadata_table_always_wins() -> Result<()> {
        // Also if it only repeats the declared layout.
        for layout in ["SINGLE", "PAIRED_JOINED"] {
            let f = Fixture::new()?;
            f.set_layout(layout)?;
            assert!(!adopt(&f.db, &f.config, &f.listed, &two_reads())?);
            assert_eq!(f.stored()?, f.listed);
        }
        let f = Fixture::new()?;
        assert!(adopt(&f.db, &f.config, &f.listed, &two_reads())?);
        f.set_layout("SINGLE")?;
        assert_eq!(f.resolved_again()?, f.listed);
        Ok(())
    }

    #[test]
    fn each_policy_allows_its_layouts() -> Result<()> {
        use LibraryLayout::{Paired, PairedJoined, Single};
        for (policy, allowed) in [
            (LayoutPolicy::Fail, &[][..]),
            (LayoutPolicy::Archive, &[Single, Paired]),
            (
                LayoutPolicy::ArchiveAndJoined,
                &[Single, Paired, PairedJoined],
            ),
        ] {
            for layout in [Single, Paired, PairedJoined] {
                assert_eq!(policy.allows(layout), allowed.contains(&layout));
            }
        }
        let mut f = Fixture::new()?;
        f.config.extract.layout_mismatch = LayoutPolicy::Fail;
        assert!(!adopt(&f.db, &f.config, &f.listed, &two_reads())?);
        let error = not_mates("RUN1", LayoutEvidence::new(Single), "");
        f.config.extract.layout_mismatch = LayoutPolicy::ArchiveAndJoined;
        assert!(!adopt(&f.db, &f.config, &f.listed, &error)?);
        Ok(())
    }
}
