use super::*;
use crate::{fastq::gzip_fixture, test_resources};
use rnaa_storage::error::condition;

fn reference_resources(root: &Path, attempt_id: &str) -> Result<ExecutionResources> {
    ExecutionResources::open(
        &test_resources::config(root, 2, 512, 5),
        test_resources::owner(root, "refs", attempt_id, None),
    )
}

fn inspect_test_sources(
    fasta: &Path,
    gtf: &Path,
    config: &RefsConfig,
    context: &ExecutionResources,
    workspace: &Path,
) -> Result<Plan> {
    let copied = tempfile::tempdir_in(workspace)?;
    let fasta_copy = copied.path().join("source.fa");
    let gtf_copy = copied.path().join("source.gtf");
    let plan = Plan::inspect(
        [
            SourceCopy {
                input: &ManifestArtifact::snapshot("REFERENCE_CDNA", fasta)?,
                path: &fasta_copy,
            },
            SourceCopy {
                input: &ManifestArtifact::snapshot("REFERENCE_GTF", gtf)?,
                path: &gtf_copy,
            },
        ],
        config,
        context,
        workspace,
        &Fence::never(),
    )?;
    assert_eq!(std::fs::read(fasta)?, std::fs::read(fasta_copy)?);
    assert_eq!(std::fs::read(gtf)?, std::fs::read(gtf_copy)?);
    Ok(plan)
}

#[test]
fn ambiguity_and_poly_a_normalization_stay_within_the_native_graph_envelope() -> Result<()> {
    let root = tempfile::tempdir()?;
    let fasta = root.path().join("ambiguous.fa");
    let gtf = root.path().join("genes.gtf");
    let text = format!(
        ">tx1\n{}N{}NN{}\n",
        "acgu".repeat(30),
        "TGCA".repeat(30),
        "A".repeat(50)
    );
    std::fs::write(&fasta, text)?;
    std::fs::write(
        &gtf,
        "chr1\ttest\ttranscript\t1\t300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"tx1\";\n",
    )?;
    let context = reference_resources(root.path(), "ambiguity")?;
    let plan = inspect_test_sources(&fasta, &gtf, &RefsConfig::default(), &context, root.path())?;
    assert!(plan.fasta.uncertain_kmers > 0);
    for threads in [1, 2] {
        let report = kallistors::index::build_index_with_report(
            &root.path().join(format!("index-{threads}")),
            std::slice::from_ref(&fasta),
            kallistors::index::IndexBuildOptions {
                threads,
                ..Default::default()
            },
        )
        .map_err(|e| anyhow::anyhow!("{e}"))?;
        assert!(report.kmers as u64 <= plan.fasta.unique_kmers_upper);
        assert!(report.unitigs as u64 <= plan.fasta.unique_kmers_upper);
    }
    Ok(())
}
#[test]
fn full_gzip_sources_unique_cardinality_staging_and_native_shape_agree() -> Result<()> {
    let root = tempfile::tempdir()?;
    let fasta = root.path().join("transcripts.fa.gz");
    let gtf = root.path().join("genes.gtf.gz");
    let sequence = "ACGT".repeat(150);
    let first = format!(">tx1\r\n{sequence}\r\n");
    let second = format!(">tx2\n{}\n", sequence.replace('T', "U"));
    let mut bytes = gzip_fixture(&first)?;
    bytes.extend(gzip_fixture(&second)?);
    std::fs::write(&fasta, bytes)?;
    let annotation = "chr1\ttest\ttranscript\t1\t600\t.\t+\t.\tgene_id \"G1\"; transcript_id \"tx1\";\nchr1\ttest\ttranscript\t1\t600\t.\t+\t.\tgene_id \"G2\"; transcript_id \"tx2\";\n";
    std::fs::write(&gtf, gzip_fixture(annotation)?)?;
    let context = reference_resources(root.path(), "plan")?;
    let config = RefsConfig {
        index_threads: 4,
        ..Default::default()
    };
    let plan = inspect_test_sources(&fasta, &gtf, &config, &context, root.path())?;
    assert_eq!(plan.fasta.transcripts, 2);
    assert_eq!(plan.fasta.bases, 1200);
    assert!(plan.fasta.clean_unique_kmers < 10);
    assert_eq!(plan.fasta.uncertain_kmers, 0);
    assert_eq!(plan.threads, 2);
    let automatic =
        inspect_test_sources(&fasta, &gtf, &RefsConfig::default(), &context, root.path())?;
    assert_eq!(automatic.threads, plan.threads);
    assert_eq!(plan.gtf.rows, 2);
    assert_eq!(plan.stream_fasta, fasta_pipe().is_ok());
    assert_eq!(
        plan.staging_bytes,
        if plan.stream_fasta {
            0
        } else {
            (first.len() + second.len()) as u64
        }
    );
    let plain = root.path().join("decoded.fa");
    plan.write_decoded_fasta(&fasta, File::create(&plain)?, &Fence::never())?;
    let decoded = first + &second;
    assert_eq!(std::fs::read_to_string(&plain)?, decoded);
    let index = root.path().join("reference.index");
    let report = kallistors::index::build_index_with_report(
        &index,
        &[plain],
        super::super::IndexSettings::from_config(&rnaa_storage::ProjectConfig::default())
            .options(2),
    )
    .map_err(|e| anyhow::anyhow!("{e}"))?;
    assert_eq!(report.transcripts, 2);
    assert_eq!(report.kmers as u64, plan.fasta.clean_unique_kmers);
    assert!(std::fs::metadata(index)?.len() <= plan.index_bytes);
    assert!(context.pool().snapshot()?.reservations.is_empty());
    std::fs::write(&fasta, gzip_fixture(decoded.replacen("ACGT", "TCGT", 1))?)?;
    let error = plan
        .write_decoded_fasta(&fasta, io::sink(), &Fence::never())
        .unwrap_err();
    assert_eq!(
        rnaa_storage::error::condition(&error),
        Some(Condition::InputChanged)
    );
    Ok(())
}

#[test]
fn decoded_planning_rejects_same_size_rewrites_before_using_the_result() -> Result<()> {
    let root = tempfile::tempdir()?;
    let gtf = root.path().join("genes.gtf.gz");
    let row = "chr1\ttest\ttranscript\t1\t600\t.\t+\t.\tgene_id \"G1\"; transcript_id \"tx1\";\n";
    std::fs::write(&gtf, gzip_fixture(row)?)?;
    let witness = ManifestArtifact::snapshot("REFERENCE_GTF", &gtf)?;
    let limits = Limits::try_from(&RefsConfig::default())?;
    let fence = &Fence::never();
    let inspect = |path: &Path| {
        SourceCopy {
            input: &witness,
            path,
        }
        .parse(fence, |source| scan_gtf(source, limits, fence))
    };
    let plan = inspect(&root.path().join("original.gtf.gz"))?;
    assert_eq!(plan.rows, 1);
    let changed = gzip_fixture(row.replace("G1", "G2"))?;
    assert_eq!(changed.len() as u64, witness.bytes);
    std::fs::write(&gtf, changed)?;
    let error = inspect(&root.path().join("substituted.gtf.gz")).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    let mapping = root.path().join("tx2gene.tsv");
    let genes = root.path().join("genes.tsv");
    let error = super::super::annotation::build_annotation_tables(
        &gtf,
        &mapping,
        &genes,
        &plan,
        &Fence::never(),
    )
    .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert!(!mapping.exists() && !genes.exists());
    // A syntax error during the scan must not hide a changed source.
    std::fs::write(&gtf, vec![0xff; witness.bytes as usize])?;
    let error = inspect(&root.path().join("malformed.gtf.gz")).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    Ok(())
}

#[test]
fn bounded_decoded_lines_groups_and_cancellation_fail_before_growth() -> Result<()> {
    let root = tempfile::tempdir()?;
    let fasta = root.path().join("fasta");
    std::fs::write(&fasta, ">tx\nACGTACGTACGT\n")?;
    let fence = &Fence::never();
    let mut lines = Lines::from_reader(
        File::open(&fasta)?,
        Limits {
            line: 8,
            decoded: None,
        },
        fence,
    )?;
    let mut line = Vec::new();
    assert!(lines.next(&mut line)?);
    assert_eq!(
        condition(&lines.next(&mut line).unwrap_err()),
        Some(Condition::ResourceRefused)
    );
    let mut lines = Lines::from_reader(
        File::open(&fasta)?,
        Limits {
            line: 64,
            decoded: Some(4),
        },
        fence,
    )?;
    assert!(lines.next(&mut line)?);
    assert_eq!(
        condition(&lines.next(&mut line).unwrap_err()),
        Some(Condition::ResourceRefused)
    );
    use std::{
        sync::atomic::{AtomicUsize, Ordering::Relaxed},
        time::Duration,
    };
    let probes = AtomicUsize::new(0);
    let cancel = || {
        if probes.fetch_add(1, Relaxed) >= 2 {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let fence = &Fence::with_interval(&cancel, Duration::ZERO);
    std::fs::write(&fasta, "A".repeat(1024 * 1024))?;
    let mut lines = Lines::from_reader(
        File::open(&fasta)?,
        Limits {
            line: 1024 * 1024,
            decoded: None,
        },
        fence,
    )?;
    assert_eq!(
        condition(&lines.next(&mut line).unwrap_err()),
        Some(Condition::Cancelled)
    );
    assert!(line.len() <= 64 * 1024);
    assert_eq!(lines.rows, 0);
    Ok(())
}
