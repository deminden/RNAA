//! Fragments of one gene only, by library orientation, from reads to report.
use crate::support::catalog::{generation_head, run_state};
use crate::support::commands::{
    command, json_output, purge_expired_files, success, trash_inputs_now,
};
use crate::support::project::{
    TestProject, configure_project, save_config, write_reference_sources,
};
use crate::support::quant::{fixture_sequence, record_raw};
use anyhow::{Context, Result};
use rnaa_storage::{
    Database, ProjectPaths, QuantArtifacts, RunState,
    generations::OutputGroup,
    util::{Sha256, file_checksum},
};
use std::{fs, path::Path};

const TABLE: &str =
    "gene_id\tunique_forward\tunique_reverse\nANTI\t0\t5\nSENSE\t8\t2\nSILENT\t0\t0\n";

fn reverse_complement(sequence: &str) -> String {
    let complement = |base| match base {
        'A' => 'T',
        'C' => 'G',
        'G' => 'C',
        _ => 'A',
    };
    sequence.chars().rev().map(complement).collect()
}

/// `ANTI` covers the first half of `SENSE` on the other strand. Five reads
/// come from that half in the direction of `SENSE`, three from the other half,
/// and two from there in the other direction. One read is in no gene.
pub(crate) fn setup(root: &Path) -> Result<(ProjectPaths, Database)> {
    let (paths, db, mut config) = TestProject::new(root)
        .with_runs(1, "fixture", RunState::Verified, |_| {})
        .parts_with_config();
    let mut random = 977;
    let sense = fixture_sequence(1200, &mut random);
    let silent = fixture_sequence(700, &mut random);
    let fasta = format!(
        ">sense.1\n{sense}\n>anti.1\n{}\n>silent.1\n{silent}\n",
        reverse_complement(&sense[..600])
    );
    let gtf = [("SENSE", "sense"), ("ANTI", "anti"), ("SILENT", "silent")].map(|(gene, tx)| {
        format!("chr1\tx\ttranscript\t1\t600\t.\t+\t.\tgene_id \"{gene}.4\"; transcript_id \"{tx}.1\";\n")
    });
    write_reference_sources(root, &mut config, &fasta, &gtf.concat());
    config.resources.pool_root = root.join("resources").display().to_string();
    config.resources.disk_headroom_mb = 64;
    config.refs.index_k = 21;
    save_config(&paths, &db, &config);

    let mut reads = vec![sense[100..200].to_owned(); 5];
    reads.extend(vec![sense[700..800].to_owned(); 3]);
    reads.extend(vec![reverse_complement(&sense[900..1000]); 2]);
    reads.push(fixture_sequence(100, &mut random));
    let raw = paths.raw_run_dir("RUN1").join("reads.fastq");
    fs::create_dir_all(raw.parent().context("raw directory")?)?;
    let quality = "I".repeat(100);
    let records = reads
        .iter()
        .map(|read| format!("@r\n{read}\n+\n{quality}\n"));
    fs::write(&raw, records.collect::<String>())?;
    record_raw(&db, "RUN1", &raw);
    success(root, &["refs", "prepare"]);
    Ok((paths, db))
}

pub(crate) fn files(paths: &ProjectPaths, db: &Database) -> Result<QuantArtifacts> {
    let paths = paths.with_generation_heads(db)?;
    Ok(QuantArtifacts::for_run(&paths, "RUN1"))
}

fn aligned(files: &QuantArtifacts) -> u64 {
    let info: serde_json::Value = crate::support::tables::read_json(&files.run_info_json);
    info["n_pseudoaligned"].as_u64().unwrap()
}

#[test]
fn unique_counts_separate_overlapping_genes_and_keep_the_abundances() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (paths, db) = setup(root.path())?;
    success(root.path(), &["quant"]);
    let plain = files(&paths, &db)?;
    assert!(!plain.unique_counts.exists());
    let abundance = file_checksum::<Sha256>(&plain.abundance_h5)?;
    assert_eq!(aligned(&plain), 10);

    let output = command(root.path(), &["quant", "--unique-counts"]);
    let message = String::from_utf8(output.stderr)?;
    assert!(output.status.success(), "{message}");
    assert!(
        message.contains("quantified runs without unique counts: 1."),
        "{message}"
    );
    let counted = files(&paths, &db)?;
    assert_eq!(fs::read_to_string(&counted.unique_counts)?, TABLE);
    assert_eq!(file_checksum::<Sha256>(&counted.abundance_h5)?, abundance);
    let manifest: serde_json::Value = crate::support::tables::read_json(&counted.manifest_path);
    let summary = &manifest["parameters"]["unique_counts"];
    for (key, expected) in [
        ("fragments_processed", 11),
        ("pseudoaligned_forward", 8),
        ("pseudoaligned_reverse", 7),
        ("unique_forward", 8),
        ("unique_reverse", 7),
    ] {
        assert_eq!(summary[key], expected, "{key}");
    }

    // The counts serve requests with and without the table.
    let head = generation_head(&db, OutputGroup::Quant, "RUN1");
    success(root.path(), &["quant", "--unique-counts"]);
    success(root.path(), &["quant"]);
    assert_eq!(generation_head(&db, OutputGroup::Quant, "RUN1"), head);

    let lineage = json_output(root.path(), &["lineage", "--group", "quant", "--verify"]);
    let table = &lineage["generations"][0]["unique_counts"];
    assert_eq!(
        table["checksum"],
        file_checksum::<Sha256>(&counted.unique_counts)?
    );
    success(root.path(), &["report", "--project"]);
    let report = fs::read_to_string(root.path().join("reports/project.md"))?;
    assert!(report.contains("| 53.3% / 46.7% |"), "{report}");
    Ok(())
}

#[test]
fn a_named_number_of_bootstraps_counts_runs_without_them_again() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (paths, db) = setup(root.path())?;
    success(root.path(), &["quant", "--bootstraps", "0"]);
    let plain = files(&paths, &db)?;
    let abundance = file_checksum::<Sha256>(&plain.abundance_h5)?;
    assert!(!plain.bootstrap_summary.exists() && plain.classes.exists());
    // The default does not repeat anything.
    let head = generation_head(&db, OutputGroup::Quant, "RUN1");
    success(root.path(), &["quant"]);
    assert_eq!(generation_head(&db, OutputGroup::Quant, "RUN1"), head);

    let samples = |files: &QuantArtifacts| {
        let info: serde_json::Value = crate::support::tables::read_json(&files.run_info_json);
        info["n_bootstraps"].as_u64().unwrap()
    };
    for number in ["5", "7"] {
        success(root.path(), &["quant", "--bootstraps", number]);
        let counted = files(&paths, &db)?;
        assert_eq!(samples(&counted).to_string(), number);
        assert!(counted.bootstrap_summary.exists() && !counted.bootstraps.exists());
        assert_eq!(file_checksum::<Sha256>(&counted.abundance_h5)?, abundance);
        let head = generation_head(&db, OutputGroup::Quant, "RUN1");
        success(root.path(), &["quant", "--bootstraps", number]);
        success(root.path(), &["quant"]);
        assert_eq!(generation_head(&db, OutputGroup::Quant, "RUN1"), head);
    }
    Ok(())
}

#[test]
fn samples_from_the_classes_are_those_that_come_with_the_counts() -> Result<()> {
    // The strand filter and the reads of both orientations have parts of their own in the file.
    for arguments in [
        &["quant"][..],
        &["quant", "--strand", "reverse"],
        &["quant", "--strand", "auto", "--unique-counts"],
        &["quant", "--strand", "forward", "--unique-counts"],
    ] {
        let root = tempfile::tempdir()?;
        let (paths, db) = setup(root.path())?;
        configure_project(&paths, &db, |config| config.quant.keep_bootstraps = true);
        let mut exported = Vec::new();
        for (name, extra) in [("plain", &[][..]), ("drawn", &["--bootstraps", "21"])] {
            success(root.path(), &[arguments, extra].concat());
            let directory = root.path().join(name);
            let text = directory.to_str().unwrap();
            success(root.path(), &["export", "--per-run", text]);
            let run = directory.join("RUN1");
            assert_eq!(run.join("bootstraps.h5").exists(), !extra.is_empty());
            let elsewhere = tempfile::tempdir()?;
            success(
                elsewhere.path(),
                &["export", "--kallisto", text, "--bootstraps", "21"],
            );
            let file = hdf5_pure::File::open(run.join("bootstraps.h5"))?;
            let mut values = vec![
                file.dataset("est_counts")?.read::<f64>()?,
                file.dataset("aux/eff_lengths")?.read::<f64>()?,
            ];
            for draw in 0..21 {
                values.push(
                    file.dataset(&format!("bootstrap/bs{draw}"))?
                        .read::<f64>()?,
                );
            }
            assert!(file.dataset("bootstrap/bs21").is_err());
            exported.push((values, fs::read(run.join("abundance.h5"))?));
        }
        assert!(exported[0] == exported[1], "{arguments:?}");
    }
    Ok(())
}

#[test]
fn read_summaries_tell_where_reads_went() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (paths, db) = setup(root.path())?;
    success(root.path(), &["quant"]);
    let quantified = files(&paths, &db)?;
    let summary = |files: &QuantArtifacts| {
        let info: serde_json::Value = crate::support::tables::read_json(&files.run_info_json);
        info["rnaa_quant"]["reads"].clone()
    };
    // Both genes explain the five reads from the overlap.
    let expected = [
        ("processed", 11),
        ("unmapped", 1),
        ("mapped", 10),
        ("one_gene", 5),
        ("several_genes", 5),
        ("without_gene", 0),
        ("one_transcript", 5),
        ("genes_detected", 2),
        ("transcripts_detected", 2),
    ];
    let compact = summary(&quantified);
    for (key, count) in expected {
        assert_eq!(compact[key], count, "{key}");
    }
    assert!(compact.get("transcripts_per_fragment").is_none());

    let table = String::from_utf8(command(root.path(), &["status", "--reads"]).stdout)?;
    let rows: Vec<Vec<_>> = table
        .lines()
        .map(|line| line.split('\t').collect())
        .collect();
    assert_eq!(rows.len(), 2, "{table}");
    let value = |name: &str| {
        let column = rows[0].iter().position(|column| *column == name);
        rows[1][column.unwrap_or_else(|| panic!("no {name} in {table}"))]
    };
    assert_eq!(value("run"), "RUN1");
    assert_eq!(value("fragments_unmapped"), "1");
    assert_eq!(value("fragments_several_genes"), "5");
    assert_eq!(value("dropped_low_quality"), "");
    success(root.path(), &["report", "--project"]);
    let report = fs::read_to_string(root.path().join("reports/project.md"))?;
    assert!(report.contains("| 45.5% / 45.5% |"), "{report}");

    // The setting only concerns new counts.
    let head = generation_head(&db, OutputGroup::Quant, "RUN1");
    success(root.path(), &["quant", "--read-summary", "full"]);
    assert_eq!(generation_head(&db, OutputGroup::Quant, "RUN1"), head);
    success(
        root.path(),
        &["quant", "--unique-counts", "--read-summary", "full"],
    );
    let full = summary(&files(&paths, &db)?);
    assert_eq!(full["one_gene"], 5);
    let bins = &full["transcripts_per_fragment"];
    assert_eq!(
        (&bins[0]["from"], &bins[0]["fragments"]),
        (&1.into(), &5.into())
    );
    assert_eq!(
        (&bins[1]["to"], &bins[1]["fragments"]),
        (&2.into(), &5.into())
    );
    assert!(full["top_genes_share"][0]["share"].as_f64().unwrap() > 0.4);
    success(
        root.path(),
        &["quant", "--strand", "forward", "--read-summary", "none"],
    );
    assert!(summary(&files(&paths, &db)?).is_null());
    Ok(())
}

#[test]
fn explicit_strands_filter_reads_by_library_orientation() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (paths, db) = setup(root.path())?;
    for (strand, expected) in [("forward", 8), ("reverse", 7), ("unstranded", 10)] {
        success(root.path(), &["quant", "--strand", strand]);
        let plain = files(&paths, &db)?;
        assert_eq!(aligned(&plain), expected, "{strand}");
        let abundance = file_checksum::<Sha256>(&plain.abundance_h5)?;
        success(
            root.path(),
            &["quant", "--strand", strand, "--unique-counts"],
        );
        let counted = files(&paths, &db)?;
        assert_eq!(aligned(&counted), expected, "{strand}");
        assert_eq!(
            fs::read_to_string(&counted.unique_counts)?,
            TABLE,
            "{strand}"
        );
        assert_eq!(file_checksum::<Sha256>(&counted.abundance_h5)?, abundance);
    }
    Ok(())
}

#[test]
fn counts_without_available_reads_stay_valid_when_the_option_is_turned_on() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (paths, db) = setup(root.path())?;
    success(root.path(), &["quant"]);
    let head = generation_head(&db, OutputGroup::Quant, "RUN1");
    trash_inputs_now(root.path(), "fastq");
    purge_expired_files(root.path(), 1);
    assert!(!paths.raw_run_dir("RUN1").join("reads.fastq").exists());
    command(root.path(), &["quant", "--unique-counts"]);
    assert_eq!(run_state(&db, "RUN1"), RunState::QuantDone);
    assert_eq!(generation_head(&db, OutputGroup::Quant, "RUN1"), head);
    Ok(())
}
