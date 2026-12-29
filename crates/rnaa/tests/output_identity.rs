//! Output-identity guard for refactoring.
//!
//! A complete tiny pipeline (synthetic paired-end reads -> quantification ->
//! DESeq2 -> correlation with modules -> dense Spearman correlation) must
//! reproduce committed digests of every scientific output. Digests are taken
//! over exported tables, i.e. decoded values and labels, so container layout
//! and metadata changes do not matter.
//!
//! Every platform checks the same rounded and exact table digests.
//!
//! A work package that is allowed to change numbers regenerates the file with
//! `RNAA_UPDATE_OUTPUT_IDENTITY=1 cargo test -p rnaa --test it output_identity`
//! in the same commit and says why.
//! Set `RNAA_OUTPUT_IDENTITY_BINARY` to verify a separately built executable.
use anyhow::{Context, Result, bail};
use rnaa_bench::{setup, synth};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

const EXPECTED: &str = "tests/output_identity/expected.json";
type Digests = BTreeMap<String, String>;

#[derive(Default, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct Identity {
    exact: Digests,
    rounded: Digests,
}

impl Identity {
    fn observe(tables: &BTreeMap<String, String>) -> Self {
        let mut observed = Self::default();
        for (name, text) in tables {
            observed.exact.insert(name.clone(), digest(text, false));
            observed.rounded.insert(name.clone(), digest(text, true));
        }
        observed
    }

    fn compare(&self, observed: &Self) -> Vec<String> {
        let mut problems = Vec::new();
        compare("rounded", &observed.rounded, &self.rounded, &mut problems);
        compare("exact", &observed.exact, &self.exact, &mut problems);
        problems
    }
}

/// Quantification exports are grouped by generation ID, which is random;
/// name them by run instead.
fn generation_runs(project: &Path) -> Result<BTreeMap<String, String>> {
    let db = rnaa_storage::Database::open(project)?;
    Ok(db
        .generation_heads_for_group(rnaa_storage::generations::OutputGroup::Quant)?
        .into_iter()
        .map(|head| (head.generation_id, head.subject))
        .collect())
}

/// Run `rnaa export` and return every exported table, keyed by a stable name.
fn export(
    binary: &Path,
    project: &Path,
    label: &str,
    tables: &mut BTreeMap<String, String>,
) -> Result<()> {
    let runs = generation_runs(project)?;
    for what in ["all", "transcripts"] {
        let stdout = setup::rnaa(
            binary,
            project,
            &["export", "--format", "tsv", "--what", what],
        )?;
        for line in stdout.lines() {
            let Some((_, path)) = line.split_once('\t') else {
                continue;
            };
            let path = PathBuf::from(path);
            if !path.is_dir() {
                continue;
            }
            for entry in walk(&path)? {
                if entry
                    .extension()
                    .is_some_and(|extension| extension == "tsv")
                {
                    let mut relative = entry.strip_prefix(&path)?.display().to_string();
                    for (generation, run) in &runs {
                        relative = relative.replace(generation.as_str(), run);
                    }
                    let text = fs::read_to_string(&entry)
                        .with_context(|| format!("failed to read {}", entry.display()))?;
                    tables.insert(format!("{label}/{what}/{relative}"), text);
                }
            }
        }
    }
    Ok(())
}

fn walk(root: &Path) -> Result<Vec<PathBuf>> {
    let mut files = Vec::new();
    let mut pending = vec![root.to_path_buf()];
    while let Some(directory) = pending.pop() {
        for entry in fs::read_dir(&directory)? {
            let path = entry?.path();
            if path.is_dir() {
                pending.push(path);
            } else {
                files.push(path);
            }
        }
    }
    files.sort();
    Ok(files)
}

fn digest(text: &str, rounded: bool) -> String {
    let mut hash = Sha256::new();
    for line in text.lines().filter(|line| !line.starts_with('#')) {
        for (index, cell) in line.split('\t').enumerate() {
            if index > 0 {
                hash.update(b"\t");
            }
            match cell.parse::<f64>() {
                Ok(value) if rounded && value.is_finite() && cell.contains(['.', 'e', 'E']) => {
                    hash.update(format!("{value:.8e}").as_bytes())
                }
                _ => hash.update(cell.as_bytes()),
            }
        }
        hash.update(b"\n");
    }
    hex::encode(hash.finalize())
}

fn compare(label: &str, observed: &Digests, expected: &Digests, problems: &mut Vec<String>) {
    for name in expected
        .keys()
        .chain(observed.keys())
        .collect::<std::collections::BTreeSet<_>>()
    {
        let before = expected.get(name).map_or("missing", String::as_str);
        let after = observed.get(name).map_or("missing", String::as_str);
        if before != after {
            problems.push(format!(
                "{label} digest differs for {name}: expected {before}, observed {after}"
            ));
        }
    }
}

#[test]
fn exact_identity_checks_raw_and_adjusted_probabilities() {
    let normal = "gene_a\tgene_b\tr\tp_value\tq_value\na\tb\t0.9\t0.05\t0.25\n";
    let observe =
        |text: &str| Identity::observe(&BTreeMap::from([("edges.tsv".into(), text.into())]));
    let expected = observe(normal);
    assert!(expected.compare(&observe(normal)).is_empty());
    for (old, new) in [
        ("0.05", "0.05000000000000001"),
        ("0.25", "0.25000000000000006"),
    ] {
        let observed = observe(&normal.replace(old, new));
        assert_eq!(expected.rounded, observed.rounded);
        assert_ne!(expected.exact, observed.exact);
        assert_eq!(expected.compare(&observed).len(), 1);
    }
}

fn run_pipeline(work: &Path, binary: &Path) -> Result<BTreeMap<String, String>> {
    let dataset = work.join("dataset");
    synth::generate_micro(
        &dataset,
        synth::MicroSpec {
            genes: 150,
            samples: 6,
            reads: synth::ReadsSpec {
                fragments: 4_000,
                ..synth::ReadsSpec::default()
            },
            seed: 20_261_117,
        },
    )?;
    let project = work.join("project");
    setup::setup(
        binary,
        &synth::Dataset::new(&dataset),
        &project,
        &setup::SetupOptions {
            cpu_threads: 2,
            memory_mb: 4096,
            disk_headroom_mb: Some(64),
            preprocess: false,
        },
    )?;
    let gmt = dataset.join("pathways.gmt").display().to_string();
    let mut tables = BTreeMap::new();
    let rnaa = |args: &[&str]| setup::rnaa(binary, &project, args);
    rnaa(&["quant", "--threads", "1"])?;
    rnaa(&["deseq2", "--contrast", "condition", "B", "A"])?;
    rnaa(&["export", "--what", "counts", "--require-current"])?;
    #[rustfmt::skip]
    rnaa(&[
        "corr", "--method", "pearson", "--out", "edges:topk=10", "--geneset", "topvar:120",
        "--module-gmt", &gmt, "--module-top", "60", "--module-min-size", "5",
        "--fgsea-min-size", "3", "--fgsea-permutations", "200",
    ])?;
    export(binary, &project, "topk", &mut tables)?;
    // The summary report reads the newest export; it is checked for content,
    // not digested, because it names random export and generation IDs.
    let report = fs::read_to_string(rnaa(&["report"])?.trim())?;
    for section in [
        "## Samples",
        "## Sample PCA",
        "| condition_B_vs_A |",
        "## Correlation",
        "## Modules",
    ] {
        if !report.contains(section) {
            bail!("report lacks {section:?}:\n{report}");
        }
    }
    #[rustfmt::skip]
    rnaa(&[
        "corr", "--method", "spearman", "--out", "dense", "--geneset", "topvar:40",
    ])?;
    export(binary, &project, "dense", &mut tables)?;
    #[cfg(unix)]
    for head in rnaa_storage::Database::open(&project)?.generation_heads()? {
        for file in walk(&head.payload_path)? {
            assert!(
                file.metadata()?.permissions().readonly(),
                "sealed payload is writable: {}",
                file.display()
            );
        }
    }
    if tables.is_empty() {
        bail!("export produced no tables");
    }
    // The analysis drew the bootstrap samples from the classes of the runs. They are the
    // same if they come with the counts.
    let drawn = work.join("project/bootstraps");
    assert_eq!(fs::read_dir(&drawn)?.count(), 6);
    rnaa(&["quant", "--threads", "3", "--bootstraps", "48"])?;
    fs::remove_dir_all(&drawn)?;
    rnaa(&["deseq2", "--contrast", "condition", "B", "A"])?;
    assert!(!drawn.exists());
    let mut again = BTreeMap::new();
    export(binary, &project, "topk", &mut again)?;
    let mut compared = 0;
    for (name, table) in again.iter().filter(|(name, _)| name.contains("isoforms")) {
        assert_eq!(Some(table), tables.get(name), "{name}");
        compared += 1;
    }
    assert!(compared > 0, "{:?}", again.keys());
    Ok(tables)
}

#[test]
fn tiny_pipeline_reproduces_committed_scientific_outputs() -> Result<()> {
    let update = std::env::var_os("RNAA_UPDATE_OUTPUT_IDENTITY").is_some();
    let binary = match std::env::var_os("RNAA_OUTPUT_IDENTITY_BINARY") {
        Some(_) if update => bail!("Update the baseline using Cargo's RNAA executable"),
        Some(path) => fs::canonicalize(path).context("resolve RNAA_OUTPUT_IDENTITY_BINARY")?,
        None => PathBuf::from(env!("CARGO_BIN_EXE_rnaa")),
    };
    let work = tempfile::tempdir()?;
    let observed = Identity::observe(&run_pipeline(work.path(), &binary)?);
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join(EXPECTED);
    if update {
        fs::write(&path, serde_json::to_string_pretty(&observed)? + "\n")?;
        return Ok(());
    }
    let expected: Identity = serde_json::from_slice(&fs::read(&path)?)?;
    let mut problems = expected.compare(&observed);
    if !problems.is_empty() {
        let keep = work.keep();
        if let Err(error) = fs::write(
            keep.join("observed-digests.json"),
            serde_json::to_vec_pretty(&observed)?,
        ) {
            problems.push(format!("could not write observed-digests.json: {error}"));
        }
        bail!(
            "scientific outputs changed (project kept at {}):\n{}",
            keep.display(),
            problems.join("\n")
        );
    }
    Ok(())
}
