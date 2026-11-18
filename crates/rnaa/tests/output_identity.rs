//! Output-identity guard for refactoring.
//!
//! A complete tiny pipeline (synthetic paired-end reads -> quantification ->
//! DESeq2 -> correlation with modules -> dense Spearman correlation) must
//! reproduce committed digests of every scientific output. Digests are taken
//! over exported tables, i.e. decoded values and labels, so container layout
//! and metadata changes do not matter.
//!
//! Two digests are kept per table. The rounded digest (9 significant digits)
//! must match on every platform. The exact digest must match on a platform for
//! which one is recorded; it guards "bit-identical" claims locally.
//!
//! A work package that is allowed to change numbers regenerates the file with
//! `RNAA_UPDATE_OUTPUT_IDENTITY=1 cargo test -p rnaa --test it output_identity`
//! in the same commit and says why.
use anyhow::{Context, Result, bail};
use rnaa_bench::{setup, synth};
use serde_json::{Map, Value, json};
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

const EXPECTED: &str = "tests/output_identity/expected.json";

fn platform() -> String {
    format!("{}-{}", std::env::consts::OS, std::env::consts::ARCH)
}

fn rnaa(project: &Path, args: &[&str]) -> Result<String> {
    setup::rnaa(Path::new(env!("CARGO_BIN_EXE_rnaa")), project, args)
}

/// Quantification exports are grouped by generation ID, which is random;
/// name them by run instead.
fn generation_runs(project: &Path) -> Result<BTreeMap<String, String>> {
    let db = rnaa_core::Database::open(project)?;
    let mut names = BTreeMap::new();
    for run in db.list_runs()? {
        if let Some(head) = db.generation_head(
            rnaa_core::generations::OutputGroup::Quant,
            &run.run_accession,
        )? {
            names.insert(head.generation_id, run.run_accession);
        }
    }
    Ok(names)
}

/// Run `rnaa export` and return every exported table, keyed by a stable name.
fn export(project: &Path, label: &str, tables: &mut BTreeMap<String, String>) -> Result<()> {
    let runs = generation_runs(project)?;
    for what in ["all", "transcripts"] {
        let stdout = rnaa(project, &["export", "--format", "tsv", "--what", what])?;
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

fn run_pipeline(work: &Path) -> Result<BTreeMap<String, String>> {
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
        Path::new(env!("CARGO_BIN_EXE_rnaa")),
        &synth::Dataset::new(&dataset),
        &project,
        &setup::SetupOptions {
            cpu_threads: 2,
            memory_mb: 4096,
            preprocess: false,
        },
    )?;
    let gmt = dataset.join("pathways.gmt").display().to_string();
    let mut tables = BTreeMap::new();
    rnaa(&project, &["quant"])?;
    rnaa(&project, &["deseq2", "--contrast", "condition", "B", "A"])?;
    #[rustfmt::skip]
    rnaa(&project, &[
        "corr", "--method", "pearson", "--out", "edges:topk=10", "--geneset", "topvar:120",
        "--module-gmt", &gmt, "--module-top", "60", "--module-min-size", "5",
        "--fgsea-min-size", "3", "--fgsea-permutations", "200",
    ])?;
    export(&project, "topk", &mut tables)?;
    // The summary report reads the newest export; it is checked for content,
    // not digested, because it names random export and generation IDs.
    let report = fs::read_to_string(rnaa(&project, &["report"])?.trim())?;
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
    rnaa(&project, &[
        "corr", "--method", "spearman", "--out", "dense", "--geneset", "topvar:40",
    ])?;
    export(&project, "dense", &mut tables)?;
    if tables.is_empty() {
        bail!("export produced no tables");
    }
    Ok(tables)
}

#[test]
fn tiny_pipeline_reproduces_committed_scientific_outputs() -> Result<()> {
    let work = tempfile::tempdir()?;
    let tables = run_pipeline(work.path())?;
    let rounded = tables
        .iter()
        .map(|(name, text)| (name.clone(), Value::from(digest(text, true))))
        .collect::<Map<_, _>>();
    let exact = tables
        .iter()
        .map(|(name, text)| (name.clone(), Value::from(digest(text, false))))
        .collect::<Map<_, _>>();
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join(EXPECTED);
    if std::env::var_os("RNAA_UPDATE_OUTPUT_IDENTITY").is_some() {
        let mut expected = fs::read(&path)
            .ok()
            .and_then(|bytes| serde_json::from_slice::<Value>(&bytes).ok())
            .unwrap_or_else(|| json!({"rounded": {}, "exact": {}}));
        expected["rounded"] = Value::Object(rounded);
        expected["exact"][platform()] = Value::Object(exact);
        fs::write(&path, serde_json::to_string_pretty(&expected)? + "\n")?;
        return Ok(());
    }
    let expected: Value = serde_json::from_slice(&fs::read(&path)?)?;
    let compare = |label: &str, observed: &Map<String, Value>, expected: &Value| -> Vec<String> {
        let expected = expected.as_object().cloned().unwrap_or_default();
        let mut problems = Vec::new();
        for name in expected
            .keys()
            .chain(observed.keys())
            .collect::<std::collections::BTreeSet<_>>()
        {
            if expected.get(name) != observed.get(name) {
                problems.push(format!("{label} digest differs for {name}"));
            }
        }
        problems
    };
    let mut problems = compare("rounded", &rounded, &expected["rounded"]);
    if let Some(recorded) = expected["exact"].get(platform()) {
        problems.extend(compare("exact", &exact, recorded));
    }
    if !problems.is_empty() {
        let keep = work.keep();
        bail!(
            "scientific outputs changed (project kept at {}):\n{}",
            keep.display(),
            problems.join("\n")
        );
    }
    Ok(())
}
