//! File-backed import and correlation probes. The in-memory Criterion
//! benchmarks live in `rnaa-analysis`.
use rnaa_formats::matrix_h5::{MatrixKind, MatrixPlan, MatrixWriter};
use rnaa_stages::corr::{CorrelationLimits, CorrelationPlan, CorrelationSpec};
use rnaa_stages::tximport::QuantifiedSample;
use rnaa_storage::Fence;
use rnaa_storage::config::CountMode;
use rnaa_storage::{
    ProjectPaths,
    model::{CorrelationMethod, OutputMode},
};
use std::hint::black_box;
use std::path::PathBuf;
use std::time::{Duration, Instant};

const RUNS: usize = 5;

/// A deterministic expression-like matrix: shared programmes plus noise.
fn matrix(genes: usize, samples: usize, seed: u64) -> Vec<Vec<f64>> {
    let mut state = seed;
    let mut next = move || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((state >> 11) as f64 / (1_u64 << 53) as f64) - 0.5
    };
    let programmes = (0..8)
        .map(|_| (0..samples).map(|_| next()).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    (0..genes)
        .map(|gene| {
            let programme = &programmes[gene % programmes.len()];
            programme
                .iter()
                .map(|value| 8.0 + 2.0 * value + 0.5 * next())
                .collect()
        })
        .collect()
}

fn bench<T>(filter: &[String], name: &str, mut run: impl FnMut() -> T) {
    if !filter.is_empty() && !filter.iter().any(|part| name.contains(part.as_str())) {
        return;
    }
    black_box(run());
    let mut times = (0..RUNS)
        .map(|_| {
            let started = Instant::now();
            black_box(run());
            started.elapsed()
        })
        .collect::<Vec<Duration>>();
    times.sort();
    println!(
        "{name:<40} median {:>10.3} ms   min {:>10.3} ms",
        times[RUNS / 2].as_secs_f64() * 1e3,
        times[0].as_secs_f64() * 1e3
    );
}

/// A temporary directory of abundance tables, their (sample, path) list and a
/// transcript-to-gene table.
struct ImportFixture {
    _root: tempfile::TempDir,
    inputs: Vec<QuantifiedSample>,
    tx2gene: PathBuf,
}

fn import_fixture(samples: usize, transcripts: usize) -> anyhow::Result<ImportFixture> {
    let root = tempfile::tempdir()?;
    let names = (0..transcripts)
        .map(|t| format!("T{t:07}"))
        .collect::<Vec<_>>();
    let name_refs = names.iter().map(String::as_str).collect::<Vec<_>>();
    let lengths = (0..transcripts)
        .map(|t| 500 + (t % 1500) as u32)
        .collect::<Vec<_>>();
    let mut tx2gene = String::from("transcript_id\tgene_id\n");
    for (index, name) in names.iter().enumerate() {
        tx2gene.push_str(&format!("{name}\tG{:06}\n", index / 4));
    }
    let tx2gene_path = root.path().join("tx2gene.tsv");
    std::fs::write(&tx2gene_path, tx2gene)?;
    let mut inputs = Vec::new();
    for sample in 0..samples {
        let counts = (0..transcripts)
            .map(|t| ((t * 7919 + sample * 104_729) % 1000) as f64 + 0.5)
            .collect::<Vec<_>>();
        let effective = lengths
            .iter()
            .map(|l| *l as f64 - 199.0)
            .collect::<Vec<_>>();
        let rate_total = counts
            .iter()
            .zip(&effective)
            .map(|(c, l)| c / l)
            .sum::<f64>();
        let result = kallistors::quant::QuantResult {
            tpm: counts
                .iter()
                .zip(&effective)
                .map(|(c, l)| c / l / rate_total * 1e6)
                .collect(),
            est_counts: counts,
            eff_lengths: effective,
            post_bias: None,
        };
        let path = root.path().join(format!("S{sample}.tsv"));
        kallistors::quant::write_abundance_tsv_from_parts(&path, &name_refs, &lengths, &result)
            .map_err(|error| anyhow::anyhow!("{error}"))?;
        inputs.push(QuantifiedSample::single(format!("S{sample}"), path));
    }
    Ok(ImportFixture {
        _root: root,
        inputs,
        tx2gene: tx2gene_path,
    })
}

fn main() -> anyhow::Result<()> {
    let filter = std::env::args()
        .skip(1)
        .filter(|argument| !argument.starts_with('-'))
        .collect::<Vec<_>>();
    let threshold = filter.iter().any(|name| name == "threshold-scale");
    if threshold || filter.iter().any(|name| name == "topk-scale") {
        let mut rows = matrix(20_000, 500, 1);
        let (name, mode) = if threshold {
            for index in 1..24 {
                rows[index] = rows[0].clone();
            }
            (
                "threshold-scale bicor 20000x500 r=0.99 native HDF5",
                OutputMode::Threshold { min_abs_r: 0.99 },
            )
        } else {
            (
                "topk-scale bicor 20000x500 k=20 native HDF5",
                OutputMode::TopK { k: 20 },
            )
        };
        return network(&filter, name, rows, CorrelationMethod::Bicor, mode, 8, 256);
    }
    let top_k = "top-k k=20 pearson 2000 genes native HDF5";
    if filter.is_empty() || filter.iter().any(|part| top_k.contains(part.as_str())) {
        network(
            &filter,
            top_k,
            matrix(2_000, 200, 1),
            CorrelationMethod::Pearson,
            OutputMode::TopK { k: 20 },
            std::thread::available_parallelism()?.get(),
            64,
        )?;
    }

    if filter.is_empty() || filter.iter().any(|part| "import".contains(part.as_str())) {
        let fixture = import_fixture(24, 50_000)?;
        bench(&filter, "import 24 samples x 50000 transcripts", || {
            rnaa_stages::tximport::import_kallisto_abundances(
                &fixture.inputs,
                &fixture.tx2gene,
                CountMode::LengthScaledTpm,
                None,
                &Fence::never(),
            )
            .expect("import")
        });
    }
    Ok(())
}

fn network(
    filter: &[String],
    name: &str,
    rows: Vec<Vec<f64>>,
    method: CorrelationMethod,
    mode: OutputMode,
    threads: usize,
    block_rows: usize,
) -> anyhow::Result<()> {
    let (genes, samples) = (rows.len(), rows[0].len());
    let directory = tempfile::tempdir()?;
    let paths = ProjectPaths::new(directory.path());
    paths.ensure_layout()?;
    let matrix_path = directory.path().join("expression.h5");
    let row_ids = (0..genes).map(|i| format!("G{i:06}")).collect::<Vec<_>>();
    let columns = (0..samples).map(|i| format!("S{i:04}")).collect::<Vec<_>>();
    let plan = MatrixPlan::from_labels(MatrixKind::Expression, &row_ids, &columns, None)?;
    let fence = &Fence::never();
    let mut writer = MatrixWriter::create(&matrix_path, plan, plan.output_bytes, fence)?;
    for row in rows {
        writer.push_f64(&row, fence)?;
    }
    writer.finish(&row_ids, &columns, None, fence)?;
    let mut result = None;
    let limits = CorrelationLimits {
        block_rows,
        // The threshold fixture emits few edges but must cover the all-pairs bound.
        max_output_mb: 128 * 1024,
        ..CorrelationLimits::default()
    };
    let spec = CorrelationSpec {
        method,
        output: &mode,
        threads,
    };
    bench(filter, name, || {
        result = Some(
            CorrelationPlan::capture(&matrix_path, limits, spec, fence)
                .and_then(|plan| plan.correlate(&paths, "scale", None, None, fence))
                .expect("write correlation network"),
        );
    });
    let outputs = result.expect("benchmark output").outputs;
    let manifest: serde_json::Value = serde_json::from_reader(std::fs::File::open(
        &outputs.last().expect("benchmark manifest").1,
    )?)?;
    println!(
        "edge table: {} bytes, sha256 {}; network working estimate: {} bytes",
        std::fs::metadata(&outputs[0].1)?.len(),
        rnaa_storage::util::compute_sha256(&outputs[0].1)?,
        manifest["parameters"]["resource_estimate"]["working_bytes"]
    );
    Ok(())
}
