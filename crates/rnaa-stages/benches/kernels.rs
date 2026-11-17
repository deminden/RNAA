//! Timings of the numerical kernels RNAA owns (`cargo bench -p rnaa-stages`).
//!
//! A deliberately small harness without extra dependencies: one warm-up run,
//! then the median of `RUNS` timed runs. Pass a substring to run a subset,
//! e.g. `cargo bench -p rnaa-stages -- tile`.
use nalgebra::DMatrix;
use rnaa_core::model::CorrelationMethod;
use rnaa_stages::corr::{kernels, standardized_module_score};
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
    root: PathBuf,
    inputs: Vec<(String, PathBuf)>,
    tx2gene: PathBuf,
}

fn import_fixture(samples: usize, transcripts: usize) -> anyhow::Result<ImportFixture> {
    let root = std::env::temp_dir().join(format!("rnaa-kernel-bench-{}", std::process::id()));
    std::fs::create_dir_all(&root)?;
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
    let tx2gene_path = root.join("tx2gene.tsv");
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
        let path = root.join(format!("S{sample}.tsv"));
        kallistors::quant::write_abundance_tsv_from_parts(&path, &name_refs, &lengths, &result)
            .map_err(|error| anyhow::anyhow!("{error}"))?;
        inputs.push((format!("S{sample}"), path));
    }
    Ok(ImportFixture {
        root,
        inputs,
        tx2gene: tx2gene_path,
    })
}

fn main() -> anyhow::Result<()> {
    let filter = std::env::args()
        .skip(1)
        .filter(|argument| !argument.starts_with('-'))
        .collect::<Vec<_>>();
    let (genes, samples) = (2_000, 200);
    let rows = matrix(genes, samples, 1);

    for method in [
        CorrelationMethod::Pearson,
        CorrelationMethod::Spearman,
        CorrelationMethod::Bicor,
    ] {
        bench(
            &filter,
            &format!("prepare {method} {genes}x{samples}"),
            || kernels::prepare(rows.clone(), method),
        );
        let prepared = kernels::prepare(rows.clone(), method);
        bench(&filter, &format!("tile {method} 256x{genes}"), || {
            kernels::tile(&prepared, 0..256, 0..genes)
        });
    }
    // Kendall is O(n log n) and Hellinger correlation far costlier per pair,
    // so their tiles are smaller.
    let kendall = kernels::prepare(rows[..500].to_vec(), CorrelationMethod::Kendall);
    bench(
        &filter,
        &format!("tile kendall 64x500 ({samples} samples)"),
        || kernels::tile(&kendall, 0..64, 0..500),
    );
    let narrow = rows[..64]
        .iter()
        .map(|row| row[..50].to_vec())
        .collect::<Vec<_>>();
    let hellcor = kernels::prepare(narrow, CorrelationMethod::Hellcor);
    bench(&filter, "tile hellcor 8x64 (50 samples)", || {
        kernels::tile(&hellcor, 0..8, 0..64)
    });
    let pearson = kernels::prepare(rows.clone(), CorrelationMethod::Pearson);
    let pool = rayon::ThreadPoolBuilder::new().build()?;
    let edges = std::env::temp_dir().join(format!("rnaa-kernel-edges-{}.tsv", std::process::id()));
    bench(
        &filter,
        &format!("top-k k=20 pearson {genes} genes"),
        || kernels::top_k(&pearson, 20, 64, &edges, &pool).expect("top-k"),
    );
    let _ = std::fs::remove_file(&edges);

    let design = DMatrix::from_fn(samples, 3, |row, column| match column {
        0 => 1.0,
        1 => (row % 2) as f64,
        _ => (row % 3 == 0) as u8 as f64,
    });
    bench(
        &filter,
        &format!("residualize {genes}x{samples} ~3 terms"),
        || kernels::residualize(&rows, &design).expect("full-rank design"),
    );

    let module = rows[..500].to_vec();
    bench(&filter, &format!("module score 500x{samples}"), || {
        standardized_module_score(&module).expect("module score")
    });

    if filter.is_empty() || filter.iter().any(|part| "import".contains(part.as_str())) {
        let fixture = import_fixture(24, 50_000)?;
        bench(&filter, "import 24 samples x 50000 transcripts", || {
            rnaa_stages::tximport::import_kallisto_abundances(
                &fixture.inputs,
                &fixture.tx2gene,
                "lengthScaledTPM",
            )
            .expect("import")
        });
        std::fs::remove_dir_all(fixture.root)?;
    }
    Ok(())
}
