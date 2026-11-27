//! In-memory analysis benchmarks, runnable without an RNAA project.
use criterion::{BatchSize, Criterion};
use nalgebra::DMatrix;
use rnaa_analysis::{
    correlation::{
        CorrelationMethod, Prepared,
        top_k::{Edge, offer},
    },
    design::{DesignFit, PreparedDesign},
    metadata::{ColumnSpec, ColumnType, MetadataConfig},
    module_pca::standardized_module_score,
    residual::ResidualProjection,
    selection::{Collector, Selector},
    tximport::{AbundanceRow, CountMode, GeneImport},
};
use rnaa_runtime::Fence;
use std::collections::BinaryHeap;

fn correlation(criterion: &mut Criterion, rows: &[Vec<f64>]) -> anyhow::Result<()> {
    let genes = rows.len();
    for method in [
        CorrelationMethod::Pearson,
        CorrelationMethod::Spearman,
        CorrelationMethod::Bicor,
        CorrelationMethod::Kendall,
        CorrelationMethod::Hellcor,
    ] {
        // Bound the shape for pairwise methods without a dot-product kernel.
        let (left, right, input) = match method {
            CorrelationMethod::Kendall => (64, 500, rows[..500].to_vec()),
            CorrelationMethod::Hellcor => (
                8,
                64,
                rows[..64].iter().map(|row| row[..50].to_vec()).collect(),
            ),
            _ => (256, genes, rows.to_vec()),
        };
        let prepared = Prepared::new(input, method, &Fence::never())?;
        criterion.bench_function(&format!("{method} tile {left}x{right}"), |b| {
            b.iter(|| prepared.block(0..left, 0..right).expect("benchmark tile"))
        });
    }
    let prepared = Prepared::new(rows.to_vec(), CorrelationMethod::Pearson, &Fence::never())?;
    let tiles: Vec<_> = (0..genes)
        .step_by(512)
        .map(|start| {
            (
                start,
                prepared
                    .block(0..64, start..(start + 512).min(genes))
                    .expect("benchmark tile"),
            )
        })
        .collect();
    criterion.bench_function("Top-k selection k=20 over Pearson tiles", |b| {
        b.iter(|| {
            let mut heaps = vec![BinaryHeap::with_capacity(20); 64];
            for (start, tile) in &tiles {
                for (source, (row, heap)) in tile.rows().into_iter().zip(&mut heaps).enumerate() {
                    for (offset, &value) in row.iter().enumerate() {
                        let target = start + offset;
                        if source != target {
                            offer(heap, Edge { target, value }, 20);
                        }
                    }
                }
            }
            heaps
        })
    });
    Ok(())
}

fn import(criterion: &mut Criterion) {
    const TRANSCRIPTS: usize = 50_000;
    const SAMPLES: usize = 24;
    let genes: Vec<_> = (0..TRANSCRIPTS / 4)
        .map(|index| format!("G{index:06}"))
        .collect();
    let mapping: Vec<_> = (0..TRANSCRIPTS)
        .map(|transcript| Some(transcript / 4))
        .collect();
    let samples: Vec<(String, Vec<AbundanceRow>)> = (0..SAMPLES)
        .map(|sample| {
            let rows = (0..TRANSCRIPTS)
                .map(|transcript| {
                    let count = ((transcript * 7_919 + sample * 104_729) % 1000) as f64 + 0.5;
                    (
                        Some(transcript),
                        count,
                        count / 25.0,
                        (301 + transcript % 1500) as f64,
                    )
                })
                .collect();
            (format!("S{sample:03}"), rows)
        })
        .collect();
    criterion.bench_function("Import 24 samples x 50000 transcripts", |b| {
        b.iter_batched(
            || (genes.clone(), mapping.clone(), samples.clone()),
            |(genes, mapping, samples)| {
                let mut import = GeneImport::new(genes, mapping, SAMPLES).expect("valid mapping");
                for (sample, rows) in samples {
                    import.push_sample(&sample, rows).expect("valid abundance");
                }
                import
                    .finish(CountMode::LengthScaledTpm)
                    .expect("complete import")
            },
            BatchSize::PerIteration,
        )
    });
}

fn main() -> anyhow::Result<()> {
    let mut criterion = Criterion::default().configure_from_args();
    const GENES: usize = 2_000;
    const SAMPLES: usize = 200;
    let headers = ["condition", "batch", "age"].map(str::to_owned);
    let samples = (0..SAMPLES).map(|i| format!("S{i:03}")).collect::<Vec<_>>();
    let metadata = (0..SAMPLES)
        .map(|i| {
            vec![
                ["control", "treated"][i % 2].into(),
                ["first", "second"][(i / 2) % 2].into(),
                (20 + i % 60).to_string(),
            ]
        })
        .collect::<Vec<_>>();
    let mut schema = MetadataConfig::default();
    schema
        .columns
        .insert("age".into(), ColumnSpec::new(ColumnType::Numeric));
    criterion.bench_function("Model design for 200 samples", |b| {
        b.iter(|| {
            PreparedDesign::prepare(
                &headers,
                &metadata,
                &samples,
                "~ batch + condition + age",
                &schema,
                DesignFit::DifferentialExpression(&[]),
                &Fence::never(),
            )
            .expect("full-rank model")
        })
    });
    let rows: Vec<Vec<f64>> = (0..GENES)
        .map(|gene| {
            (0..SAMPLES)
                .map(|sample| ((gene * 997 + sample * sample * 101 + gene * sample) % 5003) as f64)
                .collect()
        })
        .collect();
    let gene_ids: Vec<_> = (0..GENES).map(|gene| format!("G{gene:04}")).collect();
    criterion.bench_function("Top variance 2,000 x 200", |b| {
        b.iter(|| {
            let mut collector = Collector::new(Selector::TopVariance(500));
            for (index, (gene, row)) in gene_ids.iter().zip(&rows).enumerate() {
                collector.offer(gene, row, index).expect("valid row");
            }
            collector.finish("topvar:500").expect("nonempty selection")
        })
    });
    correlation(&mut criterion, &rows)?;
    let design = DMatrix::from_fn(SAMPLES, 3, |sample, term| match term {
        0 => 1.0,
        1 => (sample % 2) as f64,
        _ => sample as f64,
    });
    let mut projection = ResidualProjection::new(&design)?;
    criterion.bench_function("Residualize 2,000 x 200", |b| {
        b.iter_batched(
            || rows.clone(),
            |mut batch| {
                for row in &mut batch {
                    projection.apply(row).expect("valid row");
                }
                batch
            },
            criterion::BatchSize::SmallInput,
        )
    });
    criterion.bench_function("Module PCA 500 x 200", |b| {
        b.iter(|| standardized_module_score(&rows[..500], &Fence::never()).expect("valid module"))
    });
    let narrow_module = (0..60)
        .map(|gene| {
            (0..2_000)
                .map(|sample| ((gene * 997 + sample * sample * 101 + gene * sample) % 5003) as f64)
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    criterion.bench_function("Module PCA 60 x 2,000", |b| {
        b.iter(|| standardized_module_score(&narrow_module, &Fence::never()).expect("valid module"))
    });
    import(&mut criterion);
    criterion.final_summary();
    Ok(())
}
