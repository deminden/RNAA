//! Compare retained independent indexes with one shared worker-group index.
//! Build the reference in a separate process so build RSS cannot mask load RSS.
use anyhow::{Context, Result, bail};
use clap::{Subcommand, ValueEnum};
use rnaa_ingest::quant::{QuantDestination, QuantIndexGroup, RunReads, quant_request_value};
use rnaa_storage::{
    Fence, LibraryLayout, ManifestArtifact, ProjectConfig, ReferenceBundle,
    model::{ArtifactKind, VerifiedFile},
};
use std::{
    collections::BTreeSet,
    fs,
    io::{BufRead, BufReader, BufWriter, Write},
    path::{Path, PathBuf},
    sync::Barrier,
    time::Instant,
};

#[path = "../../crates/rnaa-ingest/tests/support/quant_attempt.rs"]
mod quant_attempt;
use quant_attempt::QuantAttempt;

#[derive(Clone, Copy, PartialEq, Eq, ValueEnum, serde::Serialize)]
#[serde(rename_all = "lowercase")]
pub(super) enum Mode {
    Independent,
    Shared,
}

#[derive(Subcommand)]
pub(super) enum Probe {
    /// Build the synthetic index outside the measured process.
    Build {
        directory: PathBuf,
        transcripts: usize,
        length: usize,
    },
    /// Load the index and map the same reads in each worker.
    Measure {
        directory: PathBuf,
        workers: usize,
        mode: Mode,
        #[arg(long)]
        cache_mb: Option<usize>,
    },
}

impl Probe {
    pub fn run(self) -> Result<()> {
        match self {
            Self::Build {
                directory,
                transcripts,
                length,
            } => build(&directory, transcripts, length),
            Self::Measure {
                directory,
                workers,
                mode,
                cache_mb,
            } => measure(
                &directory,
                workers,
                mode,
                cache_mb.unwrap_or_else(|| ProjectConfig::default().quant.match_cache_mb),
            ),
        }
    }
}

fn build(root: &Path, transcripts: usize, length: usize) -> Result<()> {
    if transcripts == 0 || length < 250 {
        bail!("require transcripts > 0 and length >= 250");
    }
    fs::create_dir_all(root)?;
    let fasta = root.join("transcripts.fa");
    let mut out = BufWriter::new(fs::File::create(&fasta)?);
    let mut random = 17_u64;
    for transcript in 0..transcripts {
        writeln!(out, ">tx{transcript}")?;
        for _ in 0..length {
            random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
            out.write_all(&[b"ACGT"[((random >> 32) & 3) as usize]])?;
        }
        writeln!(out)?;
    }
    out.flush()?;
    kallistors::index::build_index(&root.join("reference.index"), &[fasta], Default::default())
        .map_err(|error| anyhow::anyhow!("index build failed: {error}"))?;
    println!(
        "{}",
        serde_json::json!({"transcripts":transcripts,"length":length})
    );
    Ok(())
}

fn measure(root: &Path, workers: usize, mode: Mode, cache_mb: usize) -> Result<()> {
    if !(1..=64).contains(&workers) {
        bail!("workers must be in 1..=64");
    }
    let fasta = root.join("transcripts.fa");
    let sequence = BufReader::new(fs::File::open(&fasta)?)
        .lines()
        .nth(1)
        .context("missing sequence")??;
    let reference = ReferenceBundle {
        id: "scale".into(),
        organism: "synthetic".into(),
        ensembl_release: "none".into(),
        cdna_path: fasta,
        gtf_path: root.join("unused.gtf"),
        kallisto_index_path: root.join("reference.index"),
        tx2gene_path: root.join("unused.tsv"),
        gene_annotation_path: None,
        manifest_path: root.join("unused.json"),
    };
    let input = ManifestArtifact::snapshot("REFERENCE_INDEX", &reference.kallisto_index_path)?;
    let output = tempfile::tempdir()?;
    let raw = output.path().join("reads.fastq");
    let mut reads = String::new();
    for read in 0..64 {
        reads.push_str(&format!(
            "@read{read}\n{}\n+\n{}\n",
            &sequence[..100],
            "I".repeat(100)
        ));
    }
    fs::write(&raw, reads)?;
    let fastq = ManifestArtifact::snapshot("FASTQ_SINGLE", &raw)?;
    let files = [VerifiedFile {
        artifact_kind: ArtifactKind::FastqSingle,
        path: raw,
        checksum_type: fastq.checksum_type,
        checksum: fastq.checksum,
        bytes: fastq.bytes,
        integrity_source: "synthetic".into(),
    }];
    let group_count = if mode == Mode::Shared { 1 } else { workers };
    let groups = (0..group_count)
        .map(|_| QuantIndexGroup::new(input.clone(), rnaa_storage::config::QuantStrand::Unstranded))
        .collect::<Result<Vec<_>>>()?;
    let mut config = ProjectConfig::default();
    config.quant.threads = 1;
    config.quant.match_cache_mb = cache_mb;
    config.resources.pool_root = output.path().join("pool").display().to_string();
    config.resources.cpu_threads = workers as u64;
    config.resources.wait_seconds = 10;
    let attempts = (0..workers)
        .map(|worker| {
            QuantAttempt::prepare(
                &output.path().join(format!("worker-{worker}")),
                &format!("RUN{worker}"),
                LibraryLayout::Single,
                &config,
            )
        })
        .collect::<Result<Vec<_>>>()?;
    let barrier = Barrier::new(workers);
    let started = Instant::now();
    let hashes = std::thread::scope(|scope| {
        let handles = attempts
            .into_iter()
            .zip(groups.iter().cycle())
            .map(|(attempt, group)| {
                let reference = &reference;
                let files = &files;
                let barrier = &barrier;
                let config = &config;
                scope.spawn(move || -> Result<String> {
                    barrier.wait();
                    let result =
                        attempt.quantify(group, reference, files, config, &Fence::never())?;
                    let info: serde_json::Value =
                        serde_json::from_slice(&fs::read(result.run_info_json)?)?;
                    if info["n_pseudoaligned"] != 64 {
                        bail!("scale fixture did not map all reads: {info}");
                    }
                    rnaa_storage::util::compute_sha256(&result.abundance_h5)
                })
            })
            .collect::<Vec<_>>();
        handles
            .into_iter()
            .map(|handle| {
                handle
                    .join()
                    .map_err(|_| anyhow::anyhow!("scale worker panicked"))?
            })
            .collect::<Result<BTreeSet<_>>>()
    })?;
    if hashes.len() != 1 {
        bail!("worker output hashes differ");
    }
    println!(
        "{}",
        serde_json::json!({
            "mode":mode,"workers":workers,"index_serialized_bytes":input.bytes,
            "match_cache_mb_per_run":cache_mb,
            "index_sha256":input.checksum,"loaded_index_groups":groups.len(),
            "successful_index_loads":groups.iter().map(|group|group.stats().successful_loads).sum::<usize>(),
            "load_and_quant_wall_seconds":started.elapsed().as_secs_f64(),
            "abundance_sha256":hashes.first(),"pseudoaligned_reads_per_worker":64,
        })
    );
    Ok(())
}
