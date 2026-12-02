//! Deterministic synthetic RNA-seq inputs.
//!
//! The model is simple on purpose: random transcript sequences, some genes
//! with an exon-skipping second isoform (so the EM has ambiguity to resolve),
//! log-normal expression with planted condition and batch effects, paired-end
//! fragments with a normal length distribution, unstranded orientation and a
//! small substitution rate. It exists to exercise RNAA end to end at known
//! cost, not to validate quantification accuracy.

use crate::rng::Rng;
use anyhow::{Context, Result, bail};
use flate2::{Compression, write::GzEncoder};
use rnaa_storage::util::{HashingWriter, Sha256, file_checksum};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

#[derive(Clone, Debug)]
pub struct Transcript {
    pub id: String,
    pub gene: String,
    pub sequence: Vec<u8>,
}

#[derive(Clone, Copy, Debug)]
pub struct TranscriptomeSpec {
    pub genes: usize,
    pub min_length: usize,
    pub max_length: usize,
    pub seed: u64,
}

/// Every third gene gets a second isoform that skips a middle fifth.
pub fn transcriptome(spec: TranscriptomeSpec) -> Vec<Transcript> {
    let root = Rng::new(spec.seed);
    let mut transcripts = Vec::with_capacity(spec.genes * 4 / 3 + 1);
    for gene in 0..spec.genes {
        let mut rng = root.fork(gene as u64);
        let span = spec.max_length - spec.min_length + 1;
        let length = spec.min_length + rng.below(span);
        let sequence = (0..length).map(|_| rng.base()).collect::<Vec<_>>();
        let gene_id = format!("SYNG{gene:06}");
        if gene % 3 == 0 && length >= 5 * 100 {
            let skip_start = length * 2 / 5;
            let skip_end = length * 3 / 5;
            let mut skipped = sequence[..skip_start].to_vec();
            skipped.extend_from_slice(&sequence[skip_end..]);
            transcripts.push(Transcript {
                id: format!("SYNT{gene:06}_2"),
                gene: gene_id.clone(),
                sequence: skipped,
            });
        }
        transcripts.push(Transcript {
            id: format!("SYNT{gene:06}_1"),
            gene: gene_id,
            sequence,
        });
    }
    transcripts.sort_by(|a, b| a.id.cmp(&b.id));
    transcripts
}

/// Write `transcripts.fa.gz` and `annotation.gtf.gz` for `refs.custom_*`.
fn write_reference(directory: &Path, transcripts: &[Transcript]) -> Result<()> {
    let mut fasta = gzip_writer(&directory.join("transcripts.fa.gz"))?;
    let mut gtf = gzip_writer(&directory.join("annotation.gtf.gz"))?;
    for transcript in transcripts {
        fasta.write_all(b">")?;
        fasta.write_all(transcript.id.as_bytes())?;
        fasta.write_all(b"\n")?;
        fasta.write_all(&transcript.sequence)?;
        fasta.write_all(b"\n")?;
        writeln!(
            gtf,
            "chrS\tsynthetic\ttranscript\t1\t{}\t.\t+\t.\tgene_id \"{}\"; transcript_id \"{}\"; gene_name \"{}\"; gene_type \"protein_coding\"; transcript_type \"protein_coding\";",
            transcript.sequence.len(),
            transcript.gene,
            transcript.id,
            transcript.gene.replace("SYNG", "Sym"),
        )?;
    }
    fasta.finish()?.flush()?;
    gtf.finish()?.flush()?;
    Ok(())
}

fn gzip_writer(path: &Path) -> Result<GzEncoder<BufWriter<File>>> {
    let file =
        File::create(path).with_context(|| format!("failed to create {}", path.display()))?;
    Ok(GzEncoder::new(
        BufWriter::with_capacity(1 << 20, file),
        Compression::default(),
    ))
}

/// Fold change of a gene in condition B relative to A, and in batch b2
/// relative to b1. The first tenth of genes rise fourfold in B, the second
/// tenth fall fourfold; the fourth tenth rise 1.5-fold in batch b2.
pub fn effects(gene: usize, genes: usize) -> (f64, f64) {
    let decile = gene * 10 / genes.max(1);
    let condition = match decile {
        0 => 4.0,
        1 => 0.25,
        _ => 1.0,
    };
    let batch = if decile == 3 { 1.5 } else { 1.0 };
    (condition, batch)
}

fn gene_index(gene: &str) -> usize {
    gene.trim_start_matches("SYNG").parse().unwrap_or(0)
}

/// Relative abundance of each transcript in one sample.
pub fn abundances(
    transcripts: &[Transcript],
    genes: usize,
    sample: usize,
    condition: &str,
    batch: &str,
    seed: u64,
) -> Vec<f64> {
    let baseline = Rng::new(seed ^ 0xBA5E);
    let mut noise = Rng::new(seed).fork(1_000_000 + sample as u64);
    transcripts
        .iter()
        .enumerate()
        .map(|(index, transcript)| {
            let gene = gene_index(&transcript.gene);
            let mut level = baseline.fork(index as u64);
            let (condition_effect, batch_effect) = effects(gene, genes);
            let mut value = (1.0 + 1.5 * level.normal()).exp();
            if condition == "B" {
                value *= condition_effect;
            }
            if batch == "b2" {
                value *= batch_effect;
            }
            value * (0.2 * noise.normal()).exp()
        })
        .collect()
}

#[derive(Clone, Copy, Debug)]
pub struct ReadsSpec {
    pub fragments: u64,
    pub read_length: usize,
    pub fragment_mean: f64,
    pub fragment_sd: f64,
    pub error_rate: f64,
}

impl Default for ReadsSpec {
    fn default() -> Self {
        Self {
            fragments: 200_000,
            read_length: 100,
            fragment_mean: 250.0,
            fragment_sd: 30.0,
            error_rate: 0.002,
        }
    }
}

fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        other => other,
    }
}

/// Write one paired-end sample as `<run>_1.fastq.gz` and `<run>_2.fastq.gz`.
/// Returns the SHA-256 of the two uncompressed payloads, which does not
/// depend on the gzip implementation.
pub fn write_sample(
    directory: &Path,
    run: &str,
    transcripts: &[Transcript],
    abundance: &[f64],
    spec: ReadsSpec,
    seed: u64,
) -> Result<[String; 2]> {
    if transcripts
        .iter()
        .any(|t| t.sequence.len() < spec.read_length)
    {
        bail!("every transcript must be at least one read long");
    }
    // Sample fragments in proportion to abundance times length.
    let mut cumulative = Vec::with_capacity(transcripts.len());
    let mut total = 0.0;
    for (transcript, value) in transcripts.iter().zip(abundance) {
        total += value * transcript.sequence.len() as f64;
        cumulative.push(total);
    }
    let mut rng = Rng::new(seed);
    let mut writers = [
        gzip_writer(&directory.join(format!("{run}_1.fastq.gz")))?,
        gzip_writer(&directory.join(format!("{run}_2.fastq.gz")))?,
    ]
    .map(HashingWriter::new);
    let quality = vec![b'I'; spec.read_length];
    let mut record = Vec::with_capacity(4 * spec.read_length);
    for fragment in 0..spec.fragments {
        let target = rng.unit() * total;
        let index = cumulative
            .partition_point(|value| *value <= target)
            .min(transcripts.len() - 1);
        let sequence = &transcripts[index].sequence;
        let length = (spec.fragment_mean + spec.fragment_sd * rng.normal()).round();
        let length = (length.max(spec.read_length as f64) as usize).min(sequence.len());
        let start = rng.below(sequence.len() - length + 1);
        let insert = &sequence[start..start + length];
        let forward = insert[..spec.read_length].to_vec();
        let reverse = insert[length - spec.read_length..]
            .iter()
            .rev()
            .map(|base| complement(*base))
            .collect::<Vec<_>>();
        let mut mates = [forward, reverse];
        if rng.next_u64() & 1 != 0 {
            mates.swap(0, 1);
        }
        for (mate, read) in mates.iter_mut().enumerate() {
            for base in read.iter_mut() {
                if rng.unit() < spec.error_rate {
                    *base = b"ACGT"[(rng.next_u64() >> 62) as usize];
                }
            }
            record.clear();
            writeln!(record, "@{run}.{fragment} {}", mate + 1)?;
            record.extend_from_slice(read);
            record.extend_from_slice(b"\n+\n");
            record.extend_from_slice(&quality);
            record.push(b'\n');
            writers[mate].write_all(&record)?;
        }
    }
    let mut digests = [String::new(), String::new()];
    for (writer, digest) in writers.into_iter().zip(&mut digests) {
        let (writer, observed) = writer.finish();
        writer.finish()?.flush()?;
        *digest = observed.sha256;
    }
    Ok(digests)
}

/// Parameters of the reads dataset.
#[derive(Clone, Copy, Debug)]
pub struct MicroSpec {
    pub genes: usize,
    pub samples: usize,
    pub reads: ReadsSpec,
    pub seed: u64,
}

impl Default for MicroSpec {
    fn default() -> Self {
        Self {
            genes: 2_000,
            samples: 6,
            reads: ReadsSpec::default(),
            seed: 20_261_117,
        }
    }
}

/// Generate the reads dataset into `directory`, which must be empty or absent.
pub fn generate_micro(directory: &Path, spec: MicroSpec) -> Result<Vec<(String, String)>> {
    prepare_directory(directory)?;
    let transcripts = transcriptome(TranscriptomeSpec {
        genes: spec.genes,
        min_length: 400,
        max_length: 3_000,
        seed: spec.seed,
    });
    let design = write_design(directory, &transcripts, spec.genes, spec.samples, spec.seed)?;
    let payloads = std::thread::scope(|scope| -> Result<Vec<(String, String)>> {
        let handles = design
            .iter()
            .enumerate()
            .map(|(index, (run, condition, batch))| {
                let transcripts = &transcripts;
                scope.spawn(move || {
                    let abundance =
                        abundances(transcripts, spec.genes, index, condition, batch, spec.seed);
                    let [first, second] = write_sample(
                        directory,
                        run,
                        transcripts,
                        &abundance,
                        spec.reads,
                        spec.seed.wrapping_add(index as u64 + 1),
                    )?;
                    Ok::<_, anyhow::Error>([
                        (format!("{run}_1.fastq (uncompressed)"), first),
                        (format!("{run}_2.fastq (uncompressed)"), second),
                    ])
                })
            })
            .collect::<Vec<_>>();
        let mut payloads = Vec::with_capacity(2 * handles.len());
        for handle in handles {
            payloads.extend(
                handle
                    .join()
                    .map_err(|_| anyhow::anyhow!("generator panicked"))??,
            );
        }
        Ok(payloads)
    })?;
    write_manifest(directory, payloads)
}

/// Parameters of the abundance-only dataset used to benchmark analysis.
#[derive(Clone, Copy, Debug, clap::Args)]
pub struct MatrixSpec {
    #[arg(long, default_value_t = MatrixSpec::default().samples)]
    pub samples: usize,
    #[arg(long, default_value_t = MatrixSpec::default().transcripts)]
    pub transcripts: usize,
    #[arg(long, default_value_t = MatrixSpec::default().seed)]
    pub seed: u64,
    /// Spike counts in one sample so Cook's distance triggers a refit.
    #[arg(long)]
    pub spike_outliers: bool,
}

impl Default for MatrixSpec {
    fn default() -> Self {
        Self {
            samples: 200,
            transcripts: 200_000,
            seed: 20_261_118,
            spike_outliers: false,
        }
    }
}

/// Write quantification TSV files directly, plus a short-sequence reference
/// with the same transcript names and lengths so that `refs prepare` stays cheap.
pub fn generate_matrix(directory: &Path, spec: MatrixSpec) -> Result<Vec<(String, String)>> {
    prepare_directory(directory)?;
    // Four transcripts per gene on average: every gene has one to seven.
    let mut transcripts = Vec::with_capacity(spec.transcripts);
    let mut rng = Rng::new(spec.seed);
    let mut gene = 0;
    while transcripts.len() < spec.transcripts {
        let isoforms = 1 + rng.below(7);
        for isoform in 0..isoforms {
            if transcripts.len() == spec.transcripts {
                break;
            }
            let length = 300 + rng.below(300);
            transcripts.push(Transcript {
                id: format!("SYNT{gene:06}_{}", isoform + 1),
                gene: format!("SYNG{gene:06}"),
                sequence: (0..length).map(|_| rng.base()).collect(),
            });
        }
        gene += 1;
    }
    let genes = gene;
    let design = write_design(directory, &transcripts, genes, spec.samples, spec.seed)?;
    let names = transcripts
        .iter()
        .map(|t| t.id.as_str())
        .collect::<Vec<_>>();
    let lengths = transcripts
        .iter()
        .map(|t| t.sequence.len() as u32)
        .collect::<Vec<_>>();
    let quant = directory.join("quant");
    fs::create_dir_all(&quant)?;
    let mut result = kallistors::quant::QuantResult {
        tpm: Vec::with_capacity(lengths.len()),
        est_counts: Vec::with_capacity(lengths.len()),
        eff_lengths: lengths
            .iter()
            .map(|&length| (f64::from(length) - 199.0).max(1.0))
            .collect(),
        post_bias: None,
    };
    let mut payloads = Vec::with_capacity(design.len());
    for (index, (run, condition, batch)) in design.iter().enumerate() {
        let mut abundance = abundances(&transcripts, genes, index, condition, batch, spec.seed);
        if spec.spike_outliers && index == 0 {
            for (transcript, mass) in transcripts.iter().zip(&mut abundance) {
                if gene_index(&transcript.gene) < 24 {
                    *mass *= 200.0;
                }
            }
        }
        let depth = 20e6 * (0.7 + 0.6 * Rng::new(spec.seed).fork(index as u64).unit());
        let mass = abundance.iter().sum::<f64>();
        result.est_counts.clear();
        result.est_counts.extend(
            abundance
                .iter()
                .map(|value| (value / mass * depth * 1000.0).round() / 1000.0),
        );
        result.tpm.clear();
        result.tpm.extend(
            result
                .est_counts
                .iter()
                .zip(&result.eff_lengths)
                .map(|(count, length)| count / length),
        );
        let rate_total: f64 = result.tpm.iter().sum();
        for rate in &mut result.tpm {
            *rate = *rate / rate_total * 1e6;
        }
        let run_dir = quant.join(run);
        fs::create_dir_all(&run_dir)?;
        let table = run_dir.join("abundance.tsv");
        kallistors::quant::write_abundance_tsv_from_parts(&table, &names, &lengths, &result)
            .map_err(|error| anyhow::anyhow!("failed to write {}: {error}", table.display()))?;
        payloads.push((
            format!("quant/{run}/abundance.tsv"),
            file_checksum::<Sha256>(&table)?,
        ));
    }
    write_manifest(directory, payloads)
}

/// Write the shared reference, pathways and alternating-batch design.
fn write_design(
    directory: &Path,
    transcripts: &[Transcript],
    genes: usize,
    samples: usize,
    seed: u64,
) -> Result<Vec<(String, &'static str, &'static str)>> {
    write_reference(directory, transcripts)?;
    write_gmt(directory, genes, seed)?;
    let design: Vec<_> = (0..samples)
        .map(|index| {
            let condition = if index < samples / 2 { "A" } else { "B" };
            let batch = if index % 2 == 0 { "b1" } else { "b2" };
            (format!("SYN{:04}", index + 1), condition, batch)
        })
        .collect();
    write_samplesheet(&directory.join("samplesheet.tsv"), &design)?;
    Ok(design)
}

/// `pathways.gmt`: the planted condition and batch gene sets plus ten random
/// sets of fifty genes, for module enrichment.
fn write_gmt(directory: &Path, genes: usize, seed: u64) -> Result<()> {
    let name = |gene: usize| format!("SYNG{gene:06}");
    let decile = |which: usize| {
        (0..genes)
            .filter(|gene| gene * 10 / genes.max(1) == which)
            .map(name)
            .collect::<Vec<_>>()
    };
    let mut text = String::new();
    for (set, members) in [
        ("UP_IN_B", decile(0)),
        ("DOWN_IN_B", decile(1)),
        ("UP_IN_B2", decile(3)),
    ] {
        text.push_str(&format!("{set}\tplanted\t{}\n", members.join("\t")));
    }
    let mut rng = Rng::new(seed ^ 0x6A7);
    for set in 0..10 {
        let mut members = (0..50.min(genes))
            .map(|_| name(rng.below(genes)))
            .collect::<Vec<_>>();
        members.sort();
        members.dedup();
        text.push_str(&format!(
            "RANDOM_{set:02}\trandom\t{}\n",
            members.join("\t")
        ));
    }
    fs::write(directory.join("pathways.gmt"), text)?;
    Ok(())
}

fn prepare_directory(directory: &Path) -> Result<()> {
    if directory.exists() && fs::read_dir(directory)?.next().is_some() {
        bail!("dataset directory {} is not empty", directory.display());
    }
    fs::create_dir_all(directory)?;
    Ok(())
}

pub(crate) fn write_samplesheet(
    path: &Path,
    design: &[(String, impl std::fmt::Display, impl std::fmt::Display)],
) -> Result<()> {
    let mut sheet = String::from("run_accession\tcondition\tbatch\n");
    for (run, condition, batch) in design {
        sheet.push_str(&format!("{run}\t{condition}\t{batch}\n"));
    }
    fs::write(path, sheet)?;
    Ok(())
}

/// `MANIFEST.sha256`: payload and metadata digests sorted by file name.
fn write_manifest(
    directory: &Path,
    mut entries: Vec<(String, String)>,
) -> Result<Vec<(String, String)>> {
    for name in [
        "samplesheet.tsv",
        "pathways.gmt",
        "transcripts.fa.gz",
        "annotation.gtf.gz",
    ] {
        entries.push((
            name.to_owned(),
            file_checksum::<Sha256>(&directory.join(name))?,
        ));
    }
    entries.sort();
    let text = entries
        .iter()
        .map(|(name, digest)| format!("{digest}  {name}\n"))
        .collect::<String>();
    fs::write(directory.join("MANIFEST.sha256"), text)?;
    Ok(entries)
}

/// Paths of a generated dataset.
pub struct Dataset {
    pub root: PathBuf,
}

impl Dataset {
    pub fn new(root: impl Into<PathBuf>) -> Self {
        Self { root: root.into() }
    }
    pub fn cdna(&self) -> PathBuf {
        self.root.join("transcripts.fa.gz")
    }
    pub fn gtf(&self) -> PathBuf {
        self.root.join("annotation.gtf.gz")
    }
    pub fn gmt(&self) -> PathBuf {
        self.root.join("pathways.gmt")
    }
    pub fn samplesheet(&self) -> Result<Vec<(String, String, String)>> {
        let text = fs::read_to_string(self.root.join("samplesheet.tsv"))?;
        Ok(text
            .lines()
            .skip(1)
            .filter_map(|line| {
                let mut fields = line.split('\t');
                Some((
                    fields.next()?.to_owned(),
                    fields.next()?.to_owned(),
                    fields.next()?.to_owned(),
                ))
            })
            .collect())
    }
    pub fn reads(&self, run: &str) -> Option<Vec<PathBuf>> {
        let single = self.root.join(format!("{run}.fastq.gz"));
        if single.is_file() {
            return Some(vec![single]);
        }
        let first = self.root.join(format!("{run}_1.fastq.gz"));
        let second = self.root.join(format!("{run}_2.fastq.gz"));
        (first.is_file() && second.is_file()).then(|| vec![first, second])
    }
    pub fn quant(&self, run: &str) -> Option<PathBuf> {
        let path = self.root.join("quant").join(run);
        path.join("abundance.tsv").exists().then_some(path)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_are_deterministic_and_well_formed() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let root = temp.path();
        let spec = MicroSpec {
            genes: 30,
            samples: 2,
            reads: ReadsSpec {
                fragments: 500,
                ..ReadsSpec::default()
            },
            seed: 5,
        };
        let first = generate_micro(&root.join("a"), spec)?;
        let second = generate_micro(&root.join("b"), spec)?;
        assert_eq!(first, second);
        let text = std::io::read_to_string(flate2::read::GzDecoder::new(File::open(
            root.join("a").join("SYN0001_1.fastq.gz"),
        )?))?;
        let lines = text.lines().collect::<Vec<_>>();
        assert_eq!(lines.len(), 4 * 500);
        assert!(lines[0].starts_with("@SYN0001.0 1"));
        assert_eq!(lines[1].len(), 100);
        Ok(())
    }
}
