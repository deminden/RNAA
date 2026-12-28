//! Drive one fasterp run between checked readers and caller-owned sinks.
//!
//! fasterp owns its inputs, while RNAA's readers borrow their sources and
//! reservation. A scoped thread per mate decodes and checks records and hands
//! them over in blocks. The calling thread takes trimmed batches and writes
//! them. Every queue is bounded, and an error on either side ends the other.
use crate::fastq::MemberWriter;
use anyhow::{Context, Result};
use fasterp::{Options, Run, readkit_batch::Read as Trimmed};
use serde_json::{Value, json};
use std::{
    io::{self, BufRead, Read, Write},
    sync::mpsc::{Receiver, SyncSender, sync_channel},
    thread,
};

/// fasterp accepts at most this many threads.
pub(in crate::preprocess) const MAX_THREADS: usize = 16;
/// Input text of one batch. Batches are processed one at a time, and larger
/// ones are no faster.
pub(in crate::preprocess) const BATCH_BYTES: usize = 2 * 1024 * 1024;
/// Single-end adapters are detected in the first reads, which fasterp holds
/// until it has this many reads or bases.
pub(in crate::preprocess) const SAMPLE_READS: u64 = 256 * 1024;
pub(in crate::preprocess) const SAMPLE_BASES: u64 = 151 * SAMPLE_READS;
/// Blocks of whole records between a decoding thread and fasterp: those in
/// the queue, the one being filled and the one being read.
pub(in crate::preprocess) const BLOCK_BYTES: usize = 256 * 1024;
const QUEUED_BLOCKS: usize = 2;
pub(in crate::preprocess) const BLOCKS_PER_MATE: usize = QUEUED_BLOCKS + 2;

#[derive(Clone, Copy, Debug, serde::Serialize)]
pub(in crate::preprocess) struct Settings {
    pub threads: usize,
    pub batch_bytes: usize,
    /// Evaluate duplication, which only the optional QC gate needs.
    pub duplication: bool,
}

impl Settings {
    pub fn new(threads: usize, duplication: bool) -> Self {
        Self {
            threads: threads.clamp(1, MAX_THREADS),
            batch_bytes: BATCH_BYTES,
            duplication,
        }
    }

    fn options(self) -> Result<Options> {
        let (threads, batch) = (self.threads.to_string(), self.batch_bytes.to_string());
        let mut arguments = vec![
            "--thread",
            &threads,
            "--batch_bytes",
            &batch,
            // One batch at a time bounds memory. Decoding and compression
            // already run beside it on their own threads.
            "--max_backlog",
            "1",
            "--cut_tail",
            "--cut_mean_quality",
            "20",
            "--cut_window_size",
            "4",
            // Archives rename reads, which hides the instrument that fastp
            // uses to decide this.
            "--trim_poly_g",
            // The report keeps only its summary.
            "--no_kmer",
        ];
        if !self.duplication {
            arguments.push("--dont_eval_duplication");
        }
        Ok(Options::from_fastp_options(arguments)?)
    }
}

/// The receiving end of one mate's blocks.
struct Blocks {
    queue: Receiver<io::Result<Vec<u8>>>,
    block: Vec<u8>,
    position: usize,
}

impl BufRead for Blocks {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.position == self.block.len() {
            self.block = self.queue.recv().unwrap_or_else(|_| Ok(Vec::new()))?;
            self.position = 0;
        }
        Ok(&self.block[self.position..])
    }

    fn consume(&mut self, count: usize) {
        self.position += count;
    }
}

impl Read for Blocks {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        let count = self.fill_buf()?.read(output)?;
        self.consume(count);
        Ok(count)
    }
}

/// Stops at the end of input, after an input error, or when fasterp is gone.
/// The reader keeps its typed error for the caller.
fn feed(reader: &mut impl BufRead, queue: SyncSender<io::Result<Vec<u8>>>) {
    loop {
        let mut block = Vec::new();
        while block.len() < BLOCK_BYTES * 3 / 4 {
            match reader.fill_buf() {
                Ok([]) => break,
                Ok(bytes) => {
                    if block.is_empty() {
                        block.reserve_exact(bytes.len().max(BLOCK_BYTES));
                    }
                    block.extend_from_slice(bytes);
                    let count = bytes.len();
                    reader.consume(count);
                }
                Err(error) => {
                    let _ = queue.send(Err(error));
                    return;
                }
            }
        }
        if block.is_empty() || queue.send(Ok(block)).is_err() {
            return;
        }
    }
}

/// Read one mate on its own thread for the length of the scope.
fn decode<'scope, R: BufRead + Send>(
    scope: &'scope thread::Scope<'scope, '_>,
    reader: &'scope mut R,
) -> io::Result<Blocks> {
    let (sender, queue) = sync_channel(QUEUED_BLOCKS);
    thread::Builder::new()
        .name("rnaa-fastq".into())
        .spawn_scoped(scope, move || feed(reader, sender))?;
    Ok(Blocks {
        queue,
        block: Vec::new(),
        position: 0,
    })
}

struct Output<W> {
    text: Vec<u8>,
    gzip: MemberWriter<W>,
}

impl<W: Write> Output<W> {
    fn new(sink: W, threads: usize) -> Result<Self> {
        Ok(Self {
            text: Vec::with_capacity(BLOCK_BYTES),
            gzip: MemberWriter::new(sink, MemberWriter::workers(threads))?,
        })
    }

    fn push(&mut self, read: Trimmed<'_>) -> io::Result<()> {
        for part in [
            b"@",
            read.name().unwrap_or_default(),
            b"\n",
            read.seq(),
            b"\n+\n",
            read.qual(),
            b"\n",
        ] {
            self.text.extend_from_slice(part);
        }
        if self.text.len() >= BLOCK_BYTES / 2 {
            self.gzip.write_all(&self.text)?;
            self.text.clear();
        }
        Ok(())
    }

    fn finish(mut self) -> io::Result<()> {
        self.gzip.write_all(&self.text)?;
        self.gzip.finish()
    }
}

/// Trim every read into gzip and return the summary of fasterp's report.
pub(in crate::preprocess) fn run<R: BufRead + Send, W: Write>(
    (first, second): (&mut R, Option<&mut R>),
    (output1, output2): (W, Option<W>),
    settings: Settings,
) -> Result<Value> {
    let options = settings.options()?;
    let mut output1 = Output::new(output1, settings.threads)?;
    let output2 = output2
        .map(|sink| Output::new(sink, settings.threads))
        .transpose()?;
    let report = thread::scope(|scope| -> Result<Value> {
        let first = decode(scope, first)?;
        // Leaving this scope drops the run, which ends its input threads.
        let report = match (second, output2) {
            (Some(second), Some(mut output2)) => {
                let mut run = Run::paired(&options, first, decode(scope, second)?)?;
                while let Some(batch) = run.next_batch()? {
                    for (read1, read2) in batch.pairs() {
                        output1.push(read1)?;
                        output2.push(read2)?;
                    }
                }
                let report = run.finish()?;
                output2.finish()?;
                report
            }
            (None, None) => {
                let mut run = Run::single(&options, first)?;
                while let Some(batch) = run.next_batch()? {
                    for read in batch.reads() {
                        output1.push(read)?;
                    }
                }
                run.finish()?
            }
            _ => anyhow::bail!("paired preprocessing needs two inputs and two outputs"),
        };
        output1.finish()?;
        Ok(report.into_json())
    })?;
    summarize(report, settings)
}

/// Text in the encoding of Illumina before version 1.8 reads as scores of up to 73,
/// while today's instruments end near 45. Long reads can have higher ones.
fn looks_like_phred64(report: &Value) -> bool {
    let curve = report.pointer("/read1_before_filtering/quality_curves/mean");
    let means = curve
        .and_then(Value::as_array)
        .map_or(&[][..], Vec::as_slice);
    let best = means.iter().filter_map(Value::as_f64).fold(0.0, f64::max);
    means.len() <= 400 && (50.0..75.0).contains(&best)
}

/// Keep the counts, and leave out curves that grow with the read length.
fn summarize(mut report: Value, settings: Settings) -> Result<Value> {
    let count = |report: &Value, pointer: &str| {
        report
            .pointer(pointer)
            .and_then(Value::as_u64)
            .with_context(|| format!("fasterp did not report {pointer}"))
    };
    let total = count(&report, "/summary/before_filtering/total_reads")?;
    let passed = count(&report, "/filtering_result/passed_filter_reads")?;
    let paired = report.get("insert_size").is_some();
    let mut summary = json!({
        "mode": if paired { "paired" } else { "single" },
        "threads": settings.threads,
        "passed_reads": passed,
        "failed_reads": total.saturating_sub(passed),
    });
    if looks_like_phred64(&report) {
        summary["suspected_quality_encoding"] = json!("phred+64");
    }
    for field in [
        "summary",
        "filtering_result",
        "adapter_cutting",
        "duplication",
        "insert_size",
    ] {
        if let Some(value) = report.get_mut(field) {
            summary[field] = value.take();
        }
    }
    if let Some(rate) = summary["duplication"]["rate"].as_f64() {
        summary["duplicated_reads"] = json!((rate * total as f64).round() as u64);
    }
    Ok(summary)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::BufReader;

    const ADAPTER: &str = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA";

    fn bases(count: usize, state: &mut u32) -> String {
        (0..count)
            .map(|_| {
                *state ^= *state << 13;
                *state ^= *state >> 17;
                *state ^= *state << 5;
                char::from(b"ACGT"[(*state >> 9) as usize & 3])
            })
            .collect()
    }

    fn fastq(reads: impl IntoIterator<Item = String>) -> String {
        reads
            .into_iter()
            .enumerate()
            .map(|(index, read)| format!("@r{index} x\n{read}\n+\n{}\n", "I".repeat(read.len())))
            .collect()
    }

    fn decoded(bytes: &[u8]) -> String {
        let mut text = String::new();
        flate2::read::MultiGzDecoder::new(bytes)
            .read_to_string(&mut text)
            .unwrap();
        text
    }

    #[test]
    fn single_end_adapters_are_found_and_trimmed_at_every_thread_count() -> Result<()> {
        let mut state = 7;
        let inserts: Vec<_> = (0..12_000).map(|_| bases(60, &mut state)).collect();
        let input = fastq(inserts.iter().map(|insert| format!("{insert}{ADAPTER}")));
        let mut expected = None;
        for threads in [1, 2, 9, 40] {
            let mut output = Vec::new();
            let report = run(
                (&mut input.as_bytes(), None),
                (&mut output, None),
                Settings::new(threads, false),
            )?;
            assert_eq!(report["mode"], "single");
            assert_eq!(report["threads"], threads.min(MAX_THREADS));
            assert_eq!(report["passed_reads"], 12_000);
            assert!(
                report["adapter_cutting"]["adapter_trimmed_reads"]
                    .as_u64()
                    .unwrap()
                    > 11_900
            );
            assert!(report.get("duplication").is_none());
            assert!(report.get("read1_before_filtering").is_none());
            let expected = expected.get_or_insert_with(|| output.clone());
            assert!(*expected == output, "output changed with {threads} threads");
        }
        let output = decoded(&expected.unwrap());
        let trimmed = output.lines().skip(1).step_by(4);
        let exact = trimmed
            .zip(&inserts)
            .filter(|(read, insert)| read == insert);
        assert!(exact.count() > 11_000);
        Ok(())
    }

    #[test]
    fn pairs_stay_in_order_and_the_gate_gets_a_duplication_rate() -> Result<()> {
        let mut state = 11;
        let reads: Vec<_> = (0..9_000).map(|_| bases(80, &mut state)).collect();
        // Every pair occurs twice.
        let pairs = || reads.iter().chain(&reads);
        let first = fastq(pairs().cloned());
        let second = fastq(pairs().map(|read| read[10..].to_owned()));
        let (mut output1, mut output2) = (Vec::new(), Vec::new());
        let report = run(
            (&mut first.as_bytes(), Some(&mut second.as_bytes())),
            (&mut output1, Some(&mut output2)),
            Settings::new(3, true),
        )?;
        assert_eq!(report["mode"], "paired");
        assert_eq!(report["passed_reads"], 36_000);
        assert_eq!(report["failed_reads"], 0);
        let rate = report["duplication"]["rate"].as_f64().unwrap();
        assert!((0.45..0.55).contains(&rate), "{rate}");
        assert_eq!(decoded(&output1), first);
        assert_eq!(decoded(&output2), second);
        Ok(())
    }

    #[test]
    fn the_old_quality_encoding_is_recognised() -> Result<()> {
        let mut state = 11;
        let input = fastq((0..2_000).map(|_| bases(60, &mut state)));
        for (quality, suspected) in [('I', false), ('K', false), ('h', true), ('~', false)] {
            let input = input.replace(&"I".repeat(60), &quality.to_string().repeat(60));
            let settings = Settings::new(2, false);
            let report = run(
                (&mut input.as_bytes(), None),
                (&mut Vec::new(), None),
                settings,
            )?;
            let found = report.get("suspected_quality_encoding").is_some();
            assert_eq!(found, suspected, "{quality}");
        }
        Ok(())
    }

    #[test]
    fn errors_on_either_side_end_the_run() {
        struct Broken(usize);
        impl Read for Broken {
            fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
                unreachable!("read through its buffer")
            }
        }
        impl BufRead for Broken {
            fn fill_buf(&mut self) -> io::Result<&[u8]> {
                if self.0 == 0 {
                    return Err(io::Error::other("input broke"));
                }
                Ok(b"@r\nACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII\n")
            }
            fn consume(&mut self, _: usize) {
                self.0 -= 1;
            }
        }
        let settings = Settings::new(2, false);
        for records in [0, 50_000] {
            let mut input = Broken(records);
            let error = run((&mut input, None), (io::sink(), None), settings).unwrap_err();
            assert!(format!("{error:#}").contains("input broke"), "{error:#}");
        }
        struct Full;
        impl Write for Full {
            fn write(&mut self, _: &[u8]) -> io::Result<usize> {
                Err(io::Error::other("disk full"))
            }
            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }
        // Far more input than the queues hold.
        let mut state = 3;
        let input = fastq((0..40_000).map(|_| bases(100, &mut state)));
        let mut pair = [(); 2].map(|()| BufReader::new(input.as_bytes()));
        let [first, second] = &mut pair;
        let error = run((first, Some(second)), (Full, Some(Full)), settings).unwrap_err();
        assert!(format!("{error:#}").contains("disk full"), "{error:#}");
    }
}
