//! Separate the mates of one FASTQ file that holds them one after the other.
use super::*;
use crate::fastq::{FastqLimits, visit_records};
use crate::joined::{MateBlocks, header_mate};
use output::FinishedOutput;
use std::io::Write as _;

/// Changes when the same file gives different reads.
const VERSION: &str = "1";
/// The parser with its lines, and the buffers of the writers.
const MEMORY: u64 = 32 * 1024 * 1024 + output::BUFFER_BYTES;

pub(super) fn engines() -> BTreeMap<String, String> {
    BTreeMap::from([("rnaa_mate_split".into(), VERSION.into())])
}

pub(super) fn cpu_threads(options: &ExtractOptions) -> u64 {
    options.max_cpu_threads.clamp(1, 2)
}

pub(super) fn memory_bytes(options: &ExtractOptions) -> Result<u64> {
    u64::try_from(options.max_line_bytes)?
        .checked_mul(16)
        .and_then(|lines| lines.checked_add(MEMORY))
        .context("mate splitting memory overflows")
}

pub(super) struct Split {
    pub finished: FinishedOutput,
    pub joined: JoinedMates,
}

pub(super) fn run(
    run: &RunRecord,
    file: &ManifestArtifact,
    options: &ExtractOptions,
    directory: &Path,
    claim: ResourceReservation,
    fence: &Fence<'_>,
) -> Result<Split> {
    let limits = OutputLimits {
        maximum: (options.max_output_bytes > 0).then_some(options.max_output_bytes),
        expected: None,
    };
    let mut output = Output::open(run, directory, claim, (limits, options.disk_wait), fence)?;
    let mut blocks = MateBlocks::default();
    let mut header = Vec::new();
    visit_records(
        file,
        FastqLimits {
            max_line_bytes: options.max_line_bytes,
            max_decoded_bytes: None,
        },
        fence,
        |[name, sequence, _, quality]| {
            let (block, number) = blocks.push(header_mate(name))?;
            header.clear();
            writeln!(header, "@{}.{number}", run.run_accession)?;
            for bytes in [&header, sequence, b"+\n", quality] {
                output.write(block, bytes, fence)?;
            }
            Ok(())
        },
    )
    .with_context(|| format!("cannot separate the mates of {}", run.run_accession))?;
    let joined = blocks
        .require()
        .with_context(|| format!("cannot separate the mates of {}", run.run_accession))?;
    Ok(Split {
        finished: output.finish(joined.block_mates(), fence)?,
        joined,
    })
}
