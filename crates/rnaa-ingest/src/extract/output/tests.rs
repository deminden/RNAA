use super::*;
use crate::{fastq::LiveReader, test_resources};
use std::io::Read as _;

/// A batch of an archive has up to 65,536 spots, and its text comes at once.
#[test]
fn a_batch_with_much_more_text_of_one_mate_passes_through_trimming() -> Result<()> {
    let root = tempfile::tempdir()?;
    let config = test_resources::config(root.path(), 3, 2048, 1);
    let resources = ExecutionResources::open(
        &config,
        test_resources::owner(root.path(), "extract", "RUN1", None),
    )?;
    let fence = Fence::never();
    let mut project = ProjectConfig::default();
    project.quant.preprocess = true;
    let run = RunRecord::new(
        "p",
        "STUDY",
        "RUN1",
        LibraryLayout::Paired,
        rnaa_storage::RunState::Verified,
    );
    let claim = |name| resources.reserve(name, ResourceRequest::compute(0, 1), &fence);
    for lengths in [[75, 8], [8, 75], [150, 1]] {
        let trimmer = Trimmer::new(&run, &project, 2)?.context("no trimmer")?;
        let record = |spot: usize, mate: usize, length: usize| {
            let length = if spot.is_multiple_of(50) { 100 } else { length };
            let bases: String = "ACGTTGCA"
                .chars()
                .cycle()
                .skip(spot % 8)
                .take(length)
                .collect();
            format!("@RUN1.{spot}/{mate}\n{bases}\n+\n{}\n", "I".repeat(length))
        };
        let batch: Vec<Vec<u8>> = lengths
            .into_iter()
            .zip(1..)
            .map(|(length, mate)| {
                let records = (1..=65_536).map(|spot| record(spot, mate, length));
                records.collect::<String>().into_bytes()
            })
            .collect();
        let (mut output, readers, _) = Output::stream(&run, root.path(), claim("output")?)?;
        let (writers, trimmed, written) = pipe(Link::TO_MAPPING, 2);
        let guard = claim("trimming")?;
        std::thread::scope(|scope| -> Result<()> {
            let trim = scope.spawn(|| trimmer.run_live(readers, writers, &written, &guard));
            let read = |mut reader: LiveReader| {
                let mut text = String::new();
                reader.read_to_string(&mut text).map(|_| text)
            };
            let mates: Vec<_> = trimmed
                .into_iter()
                .map(|reader| scope.spawn(move || read(reader)))
                .collect();
            for _ in 0..2 {
                output.write_batch(&batch, &fence)?;
            }
            let finished = output.finish([0, 1], &fence)?;
            let bytes: usize = batch.iter().map(Vec::len).sum();
            assert_eq!(finished.bytes, 2 * bytes as u64);
            trim.join().expect("trimming")?;
            for mate in mates {
                let text = mate.join().expect("reader")?;
                assert_eq!(text.lines().count(), 4 * 2 * (65_536 / 50), "{lengths:?}");
            }
            Ok(())
        })?;
    }
    Ok(())
}
