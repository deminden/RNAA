use super::*;
use crate::{
    fastq::{FastqLimits, fixture_mates},
    quant::index_group::test_reference,
};
use rnaa_storage::error::{Condition, condition};

#[test]
fn paired_mapping_preserves_a_failed_readers_condition() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (reference, sequence) = test_reference(root.path())?;
    let fence = Fence::never();
    let index = kallistors::pseudoalign::build_bifrost_index_quant_threaded(
        &reference.kallisto_index_path,
        false,
        1,
    )
    .map_err(|error| anyhow::anyhow!("{error}"))?;
    let record = |mate, length| {
        format!(
            "@sample/{mate}\n{}\n+\n{}\n",
            &sequence[..length],
            "I".repeat(length)
        )
    };
    let (layout, files) = fixture_mates(root.path(), "fastq", &[record(1, 100), record(2, 100)])?;
    let sources = FastqInputs::fixture(layout, &files)?;
    let mut config = ProjectConfig::default();
    config.quant.threads = 2;
    let match_cache =
        kallistors::pseudoalign::MatchCacheSize::from_bytes(config.quant.match_cache_bytes()?)?;
    for replacement in [
        record(2, 100).replacen('@', "!", 1),
        record(2, 100).replacen('I', "J", 1),
    ] {
        fs::write(&files[1].path, replacement)?;
        let planned = FastqInputs::from_witnesses(
            layout,
            &files,
            FastqLimits::default(),
            sources.inputs(),
            &fence,
        )?;
        assert_eq!(planned.inputs(), sources.inputs());
        let error = pseudoalign(
            &index,
            &planned,
            StreamingBounds::typical(true, 1),
            &config,
            match_cache,
            (None, None),
            &fence,
        )
        .err()
        .context("changed request input passed streaming mapping")?;
        assert_eq!(
            condition(&error),
            Some(Condition::InputChanged),
            "{error:#}"
        );
    }
    Ok(())
}
