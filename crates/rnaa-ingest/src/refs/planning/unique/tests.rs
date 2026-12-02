use super::*;
use crate::test_resources;

fn context(root: &std::path::Path) -> Result<ExecutionResources> {
    ExecutionResources::open(
        &test_resources::config(root, 2, 256, 5),
        test_resources::owner(root, "refs", "planner-test", None),
    )
}
#[test]
fn external_merges_count_exactly_across_online_levels_and_release_all_scratch() -> Result<()> {
    let root = tempfile::tempdir()?;
    let context = context(root.path())?;
    let fence = &Fence::never();
    let mut words = UniqueWords::new(&context, 80 * 1024 * 1024, root.path(), None, fence)?;
    let path = words.directory.path().to_path_buf();
    let mut oracle = std::collections::BTreeSet::new();
    for group in 0..FAN_IN * FAN_IN + 7 {
        for position in 0..100 {
            let value = ((position * 37 + group % 11) % 127) as u64;
            oracle.insert(value);
            words.push(value)?;
        }
        words.flush()?;
        assert!(words.levels.iter().all(|level| level.len() < FAN_IN));
    }
    assert_eq!(words.finish()?, oracle.len() as u64);
    assert!(!path.exists());
    assert!(context.pool().snapshot()?.reservations.is_empty());
    Ok(())
}
#[test]
fn scratch_growth_refusal_releases_written_files_and_does_not_wait_with_cpu_held() -> Result<()> {
    let root = tempfile::tempdir()?;
    let context = context(root.path())?;
    let fence = &Fence::never();
    let mut words = UniqueWords::new(&context, 80 * 1024 * 1024, root.path(), None, fence)?;
    let path = words.directory.path().to_path_buf();
    let length = WINDOW / size_of::<u64>() as u64;
    for word in 0..length {
        words.push(word)?;
    }
    words.flush()?;
    let blocker = test_resources::hold_disk_headroom(
        context.pool(),
        context.limits(),
        test_resources::owner(root.path(), "refs.blocker", "planner-test", None),
        ResourceRequest::compute(1, 0),
    )?;
    for word in length..length + 100 {
        words.push(word)?;
    }
    let error = words.flush().unwrap_err();
    assert!(error.is::<ResourceAdmissionError>(), "{error:#}");
    drop(words);
    assert!(!path.exists());
    assert_eq!(context.pool().snapshot()?.reservations.len(), 1);
    drop(blocker);
    assert!(context.pool().snapshot()?.reservations.is_empty());
    Ok(())
}
