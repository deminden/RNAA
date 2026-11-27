use rnaa_storage::{LibraryLayout, RunRecord, RunState};

pub fn run_record(
    project: &str,
    accession: &str,
    layout: LibraryLayout,
    state: RunState,
) -> RunRecord {
    RunRecord::new(project, "study", accession, layout, state)
}
