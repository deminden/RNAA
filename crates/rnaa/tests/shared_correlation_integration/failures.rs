use super::*;
use crate::support::commands::corr_unadjusted;
#[test]
fn failed_shared_correlation_publication_preserves_old_results_and_retry_releases_claims() {
    let target = ["corr", "--adjust", "none", "--out", "edges:topk=5"];
    support::shared_analysis::assert_publication_retry(
        OutputGroup::Corr,
        &target,
        &["corr", "--adjust", "none", "--out", "edges:topk=3"],
        &target,
        rnaa_storage::ArtifactKind::AdjustedMatrix,
        "edges_topk.h5",
    );
}

#[test]
fn corrupted_private_source_files_are_not_adopted_and_healthy_history_remains_eligible() {
    support::shared_analysis::assert_corrupt_history_fallback(
        OutputGroup::Corr,
        &corr_unadjusted("topvar:100", "edges:topk=5"),
        |paths, db| {
            published_paths(paths, db)
                .corr_dir
                .join("selected_matrix.h5")
        },
        |paths, db| {
            edge_records(
                &published_paths(paths, db)
                    .corr_project_dir(db.project_id())
                    .join("edges_topk.h5"),
            )
        },
    );
}

fn edge_records(path: &Path) -> Vec<csv::ByteRecord> {
    let source = rnaa_storage::ManifestArtifact::snapshot("CORR_EDGES", path).unwrap();
    let fence = rnaa_storage::Fence::never();
    let table = rnaa_stages::analysis_tables::TextTableReader::open(&source, &fence).unwrap();
    let mut csv = crate::support::tables::tsv_reader()
        .has_headers(false)
        .from_reader(table);
    let records = csv.byte_records().collect::<Result<_, _>>().unwrap();
    csv.into_inner().finish().unwrap();
    records
}
