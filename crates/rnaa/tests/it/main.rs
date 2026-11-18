//! All `rnaa` integration tests in one binary (WP5.1). Each module is the
//! former standalone test file, loaded in place so its fixtures and
//! support paths resolve exactly as before.

#[path = "../../../rnaa-core/tests/representations/support.rs"]
mod representation_support;
#[path = "../support/mod.rs"]
mod support;

#[path = "../abundance_analysis_integration.rs"]
mod abundance_analysis_integration;
#[path = "../analysis_progress_integration.rs"]
mod analysis_progress_integration;
#[path = "../annotation_admission_integration.rs"]
mod annotation_admission_integration;
#[path = "../cohort_integration.rs"]
mod cohort_integration;
#[path = "../correlation_metadata_integration.rs"]
mod correlation_metadata_integration;
#[path = "../correlation_preparation_integration.rs"]
mod correlation_preparation_integration;
#[path = "../correlation_resources_integration.rs"]
mod correlation_resources_integration;
#[path = "../de_resources_integration.rs"]
mod de_resources_integration;
#[path = "../dependency_recovery_integration.rs"]
mod dependency_recovery_integration;
#[path = "../doctor_integration.rs"]
mod doctor_integration;
#[path = "../download_history_integration.rs"]
mod download_history_integration;
#[path = "../download_resources_integration.rs"]
mod download_resources_integration;
#[path = "../download_worker_integration.rs"]
mod download_worker_integration;
#[path = "../export_integration.rs"]
mod export_integration;
#[path = "../file_cleanup_integration.rs"]
mod file_cleanup_integration;
#[path = "../format_migration.rs"]
mod format_migration;
#[path = "../fresh_input_views_integration.rs"]
mod fresh_input_views_integration;
#[path = "../generation_cleanup_integration.rs"]
mod generation_cleanup_integration;
#[path = "../guarded_subprocess_integration.rs"]
mod guarded_subprocess_integration;
#[path = "../hdf5_quant_integration.rs"]
mod hdf5_quant_integration;
#[path = "../historical_reuse_integration.rs"]
mod historical_reuse_integration;
#[path = "../ingest_options_integration.rs"]
mod ingest_options_integration;
#[path = "../job_ownership_integration.rs"]
mod job_ownership_integration;
#[path = "../legacy_lineage_integration.rs"]
mod legacy_lineage_integration;
#[path = "../metadata_refresh_integration.rs"]
mod metadata_refresh_integration;
#[path = "../module_admission_integration.rs"]
mod module_admission_integration;
#[path = "../module_analysis_integration.rs"]
mod module_analysis_integration;
#[path = "../native_analysis_integration.rs"]
mod native_analysis_integration;
#[path = "../normalize_corr_module_workflow.rs"]
mod normalize_corr_module_workflow;
#[path = "../normalize_integration.rs"]
mod normalize_integration;
#[path = "../output_identity.rs"]
mod output_identity;
#[path = "../preparation_admission_integration.rs"]
mod preparation_admission_integration;
#[path = "../preprocessing_resources_integration.rs"]
mod preprocessing_resources_integration;
#[path = "../qc_recovery_integration.rs"]
mod qc_recovery_integration;
#[path = "../qc_reevaluate_integration.rs"]
mod qc_reevaluate_integration;
#[path = "../quant_index_group_integration.rs"]
mod quant_index_group_integration;
#[path = "../quant_resources_integration.rs"]
mod quant_resources_integration;
#[path = "../quant_retention_integration.rs"]
mod quant_retention_integration;
#[path = "../recovery_crash_integration.rs"]
mod recovery_crash_integration;
#[path = "../reference_integration.rs"]
mod reference_integration;
#[path = "../reference_resources_integration.rs"]
mod reference_resources_integration;
#[path = "../representation_correlation.rs"]
mod representation_correlation;
#[path = "../representation_export.rs"]
mod representation_export;
#[path = "../restart_integration.rs"]
mod restart_integration;
#[path = "../retained_input_views_integration.rs"]
mod retained_input_views_integration;
#[path = "../retained_views_integration.rs"]
mod retained_views_integration;
#[path = "../run_resolution_integration.rs"]
mod run_resolution_integration;
#[path = "../semantic_metadata_integration.rs"]
mod semantic_metadata_integration;
#[path = "../shared_analysis_integration.rs"]
mod shared_analysis_integration;
#[path = "../shared_correlation_integration.rs"]
mod shared_correlation_integration;
#[path = "../shared_legacy_import_integration.rs"]
mod shared_legacy_import_integration;
#[path = "../shared_result_integration.rs"]
mod shared_result_integration;
#[path = "../shared_store_integration.rs"]
mod shared_store_integration;
#[path = "../sra_workflow_integration.rs"]
mod sra_workflow_integration;
#[path = "../storage_gate_integration.rs"]
mod storage_gate_integration;
#[path = "../strict_native_integration.rs"]
mod strict_native_integration;
#[path = "../survey_integration.rs"]
mod survey_integration;
#[path = "../typed_design_integration.rs"]
mod typed_design_integration;
#[path = "../unpublished_cleanup_integration.rs"]
mod unpublished_cleanup_integration;
