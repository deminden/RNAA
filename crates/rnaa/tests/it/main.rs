//! All `rnaa` integration tests in one binary (WP5.1). Each module is the
//! former standalone test file, loaded in place so its fixtures and
//! support paths resolve exactly as before.
#![deny(clippy::disallowed_methods)]

#[path = "../support/mod.rs"]
mod support;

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
#[path = "../failure_class_integration.rs"]
mod failure_class_integration;
#[path = "../file_cleanup_integration.rs"]
mod file_cleanup_integration;
#[path = "../fresh_input_views_integration.rs"]
mod fresh_input_views_integration;
#[path = "../generation_cleanup_integration.rs"]
mod generation_cleanup_integration;
#[path = "../guidance_integration.rs"]
mod guidance_integration;
#[path = "../hdf5_quant_integration.rs"]
mod hdf5_quant_integration;
#[path = "../historical_reuse_integration.rs"]
mod historical_reuse_integration;
#[path = "../ingest_options_integration.rs"]
mod ingest_options_integration;
#[path = "../isoform_replicates_integration.rs"]
mod isoform_replicates_integration;
#[path = "../job_ownership_integration.rs"]
mod job_ownership_integration;
#[path = "../joined_mates_integration.rs"]
mod joined_mates_integration;
#[path = "../layout_mismatch_integration.rs"]
mod layout_mismatch_integration;
#[path = "../local_fastq_integration.rs"]
mod local_fastq_integration;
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
#[path = "../paired_threads_integration.rs"]
mod paired_threads_integration;
#[path = "../per_run_export_integration.rs"]
mod per_run_export_integration;
#[path = "../preparation_admission_integration.rs"]
mod preparation_admission_integration;
#[path = "../preprocessing_resources_integration.rs"]
mod preprocessing_resources_integration;
#[path = "../project_inputs_integration.rs"]
mod project_inputs_integration;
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
#[path = "../queue_integration.rs"]
mod queue_integration;
#[path = "../real_read_integration.rs"]
mod real_read_integration;
#[path = "../recount_integration.rs"]
mod recount_integration;
#[path = "../recovery_crash_integration.rs"]
mod recovery_crash_integration;
#[path = "../reference_bundle_integration.rs"]
mod reference_bundle_integration;
#[path = "../reference_integration.rs"]
mod reference_integration;
#[path = "../reference_resources_integration.rs"]
mod reference_resources_integration;
#[path = "../restart_integration.rs"]
mod restart_integration;
#[path = "../run_resolution_integration.rs"]
mod run_resolution_integration;
#[path = "../run_until_integration.rs"]
mod run_until_integration;
#[path = "../semantic_metadata_integration.rs"]
mod semantic_metadata_integration;
#[path = "../shared_analysis_integration.rs"]
mod shared_analysis_integration;
#[path = "../shared_correlation_integration.rs"]
mod shared_correlation_integration;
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
#[path = "../unique_counts_integration.rs"]
mod unique_counts_integration;
#[path = "../unpublished_cleanup_integration.rs"]
mod unpublished_cleanup_integration;
