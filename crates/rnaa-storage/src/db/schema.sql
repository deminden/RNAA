CREATE TABLE projects (
  project_id TEXT PRIMARY KEY,
  root_dir TEXT NOT NULL,
  created_at TEXT NOT NULL,
  config_json TEXT NOT NULL
);

CREATE TABLE inputs (
  project_id TEXT NOT NULL,
  input_id TEXT NOT NULL,
  input_type TEXT NOT NULL,
  added_at TEXT NOT NULL,
  PRIMARY KEY (project_id, input_id, input_type)
);

CREATE TABLE metadata_overrides (
  id INTEGER PRIMARY KEY AUTOINCREMENT,
  project_id TEXT NOT NULL,
  source_path TEXT NOT NULL,
  stored_path TEXT NOT NULL,
  merge_strategy TEXT NOT NULL,
  added_at TEXT NOT NULL
);

CREATE TABLE runs (
  project_id TEXT NOT NULL,
  study_accession TEXT NOT NULL,
  source_study_accession TEXT,
  run_accession TEXT PRIMARY KEY,
  sample_accession TEXT,
  experiment_accession TEXT,
  library_layout TEXT NOT NULL,
  instrument_platform TEXT,
  instrument_model TEXT,
  remote_files_json TEXT NOT NULL,
  state TEXT NOT NULL,
  last_error TEXT,
  updated_at TEXT NOT NULL
);

CREATE INDEX idx_runs_state ON runs(state);
CREATE INDEX idx_runs_study ON runs(study_accession);

CREATE TABLE artifacts (
  project_id TEXT NOT NULL,
  run_accession TEXT,
  kind TEXT NOT NULL,
  path TEXT NOT NULL,
  checksum_type TEXT NOT NULL,
  checksum TEXT NOT NULL,
  bytes INTEGER NOT NULL,
  created_at TEXT NOT NULL,
  blob_id TEXT,
  shared_path TEXT,
  PRIMARY KEY (project_id, path)
);

CREATE INDEX idx_artifacts_run ON artifacts(run_accession);
CREATE INDEX idx_artifacts_kind ON artifacts(kind);

CREATE TABLE contrasts (
  project_id TEXT NOT NULL,
  name TEXT NOT NULL,
  factor TEXT NOT NULL,
  level_a TEXT NOT NULL,
  level_b TEXT NOT NULL,
  PRIMARY KEY (project_id, name)
);

CREATE TABLE events (
  id INTEGER PRIMARY KEY AUTOINCREMENT,
  project_id TEXT NOT NULL,
  ts TEXT NOT NULL,
  run_accession TEXT,
  stage TEXT NOT NULL,
  message TEXT NOT NULL,
  context_json TEXT NOT NULL
);

CREATE INDEX idx_events_stage ON events(stage);
CREATE INDEX idx_events_run ON events(run_accession);

CREATE TABLE project_stages (
  project_id TEXT NOT NULL,
  stage TEXT NOT NULL,
  state TEXT NOT NULL,
  last_error TEXT,
  updated_at TEXT NOT NULL,
  PRIMARY KEY (project_id, stage)
);

CREATE INDEX idx_project_stages_state ON project_stages(state);

CREATE TABLE run_metadata (
  project_id TEXT NOT NULL,
  run_accession TEXT NOT NULL,
  field_name TEXT NOT NULL,
  field_value TEXT NOT NULL,
  updated_at TEXT NOT NULL,
  PRIMARY KEY (project_id, run_accession, field_name)
);

CREATE INDEX idx_run_metadata_run
  ON run_metadata(run_accession);

CREATE INDEX idx_run_metadata_field
  ON run_metadata(field_name);

CREATE TABLE preprocess_qc (
  project_id TEXT NOT NULL,
  run_accession TEXT NOT NULL,
  report_path TEXT NOT NULL,
  mode TEXT NOT NULL,
  threads INTEGER NOT NULL,
  total_reads_before INTEGER NOT NULL,
  passed_reads INTEGER NOT NULL,
  failed_reads INTEGER NOT NULL,
  pass_rate REAL NOT NULL,
  failed_rate REAL NOT NULL,
  low_quality_reads INTEGER NOT NULL,
  low_complexity_reads INTEGER NOT NULL,
  too_many_n_reads INTEGER NOT NULL,
  too_short_reads INTEGER NOT NULL,
  duplicated_reads INTEGER NOT NULL,
  duplication_rate REAL,
  adapter_trimmed_reads INTEGER NOT NULL,
  adapter_trimmed_bases INTEGER NOT NULL,
  gate_passed INTEGER NOT NULL,
  gate_reason TEXT,
  updated_at TEXT NOT NULL,
  PRIMARY KEY (project_id, run_accession)
);

CREATE INDEX idx_preprocess_qc_gate
  ON preprocess_qc(gate_passed);

CREATE TABLE retained_inputs (
  project_id TEXT NOT NULL,
  run_accession TEXT NOT NULL,
  generation_sha256 TEXT NOT NULL,
  path TEXT NOT NULL,
  artifact_json TEXT NOT NULL,
  recorded_at TEXT NOT NULL,
  PRIMARY KEY (project_id, run_accession, generation_sha256, path)
);

CREATE TABLE job_resources (
  project_id TEXT NOT NULL,
  resource TEXT NOT NULL,
  fencing_token INTEGER NOT NULL DEFAULT 0,
  PRIMARY KEY (project_id, resource)
);

CREATE TABLE job_attempts (
  attempt_id TEXT PRIMARY KEY,
  project_id TEXT NOT NULL,
  resource TEXT NOT NULL,
  stage TEXT NOT NULL,
  run_accession TEXT,
  request_sha256 TEXT,
  owner TEXT NOT NULL,
  fencing_token INTEGER NOT NULL,
  state TEXT NOT NULL CHECK (state IN ('RUNNING', 'SUCCEEDED', 'FAILED', 'CANCELLED', 'INTERRUPTED')),
  cancel_requested INTEGER NOT NULL DEFAULT 0 CHECK (cancel_requested IN (0, 1)),
  started_at TEXT NOT NULL,
  heartbeat_ms INTEGER NOT NULL,
  lease_expires_ms INTEGER NOT NULL,
  finished_at TEXT,
  last_error TEXT,
  UNIQUE (project_id, resource, fencing_token)
);
CREATE UNIQUE INDEX one_live_attempt_per_resource
  ON job_attempts(project_id, resource) WHERE state = 'RUNNING';
CREATE INDEX jobs_by_state ON job_attempts(project_id, state, lease_expires_ms);

CREATE TABLE artifact_generations (
  generation_id TEXT PRIMARY KEY,
  project_id TEXT NOT NULL,
  output_group TEXT NOT NULL,
  stage TEXT NOT NULL,
  subject TEXT NOT NULL,
  attempt_id TEXT NOT NULL UNIQUE REFERENCES job_attempts(attempt_id),
  payload_path TEXT NOT NULL UNIQUE,
  request_sha256 TEXT,
  state TEXT NOT NULL CHECK(state IN ('BUILDING','SEALED','COMMITTED','ABANDONED')),
  inventory_json TEXT,
  artifacts_json TEXT,
  created_at TEXT NOT NULL,
  committed_at TEXT
);
CREATE INDEX generation_attempt_state ON artifact_generations(state, attempt_id);
CREATE TABLE generation_heads (
  project_id TEXT NOT NULL,
  output_group TEXT NOT NULL,
  subject TEXT NOT NULL,
  generation_id TEXT NOT NULL REFERENCES artifact_generations(generation_id),
  PRIMARY KEY(project_id, output_group, subject)
);

CREATE TABLE generation_pruned_files (
    project_id TEXT NOT NULL,
    run_accession TEXT NOT NULL,
    producer_generation_id TEXT NOT NULL REFERENCES artifact_generations(generation_id),
    consumer_generation_id TEXT NOT NULL REFERENCES artifact_generations(generation_id),
    quant_manifest_sha256 TEXT NOT NULL,
    path TEXT NOT NULL,
    artifact_json TEXT NOT NULL,
    recorded_at TEXT NOT NULL,
    PRIMARY KEY (producer_generation_id, path, consumer_generation_id)
);
CREATE INDEX generation_pruning_producer ON generation_pruned_files(project_id, producer_generation_id, path);

CREATE TABLE eligibility_decisions (
    decision_id TEXT PRIMARY KEY,
    project_id TEXT NOT NULL,
    run_accession TEXT NOT NULL,
    fingerprint TEXT NOT NULL,
    descriptor_json TEXT NOT NULL,
    created_at TEXT NOT NULL
);
CREATE INDEX eligibility_history ON eligibility_decisions(project_id, run_accession, created_at);
CREATE TABLE eligibility_heads (
    project_id TEXT NOT NULL,
    run_accession TEXT NOT NULL,
    decision_id TEXT NOT NULL REFERENCES eligibility_decisions(decision_id),
    PRIMARY KEY(project_id, run_accession)
);

CREATE TABLE reference_selection (
    project_id TEXT PRIMARY KEY,
    generation_id TEXT NOT NULL REFERENCES artifact_generations(generation_id),
    fingerprint TEXT NOT NULL,
    descriptor_json TEXT NOT NULL,
    updated_at TEXT NOT NULL
);

-- Resolutions are immutable. Replacing the head never deletes runs or results.
CREATE TABLE cohorts (
  cohort_id TEXT PRIMARY KEY,
  project_id TEXT NOT NULL REFERENCES projects(project_id),
  descriptor_json TEXT NOT NULL,
  created_at TEXT NOT NULL
);

CREATE TABLE cohort_heads (
  project_id TEXT PRIMARY KEY REFERENCES projects(project_id),
  cohort_id TEXT NOT NULL REFERENCES cohorts(cohort_id)
);

CREATE TABLE metadata_publications (
  publication_id TEXT PRIMARY KEY,
  project_id TEXT NOT NULL REFERENCES projects(project_id),
  descriptor_json TEXT NOT NULL,
  created_at TEXT NOT NULL
);
CREATE TABLE metadata_heads (
  project_id TEXT PRIMARY KEY REFERENCES projects(project_id),
  publication_id TEXT NOT NULL REFERENCES metadata_publications(publication_id),
  installed_id TEXT REFERENCES metadata_publications(publication_id)
);

CREATE TABLE generation_files (
  generation_id TEXT NOT NULL REFERENCES artifact_generations(generation_id),
  path TEXT NOT NULL,
  sha256 TEXT NOT NULL,
  bytes INTEGER NOT NULL,
  PRIMARY KEY (generation_id, path)
);
CREATE INDEX generation_files_identity ON generation_files(path, sha256, bytes);
CREATE TABLE generation_dependencies (
  consumer_generation_id TEXT NOT NULL REFERENCES artifact_generations(generation_id),
  producer_generation_id TEXT NOT NULL REFERENCES artifact_generations(generation_id),
  producer_seal_sha256 TEXT NOT NULL,
  role TEXT NOT NULL,
  path TEXT NOT NULL,
  artifact_json TEXT NOT NULL,
  PRIMARY KEY (consumer_generation_id, role, path),
  CHECK(consumer_generation_id <> producer_generation_id)
);
CREATE INDEX generation_dependencies_producer ON generation_dependencies(producer_generation_id);

-- Requests are scoped by project, output contract, stage and subject. Selecting
-- an old result never changes its immutable producer attempt or commit time.
CREATE INDEX generation_request_lookup ON artifact_generations
  (project_id, output_group, stage, subject, request_sha256, state, committed_at);

CREATE TABLE scientific_requests (
  project_id TEXT NOT NULL,
  request_sha256 TEXT NOT NULL,
  stage TEXT NOT NULL,
  policy_sha256 TEXT NOT NULL,
  request_json TEXT NOT NULL,
  PRIMARY KEY (project_id, request_sha256)
);
CREATE INDEX scientific_request_policy ON scientific_requests(project_id,stage,policy_sha256);

CREATE TABLE generation_input_bindings (
  binding_id TEXT PRIMARY KEY,
  project_id TEXT NOT NULL,
  generation_id TEXT NOT NULL REFERENCES artifact_generations(generation_id),
  attempt_id TEXT NOT NULL REFERENCES job_attempts(attempt_id),
  binding_sha256 TEXT NOT NULL,
  binding_json TEXT NOT NULL
);
CREATE INDEX generation_binding_consumer ON generation_input_bindings(project_id,generation_id);
CREATE TABLE generation_binding_heads (
  project_id TEXT NOT NULL,
  output_group TEXT NOT NULL,
  subject TEXT NOT NULL,
  binding_id TEXT NOT NULL REFERENCES generation_input_bindings(binding_id),
  PRIMARY KEY(project_id,output_group,subject)
);
CREATE TABLE generation_binding_pruning (
  producer_generation_id TEXT NOT NULL REFERENCES artifact_generations(generation_id),
  path TEXT NOT NULL,
  binding_id TEXT NOT NULL REFERENCES generation_input_bindings(binding_id),
  binding_sha256 TEXT NOT NULL,
  quant_manifest_sha256 TEXT NOT NULL,
  artifact_json TEXT NOT NULL,
  PRIMARY KEY(producer_generation_id,path,binding_id)
);

CREATE TABLE generation_keeps (
  generation_id TEXT PRIMARY KEY REFERENCES artifact_generations(generation_id),
  label TEXT NOT NULL,
  created_at TEXT NOT NULL
);
CREATE TABLE generation_retirements (
  generation_id TEXT PRIMARY KEY REFERENCES artifact_generations(generation_id),
  project_id TEXT NOT NULL,
  state TEXT NOT NULL CHECK(state IN ('TRASHING','TRASHED','RESTORING','PURGING','PURGED')),
  inventory_sha256 TEXT NOT NULL,
  artifacts_sha256 TEXT NOT NULL,
  payload_inventory_json TEXT NOT NULL,
  seal_sha256 TEXT NOT NULL,
  operation_id TEXT NOT NULL,
  trashed_at_ms INTEGER NOT NULL,
  purge_after_ms INTEGER NOT NULL
);

CREATE TABLE file_trash (
  trash_id TEXT PRIMARY KEY,
  project_id TEXT NOT NULL,
  run_accession TEXT NOT NULL,
  canonical_source TEXT NOT NULL,
  operation_id TEXT NOT NULL,
  state TEXT NOT NULL CHECK(state IN ('MOVING','TRASHED','RESTORING','RESTORED','PURGING','PURGED')),
  descriptor_json TEXT NOT NULL,
  descriptor_sha256 TEXT NOT NULL,
  created_at_ms INTEGER NOT NULL,
  purge_after_ms INTEGER NOT NULL
);
CREATE UNIQUE INDEX file_trash_active_source ON file_trash(project_id,canonical_source)
  WHERE state IN ('MOVING','TRASHED','RESTORING','PURGING');
CREATE INDEX file_trash_operation ON file_trash(project_id,operation_id,state);

CREATE INDEX file_trash_run ON file_trash(project_id,run_accession,created_at_ms);
CREATE INDEX file_trash_source ON file_trash(project_id,canonical_source,created_at_ms);

-- Unpublished data never becomes a scientific result through cleanup or restore.
CREATE TABLE unpublished_generation_trash (
  generation_id TEXT PRIMARY KEY REFERENCES artifact_generations(generation_id),
  project_id TEXT NOT NULL,
  state TEXT NOT NULL CHECK(state IN ('TRASHING','TRASHED','RESTORING','PURGING','PURGED')),
  descriptor_json TEXT NOT NULL,
  descriptor_sha256 TEXT NOT NULL,
  trashed_at_ms INTEGER NOT NULL,
  purge_after_ms INTEGER NOT NULL
);

CREATE TRIGGER run_progress_reject_analysis_insert BEFORE INSERT ON runs
WHEN NEW.state IN ('DE_RUNNING','DE_DONE','DE_FAILED','CORR_RUNNING','CORR_DONE','CORR_FAILED')
BEGIN SELECT RAISE(ABORT, 'cohort analysis states cannot be stored as run progress'); END;
CREATE TRIGGER run_progress_reject_analysis_update BEFORE UPDATE OF state ON runs
WHEN NEW.state IN ('DE_RUNNING','DE_DONE','DE_FAILED','CORR_RUNNING','CORR_DONE','CORR_FAILED')
BEGIN SELECT RAISE(ABORT, 'cohort analysis states cannot be stored as run progress'); END;

CREATE TABLE export_publications (
  attempt_id TEXT PRIMARY KEY REFERENCES job_attempts(attempt_id),
  project_id TEXT NOT NULL,
  stage TEXT NOT NULL CHECK (stage IN ('export', 'survey')),
  staged_name TEXT NOT NULL,
  device INTEGER NOT NULL,
  inode INTEGER NOT NULL,
  state TEXT NOT NULL CHECK (state IN ('STAGED', 'PUBLISHED', 'RECOVERED', 'ORPHANED', 'MISSING')),
  UNIQUE (project_id, staged_name)
);
CREATE INDEX export_publications_recovery ON export_publications(project_id, state);

-- Operational associations leave original seals, requests and registries intact.
CREATE TABLE generation_shared_views (
  project_id TEXT NOT NULL REFERENCES projects(project_id),
  generation_id TEXT NOT NULL REFERENCES artifact_generations(generation_id),
  artifact_path TEXT NOT NULL,
  descriptor_json TEXT NOT NULL,
  descriptor_sha256 TEXT NOT NULL,
  state TEXT NOT NULL CHECK(state IN ('PREPARED','COMMITTED')),
  method TEXT CHECK(method IN ('reflink','copy')),
  view_identity_json TEXT,
  CHECK((state='PREPARED' AND method IS NULL AND view_identity_json IS NULL)
     OR (state='COMMITTED' AND method IS NOT NULL AND view_identity_json IS NOT NULL)),
  PRIMARY KEY(project_id,generation_id,artifact_path)
);
CREATE INDEX generation_shared_views_path ON generation_shared_views(project_id,artifact_path);

-- An execution-only cache for reference indexes and sealed downloads.
CREATE TABLE reference_index_digests (
  path TEXT PRIMARY KEY NOT NULL,
  generation_id TEXT NOT NULL REFERENCES artifact_generations(generation_id) ON DELETE CASCADE,
  identity TEXT NOT NULL CHECK(length(identity) <= 512),
  sha256 TEXT NOT NULL CHECK(length(sha256) = 64)
);
