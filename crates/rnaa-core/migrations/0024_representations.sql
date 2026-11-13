-- Derived bytes have separate operational authority; scientific registries stay frozen.
CREATE TABLE generation_representations (
  project_id TEXT NOT NULL REFERENCES projects(project_id),
  generation_id TEXT NOT NULL REFERENCES artifact_generations(generation_id),
  source_path TEXT NOT NULL,
  encoder_key TEXT NOT NULL,
  operation_id TEXT NOT NULL,
  descriptor_json TEXT NOT NULL,
  descriptor_sha256 TEXT NOT NULL,
  state TEXT NOT NULL CHECK(state IN ('PREPARED','WRITING','COMMITTED')),
  directory_identity_json TEXT,
  file_identity_json TEXT,
  CHECK((state='PREPARED' AND directory_identity_json IS NULL AND file_identity_json IS NULL)
     OR (state IN ('WRITING','COMMITTED') AND directory_identity_json IS NOT NULL AND file_identity_json IS NOT NULL)),
  PRIMARY KEY(project_id,generation_id,source_path,encoder_key),
  UNIQUE(project_id,operation_id)
);
CREATE INDEX generation_representations_generation ON generation_representations(project_id,generation_id,state);
ALTER TABLE generation_retirements ADD COLUMN representations_json TEXT;
