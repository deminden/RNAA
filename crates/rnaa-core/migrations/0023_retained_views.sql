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
