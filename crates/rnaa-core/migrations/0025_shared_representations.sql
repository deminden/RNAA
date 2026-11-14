-- Separate sharing intents protect derived bytes without changing scientific records.
CREATE TABLE generation_shared_representations (
  project_id TEXT NOT NULL REFERENCES projects(project_id),
  generation_id TEXT NOT NULL REFERENCES artifact_generations(generation_id),
  operation_id TEXT NOT NULL,
  descriptor_json TEXT NOT NULL,
  descriptor_sha256 TEXT NOT NULL,
  state TEXT NOT NULL CHECK(state IN ('PREPARED','COMMITTED')),
  PRIMARY KEY(project_id,operation_id),
  FOREIGN KEY(project_id,operation_id)
    REFERENCES generation_representations(project_id,operation_id)
);
CREATE INDEX generation_shared_representations_generation
  ON generation_shared_representations(project_id,generation_id,state);

-- Older maintenance binaries do not know these roots. Stop their durable
-- retirement/purge intent before they can move any protected filesystem data.
CREATE TRIGGER shared_representation_blocks_retirement_insert
BEFORE INSERT ON generation_retirements
WHEN EXISTS(SELECT 1 FROM generation_shared_representations
            WHERE project_id=NEW.project_id AND generation_id=NEW.generation_id
              AND state='PREPARED')
BEGIN SELECT RAISE(ABORT,'pending representation sharing protects its generation'); END;
CREATE TRIGGER shared_representation_blocks_retirement_update
BEFORE UPDATE ON generation_retirements
WHEN EXISTS(SELECT 1 FROM generation_shared_representations
            WHERE project_id=NEW.project_id AND generation_id=NEW.generation_id
              AND state='PREPARED')
BEGIN SELECT RAISE(ABORT,'pending representation sharing protects its generation'); END;
CREATE TRIGGER shared_representation_requires_live_generation
BEFORE INSERT ON generation_shared_representations
WHEN EXISTS(SELECT 1 FROM generation_retirements
            WHERE project_id=NEW.project_id AND generation_id=NEW.generation_id)
BEGIN SELECT RAISE(ABORT,'restore the generation before sharing a representation'); END;
CREATE TRIGGER shared_representation_state_is_monotonic
BEFORE UPDATE OF state ON generation_shared_representations
WHEN OLD.state='COMMITTED' AND NEW.state<>'COMMITTED'
BEGIN SELECT RAISE(ABORT,'committed representation sharing cannot become pending'); END;
