-- Discovery only: a row cannot attest a result without its live project seal.
CREATE TABLE shared_results (
    entry_id INTEGER PRIMARY KEY AUTOINCREMENT,
    output_group TEXT NOT NULL,
    stage TEXT NOT NULL,
    request_sha256 TEXT NOT NULL,
    project_db TEXT NOT NULL,
    project_id TEXT NOT NULL,
    generation_id TEXT NOT NULL,
    created_at TEXT NOT NULL,
    UNIQUE(output_group,stage,request_sha256,project_db,generation_id)
);
CREATE INDEX shared_results_request ON shared_results(output_group,stage,request_sha256,entry_id DESC);
PRAGMA user_version=3;
