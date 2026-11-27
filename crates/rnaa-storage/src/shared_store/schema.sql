CREATE TABLE blobs (
    sha256 TEXT PRIMARY KEY,
    bytes INTEGER NOT NULL CHECK(bytes >= 0),
    state TEXT NOT NULL CHECK(state IN ('LIVE','TRASHING','TRASHED','RESTORING','DELETING','DELETED')),
    legacy_hold INTEGER NOT NULL CHECK(legacy_hold IN (0,1)),
    trashed_at_ms INTEGER,
    purge_after_ms INTEGER,
    created_at TEXT NOT NULL
);
CREATE TABLE owners (
    sha256 TEXT NOT NULL REFERENCES blobs(sha256),
    project_db TEXT NOT NULL,
    project_id TEXT NOT NULL,
    artifact_path TEXT NOT NULL,
    state TEXT NOT NULL CHECK(state IN ('PREPARED','COMMITTED')),
    generation_id TEXT,
    created_at TEXT NOT NULL,
    PRIMARY KEY(sha256,project_db,project_id,artifact_path)
);
CREATE TABLE pins (
    pin_id TEXT PRIMARY KEY,
    sha256 TEXT NOT NULL REFERENCES blobs(sha256),
    owner TEXT NOT NULL,
    created_at TEXT NOT NULL
);
CREATE INDEX pins_blob ON pins(sha256);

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

CREATE TABLE blob_copies (
    sha256 TEXT PRIMARY KEY REFERENCES blobs(sha256),
    bytes INTEGER NOT NULL CHECK(bytes >= 0),
    state TEXT NOT NULL CHECK(state IN ('PREPARED','WRITING','INSTALLED')),
    directory_identity_json TEXT,
    file_identity_json TEXT,
    CHECK ((state='PREPARED' AND directory_identity_json IS NULL AND file_identity_json IS NULL)
        OR (state IN ('WRITING','INSTALLED') AND directory_identity_json IS NOT NULL AND file_identity_json IS NOT NULL))
);

PRAGMA user_version=6;
PRAGMA application_id=1380860225;
