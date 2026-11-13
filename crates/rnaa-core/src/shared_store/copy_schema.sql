CREATE TABLE blob_copies (
    sha256 TEXT PRIMARY KEY REFERENCES blobs(sha256),
    bytes INTEGER NOT NULL CHECK(bytes >= 0),
    state TEXT NOT NULL CHECK(state IN ('PREPARED','WRITING','INSTALLED')),
    directory_identity_json TEXT,
    file_identity_json TEXT,
    CHECK ((state='PREPARED' AND directory_identity_json IS NULL AND file_identity_json IS NULL)
        OR (state IN ('WRITING','INSTALLED') AND directory_identity_json IS NOT NULL AND file_identity_json IS NOT NULL))
);
PRAGMA user_version=4;
