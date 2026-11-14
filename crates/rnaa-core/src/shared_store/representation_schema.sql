-- A missing representation intent must never look like an abandoned BYTE owner.
ALTER TABLE owners ADD COLUMN authority TEXT NOT NULL DEFAULT 'ARTIFACT'
  CHECK(authority IN ('ARTIFACT','REPRESENTATION'));
ALTER TABLE owners ADD COLUMN authority_sha256 TEXT
  CHECK((authority='ARTIFACT' AND authority_sha256 IS NULL)
     OR (authority='REPRESENTATION' AND authority_sha256 IS NOT NULL
         AND length(authority_sha256)=64));
PRAGMA user_version=5;
PRAGMA application_id=1380860225;
