# ADR 0045 Retire the project blob mirror

The shared store's catalog records blob ownership. Project artifact rows
carry the blob ID and shared path for ordinary publications. Retained
generations use their checked association in `generation_shared_views`.
Preparation, project commit, and owner finalization follow these records.

New projects omit the redundant `shared_blobs` and `shared_blob_refs`
tables. Current readers use artifact links and retained associations in
earlier projects as well. This removes duplicate writes from publication,
reuse, and retained-view migration.

Rust callers publish artifact links as part of their generation records.
`Generation::commit_outcome_checked` and `Publication::commit` take one
catalog completion callback. The transaction writes output registrations,
generation and dependency records, and the final job outcome together.
