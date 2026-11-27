# ADR 0044 Use the canonical publication entry points

Prepared generation publication uses `Generation::commit_outcome_checked`.
Rust callers of `commit_prepared` supply `JobOutcome::Succeeded`, `None`,
and their fence. Callers of `commit_outcome` supply their fence with the
existing outcome and message. `Fence::never()` supplies the previous
caller behavior for fixtures. Generation ownership checks still run.
The completion callback now includes all caller catalog changes inside the
transaction. [Project blob mirror decision](0045-retire-the-project-blob-mirror.md)

Analysis callers with verified producer outputs use
`AnalysisRequest::write_manifest` to attach the scientific request and
write the witnessed JSON. Callers that used `bind_manifest` followed by
`ManifestArtifact::write_json_checked` now pass the output kind, path and
byte limit together. This removes repeated publication code and gives DE
and correlation one implementation for manifest binding and writing.

Shared blob callers now use `BlobPublication::publish_record`. Pass
`Some(reservation)` for the previous `materialize_record` behavior and
`None` to link an existing authenticated file to its owner without
replacing the file. Both paths check the record against the prepared blob
before setting the shared owner fields.
