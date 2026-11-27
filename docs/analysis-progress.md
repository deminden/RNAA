# Run progress and cohort analysis

Each run records its own download, verification, preprocessing and quantification
progress. Normalization, differential expression and correlation operate on a
frozen cohort and record their attempts, errors and completion separately.
An analysis success, historical selection, publication failure or worker recovery
does not rewrite member run states, diagnostics or timestamps. An invalid count
input can still trigger the existing evidence-repair path; a progress label is
never sufficient proof that an artifact is usable.

Project-stage records give the current analysis summary. Durable attempts record
ownership and outcomes; sealed generation requests bind the specific cohort,
membership and scientific inputs. They are not independent per-run DE jobs.
Changing active membership invalidates the analysis summary while retaining the
excluded runs and their histories. An explicit compatible matrix can be correlated
with quantified cohort members without first inventing DE completion.

`rnaa status` prints `run_progress_model`, individual `cohort_stage` records,
and `cohort_stage_error` diagnostics. Ingest
counts, raw-byte totals and observed ingest throughput include active runs only.
Project-wide analysis is reported as zero or one completed stage. Empty cohorts
cannot report completed analysis. The live display calls analysis running only
when its project-stage record is `RUNNING`; failures and idle quantified cohorts
show waiting instead. A cohort's run count may exceed its biological sample count
when technical runs are pooled.

## Historical run labels

Before RNAA 0.3.1, individual runs could carry `DE_*` and `CORR_*` progress
labels. Migration `0021_run_progress` archived those labels, errors, and
timestamps in the immutable `legacy_run_analysis_states` table and restored
those runs to `QUANT_DONE`. The archives remain in catalogs from those builds.
The current catalog guards reject writes of the old labels. Current analysis
progress comes from project-stage records. `CLEANED` counts as quantified
progress for runs whose original inputs were pruned.

## Recovery evidence

Catalog tests verify rejection of all six old labels. Native CLI tests
compare complete run records after successful analysis, historical reuse and
injected publication failures. They also test quantified-only custom matrices and
cohort narrowing. Real child workers are killed during normalization, DE and
correlation attempts, then recovered after lease expiry while an independent
ingest owner remains live. Recovery fails the interrupted analysis attempt and
preserves both the member records and the live ingest owner.

These local checks do not establish power-loss behavior, prompt cancellation
inside numerical engines or supported-host release qualification.
