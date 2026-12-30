# Exporting analysis tables

```sh
rnaa export --what counts --format csv
rnaa export --what transcripts --format tsv
rnaa export --what unique --format tsv
rnaa export --what normalized --format tsv
rnaa export --what vst
rnaa export --what vst --format h5ad
rnaa export --what de
rnaa export --what correlation
rnaa export --what all --format csv
rnaa export --what all --require-current-cohort
rnaa export --what all --require-current-admission
rnaa export --what all --require-current-design
rnaa export --what all --require-current
```

`transcripts` projects selected sealed native HDF5 quantifications into
`quant/<generation-id>/` as exact-value TSV or CSV. Provenance includes
source manifests and run identities. This selection attests frozen results.
Current cohort, admission, design, and request flags apply to analysis tables.
[Quantification storage](quant-storage.md)

New native DE results, size factors, raw/normalized counts, transforms, adjusted
matrices and dense correlations are HDF5-backed. `de` projects both
plain and annotated results from each sealed HDF5 source; `all` also includes size
factors. Matrix selections generate plain and annotated projections under
their original text table names. Export TSV-era numerical results with the
RNAA release that produced them, or rerun the stage for native HDF5.
[Analysis storage](analysis-storage.md)

`unique` writes `de/unique_forward` and `de/unique_reverse`: for each gene and sample, the
fragments that belong to that gene only, by library orientation. Genes and samples are
in the order of the gene counts, and technical runs of a sample are added. The tables exist
when every run was quantified with [`--unique-counts`](operations.md#unique-counts-by-orientation)
before `rnaa deseq2`. `all` includes them when they exist.

`--format h5ad` writes one AnnData file per selected sample matrix
(`--what counts`, `normalized` or `vst`): `X` is samples x genes (counts as
uint32, transformed values as float64), `obs` holds sample names and `var` gene
identifiers with `symbol` and `biotype` when the matrix is annotated. It opens
with `anndata.read_h5ad` (checked with anndata 0.13) and needs native HDF5
sources. DE tables and correlation outputs export as TSV or CSV.
`X` uses chunked Deflate compression. RNAA holds the transposed
array and encoded chunks within the export's memory allowance and writes
the file directly to disk.

Correlation edge tables and their annotations export from native HDF5 to
TSV or CSV. Module and enrichment tables use TSV sources.

## One directory per run

```sh
rnaa export --per-run results/
```

Each run with counts gets a directory with fixed names, so a workflow need not search
RNAA's internal directories:

| File | Content |
| --- | --- |
| `abundance.h5` | Transcripts: estimated counts, TPM and lengths |
| `classes.kec` | Reads by the set of transcripts that they fit. `rnaa export --kallisto DIR` draws `bootstraps.h5` from it, in kallisto's `abundance.h5` format |
| `bootstrap_summary.h5` | Only of runs counted with `--bootstraps N`: mean and standard deviation of the bootstrap samples of each transcript |
| `gene_counts.tsv` | Genes: `gene_id`, `gene_name`, `est_counts` and `tpm`, each the plain sum over the gene's transcripts in the project's reference |
| `unique_counts.tsv` | Fragments of one gene only, with `--unique-counts` |
| `run_info.json` | Mapping rates of the run |
| `fasterp.json` | Trimming report, with `--preprocess` |
| `manifests/` | `download.json`, `extract.json`, `preprocess.json`, `quant.json` and `reference.json`, as far as the run has them |
| `rnaa_run.json` | Run, sample, reference, and size and SHA-256 of each file |

The gene table is not rounded or scaled. `rnaa_run.json` gives the counts of transcripts
without a gene as `est_counts_without_gene`. A directory appears complete or not at all.
Repeating the command writes only new and changed runs. It works with the counts that the
project has, and does not check them against the current settings. A run that was
counted with an earlier reference is an error.

Runs that the [trimming limits](operations.md#trimming-limits) exclude have no directory.
`excluded_runs.tsv` lists them with the limits that they crossed and their reads per
reason, and `excluded/RUN.fasterp.json` is the trimming report of each.

## Draws for each sample

```bash
rnaa export --draws draws/ --bootstraps 48                                   # all counted runs of the project
rnaa export --draws draws/ --bootstraps 48 --runs /shared/queue/runs --samples samples.tsv   # without a project
```

This draws bootstrap samples from the read classes and writes one small file for each biological sample, about 50 MB for 48 draws of a human sample. The
[runs of a sample](technical-runs.md) are added up, draw by draw. `--runs` takes directories from `--per-run` or a queue, and `--samples` a table with the columns `run` and `sample`.
Without a table, each run is a sample. Runs that the table does not name are left out.

`samples.tsv` in the directory lists `sample`, `file`, `draws`, `reads`, `runs` and `sha256`. `SAMPLE.json` beside each file, and `/aux/call` in it, have all that the draws follow from: the seed, read classes
and abundances of each run, the reference, a checksum of the names and lengths of the transcripts in their order, and the versions.

- **A sum without some of its runs is not written.** The command names such samples, writes the others, and ends with an error. Count the runs, or take them out with `rnaa remove`. Runs that
  [trimming limits](operations.md#trimming-limits) or [limits for samples](operations.md#limits-for-biological-samples) exclude are left out, as in tests.
- **Again and further.** A complete file with the same origin is kept, so a command that was interrupted goes on. More draws later do not change the first ones.
- **Several jobs.** `--shard 2/8` with `--runs` writes the second of eight parts, and `samples.2-of-8.tsv`. The same command without it checks all files and writes `samples.tsv`.
- **For `deseq2` too.** `--bootstrap-cache DIR` keeps what [`deseq2`](guide.md#drawing-once-for-several-projects) needs, so that it does not draw again.
- **Values of each run.** For samples with several runs, `--per-run-values` also writes `SAMPLE.runs.h5`, described [below](#values-of-each-run).

Each file has the compact layout of
[kallistors](https://github.com/deminden/kallistors/blob/main/docs/bootstraps.md#compact-matrix):

| Dataset | Content |
| --- | --- |
| `/bootstrap_matrix/est_counts` | Estimated counts, 32-bit, transcripts × draws. The same draw in all rows is one joint estimate |
| `/bootstrap_matrix/transcripts` | The place of each row's transcript in `/aux/ids`, from 0. All others are 0 in every draw |
| `/est_counts`, `/aux/ids`, `/aux/lengths` | Counts, names and lengths of all transcripts |
| `/aux/eff_lengths` | Effective lengths. With several runs, those that keep the total abundance |

```python
import h5py
with h5py.File("draws/SAMN00000001.h5") as f:
    names = f["aux/ids"][:].astype(str)[f["bootstrap_matrix/transcripts"][:]]
    draws = f["bootstrap_matrix/est_counts"][:]
```

The draws are the same as those that `deseq2` and `--kallisto` use. The first 20 of 48 are those of 20.

### Values of each run

A transcript has another effective length in each run, so shares of isoforms in a draw need the runs one by one: the abundance is the sum over the runs of count / effective length.
`SAMPLE.runs.h5` has what that takes:

| Dataset | Content |
| --- | --- |
| `/runs` | The runs of the sample |
| `/eff_lengths`, `/est_counts` | Of all transcripts in each run, runs × transcripts |
| `/draws` | 32-bit, runs × rows × draws |
| `/transcripts` | The transcript of each row, as in `/bootstrap_matrix/transcripts` |
| `/transcripts_sha256` | As in `SAMPLE.json`, to be sure of the order |

```python
with h5py.File("draws/SAMN00000001.runs.h5") as f:
    rows = f["transcripts"][:]
    mass = (f["draws"][:] / f["eff_lengths"][:][:, rows, None]).sum(axis=0)   # transcripts × draws
```

RNAA reads the file again and checks that it gives the counts, the TPM and all draws of the sample. `SAMPLE.json` has its checksum.

## Analysis tables

The default selection is `all` and the default format is `tsv`. Every successful
command prints the path of a new directory under the project's `exports/`. The
`de/` and `corr/` subdirectories contain selected tables; `provenance/` retains
their registered source manifests. `export-manifest.json` records the exact source
generation and file checksums, output checksums, and table row/column counts.
Original provenance may contain local paths and analysis details; inspect it before
sharing an export.

An export is a **frozen snapshot of selected sealed generations**. It checks the
generation inventory before and after copying, verifies the bytes actually read
against each source checksum, and refuses a changed or corrupt source. It does
not reconstruct scientific requests or prove that the selected
results match the project's current cohort, metadata, reference or settings. The
DE and correlation heads in an `all` export may have different inputs. Rerun the
relevant analysis and inspect its provenance when current or mutually consistent
results are required. The command prints this scope and the manifest records it.

`--require-current-cohort` checks that every selected generation recorded the
same biological-sample/run membership as the currently resolved active cohort.
The check rejects unresolved or changed cohort selectors and rechecks the catalog
at publication. The manifest records the checked cohort digest. This option does
**not** validate current QC eligibility, quantification inputs, reference,
metadata values, scientific settings or compatibility between generations. It is
not a full freshness check. Without the option, frozen historical exports remain
available even if the current cohort has changed.

`--require-current-admission` also verifies the recorded QC eligibility and
quantified abundance identities for the active cohort, and the selected analysis
reference and its current source files. It implies the cohort check. It observes
existing QC decisions and refuses missing or changed evidence rather than
refreshing it. This may take time to hash current inputs, and a busy run prevents
the check. Scientific model options, metadata values and every other analysis
input are **not** fully revalidated; this is not a full freshness check. The
manifest records the eligibility and reference digests and their limited scope.

`--require-current-design` implies the admission check. For DE it verifies
the recorded producer request, engine identity, sample membership, normalized
model columns, and minimum replication for the recorded contrasts. It also
checks the configured DE model settings. Rerun normalization or DE if the
producer uses an earlier algorithm or engine. For correlation it reconstructs
the configured adjustment design. The export records which designs were
checked and a checksum of the current samplesheet. Changes to unused metadata
preserve a matching design. The full request check also compares current
contrast selections.
Correlation method, gene selection, pathway options and all other scientific
inputs or settings are also outside this check. It is not a full freshness check.
The check uses temporary metadata copies and memory/disk estimates, including an
allowance based on the size of a selected external matrix. These are not hard
limits; large or unusually complex designs may still exceed them. A killed
process can leave its temporary design metadata under `.rnaa_support`. The live
samplesheet is checked before publication but external edits are not locked.
For external matrices, sample-metadata preparation reads a size-bounded
header. Strict validation uses a verified digest and reconstructs the model
within the admitted file-size bound. A changed file fails validation. During
export planning, RNAA reads the registered output inventory and authenticates
the files it opens for size estimates. After acquiring write capacity, it
verifies each selected generation in full before staging any output.

`--require-current` implies the preceding checks and reconstructs the supported
current scientific requests, including current contrast selections, correlation
method, matrix and gene selection, module settings and output options, engine
identities, and current native or explicitly declared external quantification
evidence. Correlation using the selected DE VST matrix verifies its producing DE
request, even when the export selects correlation alone. For an independently
supplied matrix, the selected file, current metadata and relevant options are
checked; correlation-only export does not require a DE result. Gene-list and
pathway files are checked against their recorded identities. The manifest identifies
the checked generations and request digests.

Module options from the latest correlation invocation are stored in project
configuration, including the resolved pathway-file path. Running correlation
without `--module-gmt` clears those options. Older module results that lack these
settings fail closed until correlation is rerun. The latest explicit external
matrix path is also stored in project configuration; running correlation without
`--matrix` selects the current DE matrix again. Older external-matrix results
without a saved selection may need correlation to be rerun. The external matrix
check attests its current bytes and metadata, not how its values were generated.
Generation exports require a native lineage seal. To export results with a
pre-epoch seal, use the earlier RNAA release that wrote or imported them.
Current-request validation observes current evidence at execution time;
external files and configuration are not locked against outside edits, so operators
must keep project inputs stable while it runs. External quantification declarations
attest supplied data and reference binding, not the provenance of upstream reads.

CSV conversion preserves field values and ordering, including quoted fields. It
does not change the canonical source artifacts. An explicit selection with no matching
sealed outputs fails. Unsupported formats/selections and capacity failures also
return a nonzero status. A project-owned export job and generation reader pin
coordinate with analysis and cleanup. The shared resource pool reserves estimated
CPU, memory and disk for inspection and writing; estimates are cooperative, not
operating-system limits. Inspection inventories and guards are discarded before
waiting for write capacity, then rebuilt and compared under the write reservation.
Changed selection or resource estimates fail before creating a staging directory.
Source hashing and conversion reads/writes check cancellation in bounded chunks,
including inside a single large CSV record. Inspection first measures encoded
metadata for the selected project DE/correlation heads in SQLite. Its claim
includes a decoding allowance; a scoped catalog view rejects oversized seal,
artifact and scientific-request JSON before copying it into Rust strings. Disk
seal witnesses have the same byte limit, including a bounded read if they grow.
Payload verification streams files against the sealed inventory instead of
building another complete inventory. It stops on unexpected files, entry-budget
exhaustion, or nesting deeper than 64 levels. Hashing checks job cancellation.
The selected metadata size determines the byte/entry budgets; growth can fail the
export and require a retry with a new plan. Strict exports additionally size their
claim from run, normalized-metadata, selector, active-cohort and catalog-config
lengths. Those catalog collections check aggregate bytes and row counts before
copying SQLite cells. Active-cohort loading reads only its selected run members. Design reconstruction admits the sample-sheet byte size and uses a
bounded reader that hashes the bytes actually consumed and verifies the file
observation before accepting them. Growth or temporary edits fail instead of
publishing a stale metadata interpretation. Strict-export configuration reloads
also use the admitted `rnaa.toml` byte size and checked reads. Growing the file
during validation requires a retry, even when the addition is only a comment.
Configuration parsing and semantic validation are unchanged.

Planning follows recorded producer edges. Selected metadata and the largest
reachable producer document contribute to the claim. RNAA verifies each producer
document individually. Ambiguous owner lookup stops after a second match.
Initial configuration loading, SQLite and native buffers contribute additional
process memory. The write estimate conservatively budgets 32 times the largest source file plus
per-file metadata, so large inputs can be refused even when actual usage would fit.
The final manifest has a separate reserved size limit; exceptionally large
provenance metadata can cause the export to fail without publishing a bundle.
Manifest writing checks for cancellation during serialization.

Tables are staged in a private directory and published by a same-filesystem,
no-replacement rename after validation. Ordinary failures and cancellation remove
the temporary directory and preserve previous exports. A killed process can leave
staged data or a renamed bundle. On the next export or survey, after the previous
job lease has expired, RNAA checks its catalog record and the directory's filesystem
identity. It moves matching unfinished staging to `.rnaa-recovered-*` for
inspection and records renamed bundles as orphaned. Recovery never deletes these
directories or marks an interrupted job successful. Conflicting, replaced or
untracked paths are left untouched. Recovery events include the prior attempt ID
and the path relative to `exports/`.

Only directories registered by this version can be recovered automatically;
older leftovers and the small window before registration require manual
inspection. Power-loss durability remains unqualified. Publication and job
completion are fenced in one SQLite transaction, and a process-exit test covers
the rename/commit boundary. Inspect an orphaned bundle and its manifest before use.

## Summary report

`rnaa report --project` writes `reports/project.md` from the project's published
DE and correlation generations. Use `--out` to choose the destination. The
report reads sealed DE result and size-factor tables as native HDF5. It
names the generations it used and includes cohort QC, size factors,
dispersion fit, sample PCA, significant-gene counts by contrast, modules, top
enriched pathways, and recorded software and reference versions. Current
preprocessing QC and run status come from the catalog. Mapping rates use the
sealed `run_info.json` for the quantification generation shown on each row.
An em dash indicates missing measurements, such as for imported counts with
no recorded mapping statistics. Rerunning the command replaces the report
atomically after verifying the selected analysis generations.

`rnaa report [EXPORT_DIR]` writes one Markdown file summarising an export (by
default the newest one, to `reports/<export name>.md`): samples and size factors
(flagging values more than four-fold from the median), the recorded PCA of the
up to 500 most variable genes of the variance-stabilised matrix, each contrast's tested,
significant (`--alpha`, default 0.1), up and down counts with its top genes,
correlation edge counts (and edges with q < 0.05 when present), modules and their
top over-represented pathways. It reads only the export directory, so it also
works on an export copied to another machine.

The PCA section also reports each sample's median Pearson correlation with its
peers across the same genes. With at least five comparable samples, it flags
values below the cohort median by the larger of 0.05 or three scaled median
absolute deviations. The report shows the producer's condition and contrast
flags when each study supplies only one level. It also shows recorded
associations of the leading PCs with metadata outside the fitted design at
`R²` or `η²` of at least 0.50. These flags leave sample inclusion decisions to
the reader. The DE settings section records the dispersion fit and labels
centred size factor summaries from gene-by-sample length-offset models.

Fresh `rnaa normalize` and `rnaa deseq2` runs also evaluate cohort QC while the
transformed counts are in memory. The DE manifest's `parameters.cohort_qc`
records scores, flags, metadata associations and study confounding for the
cohort used in that generation. Per-contrast checks consider only samples in
the two contrasted levels. Project reports display these recorded diagnostics.
Export reports read them from `provenance/de/deseq2_manifest.json`. Regenerate
and export older DE results to produce a report with cohort QC.

For human and mouse reference presets, the same manifest records marker
expression for samples with a declared `sex` of `female` or `male` (`F` and
`M` also work). A check requires a uniquely annotated XIST/Xist and at least
two uniquely annotated Y markers. Each detected marker requires at least ten
rounded counts and one count per million across the imported gene matrix.
The report flags two detected Y markers with a female label, XIST/Xist with
a male label and no detected Y markers, or simultaneous XIST/Xist and two Y
markers. These are review thresholds for expression evidence. The manifest
retains marker counts and the library total for interpretation.
[Human panel](https://doi.org/10.1093/nargab/lqag006) · [Mouse panel](https://pmc.ncbi.nlm.nih.gov/articles/PMC11463670/)
