# Operations reference

Rust Nucleotide Alignment and Analytics.

RNAA is an RNA-seq survey pipeline for public cohorts. It resolves ENA accessions, downloads raw data with durable SQLite state, prepares transcriptome references, quantifies with kallistors, runs native Rust DE and normalization with rsdeseq2, and computes adjusted correlation outputs.

## Version

The current source uses rsdeseq2 0.14.2, kallistors 0.11.0, mincorr 0.5.1,
rsfgsea 0.5.1 and fasterp 0.4.0. Download release binaries for macOS
ARM64 or Linux x86-64/ARM64 from GitHub. Projects made with
0.5.0 to 0.6.3 open in 0.15.3 and need `rnaa quant` first, with the original
FASTQ files available. Those from 0.7.0 on keep their counts, except counts made
with `--strand forward` or `reverse`. Export older projects with their producing release, then
create a fresh one.
[Downloads](https://github.com/deminden/RNAA/releases) ·
[Changelog](../CHANGELOG.md) · [Upgrade guide](releasing.md#upgrade-from-an-earlier-release) ·
[Offline installation example](../examples/README.md)

## Capabilities

- project init, add, remove, resolve, status, doctor
- ENA resolution for run, experiment, sample, study, project and submission accessions of ENA, NCBI and DDBJ
- filters by run (`--exclude-run`), by sample (`--include-sample`, `--exclude-sample`) and by any ENA field or metadata column (`--where`,
  `--exclude-where`), which can be [removed again](metadata-refresh.md#filters)
- local FASTQ files beside or instead of accessions
- restart-safe download worker with verification and manifests
- cached GENCODE preset references for human and mouse
  default presets use the transcripts of `transcripts.fa.gz` that the matching
  `annotation.gtf.gz` contains; `refs.include_alt = true` adds patches and haplotypes
- decoding of SRA archives with `rsra`, without another program
- optional in-process `fasterp` preprocessing before quantification
- FASTQ retention after successful quantification: `both`, `original`, `trimmed`, or `none`
- threaded `fasterp` preprocessing with configurable per-run thread count
- normalized preprocess QC storage with conservative default gating before quant/downstream stages
- in-process kallistors reference indexing and quantification
- restart-safe quant reconciliation from existing artifacts and matching reference manifests
- normalization-only stage via `rnaa normalize`
- native Rust tximport-style abundance aggregation and DE through rsdeseq2
- adjusted correlation through Rust residualization plus `mincorr`
- TSV/CSV export of sealed analysis tables with generation provenance
- frozen survey bundles with cohort-compatibility checks and metadata summaries
- restart-safe DE/corr reconciliation from request manifests and existing outputs
- complete download, preprocessing, quantification, normalization/DE and correlation output generations with atomic database publication
- optional module-level enrichment from Spearman modules via Rust `rsfgsea`
- `rnaa run` for all steps, with download and quantification at the same time; `--until quant` [stops after counting](#counts-of-many-runs)
- quant run-level parallelism via `[quant].workers` or `rnaa quant --workers`

See [exporting analysis tables](export.md) and [survey bundles](survey.md)
for selections, provenance and the frozen-generation scope.

Configured shared storage also publishes fresh downloaded, extracted and trimmed
inputs as independent read-only views; manifests and QC reports stay private.
See [input sharing and qualification limits](shared-storage.md#fresh-input-payload-views).
The [optimized input-view record](../validation/retained-views/input-views.md) covers
native single/paired FASTQ and real SRA workflows plus explicit retained migration
on macOS and Linux ARM64.

## Limitations

- shared blobs, unreachable project generations and count-backed FASTQ/SRA inputs support preview, trash, restore and expired purge
- selected single-file `.sra` sources are [decoded by RNAA](sra-extraction.md)

## Requirements

- Rust stable toolchain (Rust 1.97.1 or newer for the current kallistors/rsdeseq2 releases)
- See [Linux qualification and installation](linux-support.md) for verified
  targets, native build prerequisites and qualification limits.
- HTTP downloads, transcript indexing, quantification, preprocessing, differential expression, and correlation are provided by Rust libraries linked into RNAA; no R runtime or bioinformatics command-line tools are required.

## Quickstart

Build from the complete workspace and run the small offline installation check:

```bash
git clone https://github.com/deminden/RNAA
cd RNAA
cargo build --release --locked -p rnaa
python3 examples/offline_reference.py --binary target/release/rnaa
./target/release/rnaa --help
```

The offline check requires Python 3.11+; the RNAA executable itself does not
require Python. For a complete public-data walkthrough, including reference
checksums, sample metadata, quantification, differential expression, correlation,
export and survey, follow [the yeast workflow](../examples/public_yeast.md). It
requires network access and several gigabytes of free disk space.

For your own cohort, prepare appropriate sample metadata and biological replicates
before fitting a model; do not assume a public dataset has columns such as `batch`
or `condition`. The [model design guide](model-designs.md) explains the
requirements. `rnaa download` processes the available queue and exits;
`--forever` keeps a worker running and is intended for a separate long-lived
process, such as the [systemd example](systemd/README.md).

FASTQ inputs are validated before processing. All single-end files are consumed;
paired multi-lane files must have matching lane basenames with R1/R2 or _1/_2
mate markers. Missing mates, unequal counts, mismatched read IDs, duplicate files,
and mixed raw/trimmed inputs fail explicitly. Multiple lanes use bounded-memory
temporary staging; temporary disk space must accommodate their decoded contents.

In `[quant]`, `fastq_max_line_mb` defaults to 1 MiB per decoded line and must be
positive; `fastq_max_decoded_mb` defaults to 0 (no aggregate cap). Preprocessing's
`preprocess_max_input_mb`, also available as `--preprocess-max-mb`, optionally
limits **all decoded mates and lanes** of a run. The default 0 sets no such
limit; the global decoded cap still applies. Projects made before 0.7.0 have
1024 in their `rnaa.toml`, which is below most samples. Exact preflight bounds normalized temporary writes.
These limits govern new work; healthy cached results remain reusable after a
limit changes. See [FASTQ preparation](fastq-preparation.md) for details.

References, downloads, preprocessing and quantification reserve CPU, estimated memory, staging and output
disk space from a common local pool before execution. Configure `[resources]` in
`rnaa.toml`: `pool_root` (empty uses `$HOME/.cache/rnaa/resources/v1`), `cpu_threads`
(0 detects available parallelism), `memory_mb` (0 uses 75% of detected capacity),
`disk_headroom_mb` (1024) and `wait_seconds` (300). All participating commands must
use the same local pool. Capacity failures cannot trigger preprocessing bypass;
healthy cache reuse does not open the pool. Fresh correlation adjustment, network
computation, module validation/computation and annotation also make cooperative CPU, estimated-memory and disk
reservations. Fresh CLI normalization/DE also reserves estimated import, fitting,
transform, pooling-scratch and publication capacity; remaining analysis and
publication work is not fully admitted.
These estimates do not establish a pipeline-wide memory or disk ceiling. See
[resource reservations](resource-reservations.md).

`download.prefer` chooses between FASTQ files from ENA (`fastq`, the default) and SRA
archives (`sra`). When the preferred source cannot be used, `rnaa download` prints one
line with the reason, for example that ENA lists one FASTQ file for a paired run. The
download manifest has it under `source`. If a server refuses a file for good (404, or 403 from NCBI),
or NCBI offers no archive of the run, RNAA takes the other source. With `--no-fallback` or
`download.fallback = false` such a run fails instead. Runs that are downloaded keep their source. ENA files that have an MD5 are tried over HTTP
when HTTPS fails.

RNAA finds the number of connections by measuring. It starts with `download.concurrency` × `download.parts` connections, 16 by
default, and compares them with twice and with half as many, in turns of a few seconds. It changes the number only if the difference is clear, so
that bursts and other programs on the same line do not decide. There are at most 64, and at least 4 for each file. RNAA looks again
every ten minutes, starting from the number that it has. The log has the speeds behind each decision. All files being fetched share these connections, and only files with 64 MB or more left are divided. If a server refuses connections (429, 503 or a 403 to
some of them), that file goes on with half as many.
`--connections N`, or `download.connections = N`, sets the number instead, and chooses how many files to fetch at a time. `--concurrency` and
`--parts` remain for exact control. `parts = 1` keeps one connection for each file. Each connection reserves 16 MiB of memory. See
[parallel downloads](adr/0069-parallel-downloads-keep-one-writer.md).

`--metrics-json` lists the size, time, MB/s and highest number of connections of each file
under `downloads`. The download manifest has them under
`resource_execution.transfers[].network`.

Download admission covers transfer buffers, remaining known-size writes or checked
unknown-size write windows, FASTQ validation and the extra generation publication
copy. A refused stream-window increase saves its verified prefix for retry. A
publication capacity failure preserves prior results and the verified transfer
cache. No partial generation becomes the active download.

Fresh quantification also checks a decoded index loading estimate against the
declared memory capacity before staging FASTQs or loading the graph. Compressed
bitmap expansion is counted without materializing the values. Cold loading and
the first run reserve capacity together; the resident graph retains its own memory
claim across worker waves. Idle graphs can be evicted to let waiting work progress.
Run estimates include packed reads, mapping caches and EC/EM state; conservative
ambiguity bounds and actual memory use still need production qualification. See
[quant index preflight](quant-index-resources.md).

Quantification accepts `--strand unstranded|forward|reverse|auto`,
`--single-fragment-length N`, and `--single-fragment-sd N`. These assumptions are
recorded in provenance and checked for cache reuse. Failed requested quantification
work returns a nonzero exit status.

Set `--strand auto` or `strand = "auto"` under `[quant]` to infer the library
orientation. RNAA checks up to 2,000 fragments from the first MiB of each
mate stream and replays those bytes into quantification. A directional call
requires 100 orientation-informative fragments and at least 80% of those
fragments supporting one orientation. Balanced or inconclusive samples
quantify as unstranded.
The manifest records the votes, the setting applied, and a length histogram
for eligible paired fragments. If the reference index lacks transcript
strand annotations, automatic quantification uses the unstranded setting.
Explicit `forward` and `reverse` keep only the fragments of that library orientation,
as kallisto's `--fr-stranded` and `--rf-stranded` do, and need transcript strand annotations in the
reference index. RNAA warns when the library sample strongly favors the opposite direction.

### Counts of many runs

`rnaa run --until quant` resolves, downloads, extracts, trims and counts, and then stops. A run is counted as soon as it has
arrived, while others still download:

```bash
rnaa run --until quant --prefer sra --cpu-threads 16 --preprocess --strand auto --unique-counts \
  --storage-limit 300GB --fastq-retention none --cleanup sra --trash-days 0
```

`rnaa download` followed by `rnaa quant` gives the same counts. But the processors have nothing to do during the first
command, and the network during the second. With several runs, prefer `run`. **The two steps overlap only between runs**: a project with
one run cannot gain, so put many runs into one project. The gain depends on
the connection: eight small yeast runs on 4 CPUs took 24 s instead of 31 s when their downloads took 14 s, and nothing was gained when
they took 4 s. `quant` beside a separate `download --forever` also counts runs
that arrive while it works, but ends as soon as no run is ready.

- **Options.** `run` takes the options of `download` and `quant`. They hold for this command; `rnaa.toml` keeps its values.
- **Last step.** `--until` is `download`, `quant`, `normalize`, `deseq2` or `corr` (default). `--no-corr` is
  the same as `--until deseq2`. A step after `quant` needs values for each covariate of the design, and a design that
  can be fitted. Otherwise `run` stops at the start, before any download.
- **Check first.** `rnaa run --dry-run` lists the runs, the size of the downloads against the free disk, the tables, the design and the
  contrasts, and changes nothing. It judges what the project knows, so run `rnaa resolve` before. Counted runs that would be counted again
  are listed with the reason, such as `1939 to count again (no read classes)`. `rnaa quant --dry-run` does the same.
- **Count again.** `rnaa quant --recount` counts all selected runs again. If only something is missing, name that instead, because a repeated command then goes on where it
  stopped: `--bootstraps 0` counts the runs without read classes, `--bootstraps N` those without `N` bootstraps, and `--unique-counts` those without this table.
- **Accessions that cannot be used.** An unknown accession, or one that ENA and NCBI do not serve, does not stop the others. `resolve` and `run` name each
  with a class, go on, and end with 3 or 4. `rnaa status` lists them as `unresolved`. A study that cannot be looked
  up because of the network still stops `resolve`: otherwise its runs would be missing without notice. Runs that the project
  already has never leave it because of a failed lookup.
- **Exit codes.** With `--until quant` they are those of `quant`: 0 if every run was counted, 3 if a run failed for good, 4 if
  repeating the command can help. A failed run does not stop the others. If a later step fails, the exit code is 1, and
  the counts are complete. `--min-success-fraction` matters only for steps after `quant`.
- **Disk.** Above `--storage-limit` no new download starts until counted runs free space. Reads go with
  `--fastq-retention none`, and archives with `--cleanup sra --trash-days 0`. Both are deleted as soon as a run is
  counted, while other runs go on. The limit should hold at least
  the archives of twice as many runs as are downloaded at a time. If nothing is left that could free space, the waiting runs fail
  after `resources.wait_seconds` with the class `needs_resources`.
- **Connections.** RNAA measures how many are worthwhile. ENA answers 403 to many more than 16, and RNAA then uses fewer. The archives on AWS
  (`--prefer sra`) allow more. `--connections N` sets the number.
- **Later analysis.** `deseq2` compares the counts with `rnaa.toml`. If you want to test the counts too, set `preprocess`, `strand` and
  `prefer` there instead of on the command line. RNAA says so at the end if they differ.
- **Order.** The largest download comes first, `--order accession` sorts by name.
- **Memory for a job request.** `run`, `quant` and `download` print the most memory that they used, as `peak_memory` or in the line `idle`, and `--metrics-json` has it as
  `utilisation.peak_memory_bytes`. It includes the reference index, which all runs share, and the runs that were counted at the same time. Request a quarter more than one
  representative job used, and set `resources.memory_mb` to three quarters of the request if RNAA should not detect it itself.
- **Waiting.** If a task waits for memory or disk for more than five seconds, a line that starts with `waiting:` gives the needed and the usable amount, the
  directory and its filesystem, and the time left. If no other task of RNAA could free it, the wait ends after a minute. Behind another command it ends if nothing changed there for
  `resources.wait_seconds`, and behind tasks of the same command only after twelve times as long, because these end by themselves. Tasks of one command never wait for its processors.
- **Processors.** `--cpu-threads N` covers extraction, trimming and counting. RNAA divides them between the runs, and lends idle ones to a run that can
  use them. `--threads`, `--workers` and `--worker-budget` remain for exact control. The counts do not depend on them, except in projects from before 0.14. Paired-end counts depend
  slightly on how fragment lengths are sampled, which `quant.fragment_length_threads` fixes. RNAA does not count new ones with another number than the runs that the project has, unless `quant.mix_fragment_length_threads = true`. Downloads are
  extra, because they need little: about 6 processor-seconds for each GB, for TLS and for the checksums, which is 0.1 of a processor at 15 MB/s.

At the end, `run` prints how well both were used:

```text
idle	processors 14% | network 67% of 17 s; 1.7 of 2 threads in use on average, 43 MB/s while downloading, 1.2 GB of memory at most
```

`--metrics-json` has the same numbers and more under `utilisation`: the total speed every five seconds with the number of
connections, under `steps` the seconds in which any run was in a step, and for each run the seconds of `downloading`, `waiting`, `extracting`, `trimming` and `mapping`. Reads that are trimmed, or trimmed and mapped, while
their archive is decoded count as `extracting`. If the network idles most, more processors help.
If the processors idle, the connection or the servers set the speed. The two speeds in that line are totals of all connections.

**Memory measured from outside** is easily counted twice. All runs of one command share one index, so its peak grows little with the number of runs. Two
commands on one node load it twice, and `ps -u USER -C rnaa` adds up all commands of the user on that node, also those of other jobs. Use
`peak_memory`, or the batch system's figure for the job.

On a cluster, [`rnaa queue`](queue.md) spreads the runs of one project over many jobs.

### Feeding a running command

A project can get new runs while `rnaa run --until quant` works on it:

```bash
rnaa --root project add SRP000002
rnaa --root project resolve
```

The new runs join the work. The command ends when nothing is left, so start it again if it ended before you added more: finished runs are
not repeated, and the reference is reused. One project for many studies wastes the least time, because the processors wait for the
first download, and the network for the last count, only once. Beside a running command, `resolve` uses the
settings of that command. `rnaa export --per-run DIR` can take finished counts at any time.

### Local FASTQ files

Add reads that are already on this computer, then resolve and quantify as usual:

```bash
rnaa add --fastq liver_1.fastq.gz liver_2.fastq.gz --run liver_a --sample liver
rnaa add --fastq-table runs.csv
rnaa resolve
rnaa quant
```

One file makes a single-end run and two files a paired run. A table has the columns
`run` and `fastq_1`, and can have `sample` and `fastq_2`. All other columns become sample
metadata, such as `condition`. Several lanes are separated with `;`, and relative paths
start at the table's directory. Local runs and accessions can be mixed in one project.

`add` hashes the files once and stores paths, sizes and SHA-256 in
`metadata/local_runs`. The files stay where they are and are never deleted or changed,
also when `fastq_retention` removes reads. With `--copy`, the project keeps its own copy,
which retention can remove. If a file changes or disappears, the run fails with the
file's name. Add the run again to use the new content.

A single file with joined mates has to be split into two files first. RNAA does this by
itself only for runs from ENA and SRA.

### Mapped and dropped reads

```sh
rnaa status --reads > reads.tsv
```

prints one row per run: how many reads trimming dropped and why, and what became of the
rest. Trimming counts single reads, so a pair counts twice there. The columns after it count fragments, that
is pairs or single reads:

| Column | Meaning |
| --- | --- |
| `fragments_unmapped` | Fit no transcript |
| `fragments_one_gene` | Fit transcripts of one gene only |
| `fragments_several_genes` | Fit transcripts of several genes; the counts divide them |
| `fragments_without_gene` | Fit transcripts that the annotation assigns to no gene |
| `fragments_one_transcript` | Fit one transcript only |
| `genes_detected`, `transcripts_detected` | Have an estimate of at least one fragment |

The mean and standard deviation of the fragment length follow for paired reads. The numbers are in
`run_info.json` of each run, under `rnaa_quant.reads`. `rnaa quant --read-summary full`, or `read_summary = "full"`
under `[quant]`, adds how many transcripts the fragments fit and the share of the 1, 10, 100 and 1,000
highest genes, and `none` records nothing. The setting does not change counts. It applies to
runs that are counted from then on, so runs from earlier releases have empty columns.

### Runs without a fragment length

RNAA measures the length of fragments from read pairs whose mates fit one transcript. In a few paired-end runs there is no such pair. The reads are then counted with 200 ± 20 bases, as kallisto
suggests for single reads, and RNAA warns when it counts the run, in `rnaa status` (`fragment_length_assumed`) and in `rnaa queue status`. Likely reasons:

- one mate holds barcodes and maps nowhere. Counts then rest on the other mate;
- the two files hold reads of different fragments, or in another order;
- the reads are not pairs, and the archive says so by mistake. [Layout conflicts](sra-extraction.md#layout-conflicts)

Look at `rnaa status --reads` and the description of the study before you use such a run. The assumed values are in `run_info.json` under `rnaa_quant.assumed_fragment_length` and in the class
file, so that kallistors gets the same counts from it. They change the effective lengths and TPM, and hardly the counts.

### Unique counts by orientation

```sh
rnaa quant --unique-counts          # or unique_counts = true under [quant]
rnaa deseq2
rnaa export --what unique
```

`--unique-counts` also counts the fragments that belong to a single gene, that
is, whose compatible transcripts are all of one gene. Each run gets a table
`unique_counts.tsv` beside its `abundance.h5`:

| Column | Meaning |
| --- | --- |
| `gene_id` | Every gene of the reference annotation, also those without fragments |
| `unique_forward` | Unique fragments among those that a forward-stranded library keeps |
| `unique_reverse` | Unique fragments among those that a reverse-stranded library keeps |

Both columns are always written and do not depend on `--strand`. In a
reverse-stranded library `unique_reverse` has the sense fragments and
`unique_forward` the antisense ones. The orientation is applied to each
fragment first. A fragment from two overlapping genes on opposite strands is
therefore unique to one gene in each orientation, although it is ambiguous without
strand information, and the two columns can add up to more than the fragments of
the run.

The run's manifest records the fragments processed, the fragments pseudoaligned in each
orientation and the totals of both columns. `rnaa lineage --group quant` lists the table
with its checksum. [Exported tables](export.md)

The counts come from the same mapping pass. Mapping took 3-7% longer in two human
libraries. Estimated counts, TPM and all later analyses stay the same, and
counts made without the option stay valid. Turning the option on for runs that are
already quantified needs their reads again: RNAA says how many runs this concerns
and downloads reads that are no longer on disk. A run whose reads cannot be
obtained keeps its counts without the table.

`rnaa export --what unique` needs the table for every run of the differential-expression result.

## Runtime Behavior

`rnaa doctor --json` reports a versioned diagnostic object containing catalog,
configuration and resource-policy checks and the linked engine versions. An
uninitialized root is reported without creating a project. Invalid configuration,
an unreadable or corrupt catalog, and resource-detection failures produce a
nonzero exit status after the report is printed. When the configuration file is
missing, doctor validates the catalog copy used by normal project startup.
The report's `ok` means no diagnostic error was detected; it does not assert that
an uninitialized project is ready to run.
The catalog is opened read-only and checked with SQLite `quick_check`; this is not
a network, full integrity, scientific-validity or output-provenance audit. SQLite
may manage WAL shared-memory files while opening a live catalog.

`rnaa run` prints compact stage summaries such as:

```text
Project  <project_id>
Elapsed  00:02:14
Stage    quantification | download 6/6 | quant 2/6 | normalize 0/1 | corr 0/1
ETA      00:18:00 total | 00:00:00 download | 00:18:00 processing | limiting processing
Active   quantifying 2 run(s); 2/6 complete
Paths    /data/my-rnaa-project/metadata/samplesheet.tsv | /data/my-rnaa-project/logs
```

`rnaa status` uses the same project-level stage model, so `normalize` and `corr` are reported as `0/1` or `1/1` instead of fake per-run progress.

`rnaa status --json` emits a schema-versioned status object with active cohort
membership, per-run state and eligibility, stage outcomes, reference selection,
generation heads, progress, storage and recent errors. Durations are seconds;
unknown estimates are null. If the configured cohort cannot be verified, active
runs and cohort progress are null and the reason is reported. Like text status,
this command performs recovery/reconciliation and is an observational report,
not an atomic snapshot while other commands are running.

Normalization, DE and correlation keep their attempts and outcomes separate from
run ingest/quantification progress. Analysis retries, reuse and failures preserve
run diagnostics and completed counts. Progress totals include only the active
cohort; excluded runs remain in history. `status --details` prints individual `cohort_stage`
records and errors. [Analysis progress](analysis-progress.md)

Downloaded raw data, prepared references, quant outputs, and DE/corr outputs are persisted on disk and tracked in SQLite. Re-running commands reconciles existing artifacts where possible instead of redoing work blindly.

Downloads stage a complete run before publishing it. Interrupted HTTP transfers keep
durable prefix checkpoints under `.rnaa_transfers/`. Resume checks the URL, expected
size/MD5, local prefix SHA256, server validator and exact returned byte range. Without
an authoritative MD5 or a strong ETag, interrupted data is restarted. A full `200`
response replaces the partial file. A `416` response requires consistent lengths
and either a verified publisher MD5 or a matching strong ETag at the same effective URL.
Automatic HTTP decompression is disabled so recorded sizes and hashes describe the
downloaded bytes. Published manifests retain the HTTP source/version metadata.

On macOS, fresh local archive downloads measured one SHA-256 pass when
generations lived on APFS, including with a journaled HFS+ transfer cache.
A fresh APFS transfer can also provide a private file for a byte-for-byte
check of an HFS+ generation. When that file is unavailable, RNAA hashes
the installed HFS+ archive to detect same-second rewrites.
[Archive verification measurements](../review/reports/WP1.md#verify-installed-hfs-archives-against-the-private-transfer)

Download time limits are configurable in `[download]`: `connect_timeout_seconds`
and `read_timeout_seconds` default to 30; `max_transfer_seconds` defaults to 86400.
All must be positive. Transfer deadlines and cancellation are checked between reads
and during retry backoff; a blocked read can take up to its configured timeout.
Retries are bounded by `retries`. Local SHA256 without a publisher checksum records
what was fetched; it does not independently attest the publisher's content.

When preprocessing is enabled, RNAA can prune FASTQ inputs after a successful quantification:

- `--fastq-retention both` keeps original and trimmed FASTQ files
- `--fastq-retention original` keeps only original FASTQ files
- `--fastq-retention trimmed` keeps only trimmed FASTQ files
- `--fastq-retention none` removes both original and trimmed FASTQ files and keeps only downstream quant outputs
- `--preprocess-threads N` sets per-run `fasterp` threads when preprocessing is enabled

Reads that are trimmed while their SRA archive is decoded have no original FASTQ files, so
no setting can keep them. See [disk space](sra-extraction.md#disk-space).

If the trimmed reads would be deleted as soon as the run is counted, they are not stored either: they go from
trimming to mapping in memory. This holds for runs from SRA archives with `--fastq-retention none` or `original`, with `--cleanup fastq` or `all` and
`trash_days = 0`, and for the workers of a [queue](queue.md). The counts are the same. The records then name the
trimmed reads by checksums that follow from the original reads, the settings and the version of fasterp, because no file was read.
Runs with joined mates, or without enough memory for all steps at once, store their reads as before. If a command is stopped
before the counts of such a run are written, the next one decodes its archive again.

Scheduling is budget-first:

- `--worker-budget N` sets the total CPU budget RNAA may spend on preprocessing and quantification
- `fasterp` defaults to three threads per run and is capped at 16. RNAA derives
  the number of parallel preprocessing runs from the CPU budget. Set
  `--preprocess-threads` or `quant.preprocess_threads` to change it
- kallistors defaults to two threads per run. RNAA derives the parallel run
  count from the CPU budget and thread cap. Set `--threads` or `quant.threads`
  to tune it for a different workload.
- quantification workers in one phase share a lazy, verified read-only reference
  index; mapping and count state remain per run. See [index sharing](quant-index-sharing.md).
- `--match-cache-mb N` on `quant` or `run` limits each run's exact-match lookup
  cache across its mapping threads (default 64 MiB). It does not change count identity.
- DESeq2 and normalization use the admitted analysis CPU budget
- correlation uses the full configured budget by default

`quant`, `run` and `download` validate their complete option sets before saving
settings or starting recovery/automatic cleanup. A rejected option combination
leaves the existing scientific policy and retained inputs intact. Accepted quant/run
settings are saved before execution, so a later execution failure or interrupted
recovery can be retried under the same policy. This validation boundary does not
make the configuration file and database a single crash-atomic transaction.

Storage pressure can also gate downloads:

- set `storage.max_active_size = "100GB"` in `rnaa.toml`
- or pass `--storage-limit 100GB` to `rnaa download` or `rnaa run`
- fresh downloads wait for space for at most `resources.wait_seconds` (default 300)
- on timeout, the run fails with usage/limit details and cleanup/retry guidance;
  `download --forever` retries failed attempts on its usual 30-second cadence

The wait is owned and cancellable. It holds no scan reservation between
observations. Pruned-input recovery uses the same gate; verified no-copy download
reuse and commands with no queued downloads can still finish above the limit.
See the [active-size gate](storage-usage.md#active-size-gate) for scan limits.

Private transfer caches and retained generations count toward storage usage. Download
publication currently copies verified cache files into independent generation files,
so peak disk usage includes both copies until commit. Failed transfers may keep their
cache for retry. Downloads now reserve transfer and publication capacity. Automatic
cleanup of abandoned transfer/support data remains unfinished; the storage limit is an admission check,
not a hard quota. Tracked unpublished generation data has an explicit reversible
[cleanup workflow](unpublished-cleanup.md).

`rnaa storage usage --details` reports observed logical bytes by category and,
on Unix, allocated blocks with hardlinked inodes counted once. Add `--include-shared`
to inspect shared storage as well. See [storage usage](storage-usage.md) for
the concurrency flags and measurement limits.

Removed FASTQ files are permanently deleted after successful quantification and removed from the active artifact set. Their verified digests and quantification generation remain recorded so intentional retention can be distinguished from accidental deletion. Retention policy changes also apply to completed quantifications.

FASTQ retention runs as a separate owned attempt after quantification commits.
Cleanup failure preserves successful quantification and appears in attempt history;
rerunning quantification retries the policy. Cleanup verifies the committed output
generation before removing any inputs, and records removal evidence before unlinking.

Quant cache reuse checks the exact registered input set, content hashes,
reference index, engine with its locked dependencies, and scientific settings. For paired reads, the request
includes the mapping thread count after applying the CPU budget. Changing that
count can change the fragment-length sample. Analysis and export validate the
selected counts using the sampling count recorded by their producer. Legacy
quant manifests without the required request fields need re-quantification;
existing output files remain available.

### Trimming limits

Preprocess QC is parsed into a normalized SQLite table and gated by default before quant/downstream analysis. The built-in defaults are conservative fail-fast thresholds intended to reject catastrophically bad files:

```toml
[quant.qc_gate]
min_pass_rate = 0.60
max_low_quality_rate = 0.30
max_too_many_n_rate = 0.10
max_too_short_rate = 0.40
```

You can override them in `rnaa.toml`, for example:

```toml
[quant.qc_gate]
min_pass_rate = 0.8
max_low_quality_rate = 0.2
max_too_short_rate = 0.2
```

At the end, `quant` and `run` print a line for each excluded run, with the limits that it
crossed, the rates of its reads and the path of its report:

```text
excluded: RUN1 after trimming: pass_rate 0.4500 < 0.6000; low_quality_rate 0.5000 > 0.3000. Of 1000 reads, 45.0% passed; 50.0% had low quality, 5.0% were too short, 0.0% had too many N, 0.0% had low complexity [report: …/fasterp.json]
```

RNAA keeps the report of every excluded run. `rnaa export --per-run DIR` collects them.

Runs that fail the configured QC gate are recorded in `preprocess_qc` with a gate
reason and are excluded from quantification and downstream analysis. Eligibility
has a separate, append-only decision history; a new verdict preserves completed
run progress and previously published count files.

`--preprocess-bypass` allows an explicit fallback to raw FASTQ after an engine
error. It does not bypass QC rejection. When every read is rejected, RNAA preserves
the report, records a failed QC attempt and leaves the run excluded, including when
the QC rejection is reused from cache. Bypasses have their own report and cannot
reuse trimmed reads from an earlier preprocessing attempt.

If you change the gate after preprocessing has already been completed, rerun the gate without rerunning `fasterp`:

```bash
./target/release/rnaa qc reevaluate --root /data/my-rnaa-project
```

This recomputes eligibility from verified stored reports, including after original,
trimmed or all FASTQs have been intentionally removed. Changing a threshold or
strictness does not invalidate the count cache. Quantification reuse requires a
current revision 4 request. A stricter bypass policy still requires native
preprocessing if the stored report records an engine-error bypass.

Reports must match their registered hashes and the selected preprocessing seal.
Eligibility also requires unchanged raw sources or exact evidence of authorized cleanup.
Missing, changed or malformed evidence blocks admission and preserves the last valid
normalized QC record. Active run writers are skipped and counted as `qc_busy_runs`;
an active analysis writer must finish before manual reevaluation. A changed decision,
its history, normalized QC, event and downstream invalidation commit together.

Changed scientific quantification settings can now recover [pruned count inputs](dependency-recovery.md):
RNAA prefers compatible retained trimmed reads, otherwise uses/restages a complete
original FASTQ group. Unavailable local sources block with a failing command while
prior outputs remain intact. Inspect exact producers with
`rnaa lineage --group quant --subject RUN1 --history`; add `--verify` to rehash
payloads and validate authorized pruning.

Normalization and DE admit only eligible runs. Analysis requests freeze the complete
quantified cohort, including excluded members, current count identities, policy fingerprints and report hashes;
publication rechecks them. Default correlation refuses a DE matrix from an outdated
QC cohort or policy and asks you to rerun normalize/deseq2. A custom matrix containing
an excluded project run is also rejected.

`rnaa status` includes `runs_skipped_qc`, which leaves out runs still waiting for
trimming. `rnaa status --details` has per-run `qc_eligibility` decisions with
fingerprints and reasons.

Resolution records a durable active cohort. Resolving a narrower or empty selection
keeps previous runs, counts and analysis generations as history; those runs do not
reenter processing or analysis automatically. Changed selectors, metadata override
registrations or resolver settings require `rnaa resolve` again. Existing projects
with accession inputs need one resolution to establish membership. Projects with
explicitly supplied runs and no selectors retain their existing run selection.
Status distinguishes `runs_total` (active) from `runs_catalog_total` (history), reports
`cohort_ready`, and identifies the selected cohort and its biological sample mappings.

Biological identity comes from explicit `biological_sample_id` metadata, otherwise
`sample_accession`. Without either, the identity is labeled `RunFallback`; it does
not establish biological independence. Multiple admitted runs with the same
biological identity are pooled before gene summarization, scaling and rounding,
producing one model row per sample. Matrix columns use biological sample IDs, and
each DE generation includes `sample_metadata.tsv` with contributing run IDs.
Conflicting model metadata within one sample fails before fitting. See [the pooling
policy and its validation limits](technical-runs.md) for the count/length treatment.

Analysis requests bind active membership, sample identities, canonical metadata and
every contributing run's counts/provenance. Publication rejects changes made during
computation. Default correlation checks the current DE model/membership against its
frozen producer contract, then uses current metadata for its own adjustment.
[Scientific cache identity](scientific-cache.md) excludes unrelated metadata;
changes to DE's used covariates require a refreshed producer. Covariate types, factor levels,
references and missing-value rules are explicit; [typed model preflight](model-designs.md)
records the actual design and rejects confounded, saturated or undersupported
contrasts before fitting. [Metadata refresh](metadata-refresh.md) preserves
deliberate model edits, retains immutable source revisions and stops on conflicting
source updates. Use `rnaa metadata refresh` and `rnaa metadata show` to refresh and
inspect them; identity/selector corrections use registered overrides and resolution.

Correlation now uses bounded numerical tiles and output stripes, with bounded
top-k selection and configurable memory/output estimates checked before computing.
Use `corr --geneset biotype:protein_coding` to filter by the selected reference's
gene biotypes while preserving identifiers, row order and values. Gene lists,
regexes, variance and mean filters are also supported; see
[gene selection](correlation-selection.md) for matching and annotation rules.
See [correlation limits and edge semantics](correlation-resources.md) and
[independent scientific references](../validation/scientific/README.md).

[Module enrichment](module-enrichment.md) now scores full components with
standardized PCA, keeps full membership separately from top-gene reports, and
validates pathway overlap/options and resource estimates before graph computation.
Module graph, PCA, ranking and enrichment use the declared thread/memory limits.

For DE and correlation outputs, ENSG-keyed files remain the primary computational outputs. Annotated sidecar outputs are also written where applicable:

- `gene_counts_annotated.tsv`, `gene_norm_counts_annotated.tsv` and
  `vst_annotated.tsv` in TSV exports
- `edges_topk_annotated.h5` and `edges_threshold_annotated.h5` in the
  correlation generation, with TSV or CSV versions available through export
- `modules_top_genes_annotated.tsv`

### Limits for biological samples

```toml
[qc]
min_mapped_fragments = 10_000_000  # read pairs or single reads that fit the reference; 0 asks for none
min_mapped_share = 0.3             # of all fragments that trimming left
each_run = false                   # true asks them of each run instead
```

`deseq2`, `normalize`, `corr` and `export --draws` leave out what fails. There are no such limits by default. They are asked of the sum of all runs of a biological sample, because an analysis adds these runs up:
one of 58 small runs may well have 500 reads. `rnaa qc samples` lists the samples that fail and why, and with `--all` the others too. A changed limit holds from the next command on, and nothing is counted again.
Counts from other programs without `run_info.json` pass.

### CPUs without SHA instructions

Checksums cost little on most CPUs. Those without SHA instructions, such as Intel server CPUs
before Ice Lake, compute SHA-256 at about 290 instead of 1,500 MB/s for each core. The
following times are for SRR22512357, a 1.4 GB archive with 9.7 GB of read text, with four
worker threads on two cores. The second CPU type is the same computer with these
instructions turned off.

| Stage | Read text per second, with SHA instructions | Without |
| --- | ---: | ---: |
| 0.8.1: extraction, then trimming | 104 MB/s | 70 MB/s |
| 0.9.0: both at once | 107 MB/s | 85 MB/s |

The whole run with 0.9.0 took 222 and 238 s. In 0.8.1 hashing took about 18% of the CPU time
on such a CPU, and 3% on others. Mapping and
trimming take most of the time on both. 0.9.0 does not write the untrimmed reads and read them
again, and so hashes fewer bytes. Checksums stay SHA-256, because recorded
results are identified by them.

## Configuration

See [`configs/rnaa.example.toml`](../configs/rnaa.example.toml).

RNAA uses ENA for resolving accessions, reqwest for downloads, kallistors for
quantification, and VST for transformed counts. Remove `resolver.provider`,
`download.method`, `quant.engine`, and `deseq2.transform` from older draft
configurations. Omit the former `quant --engine` argument.

Shared artifact storage can be enabled by setting one of:

- `storage.shared_root` in project config
- `RNAA_SHARED_ROOT` environment variable

Configured relative shared-store paths are resolved from the project root. The
shared catalog records project/generation ownership and durable publication/reader
pins. Inspect it or preview orphan-blob collection:

```sh
rnaa storage status
rnaa storage gc
rnaa storage gc --apply
rnaa storage restore sha256:DIGEST
rnaa storage gc --apply --purge-expired
```

Collection preserves owned, busy, unreachable-project and legacy/unindexed data.
`--apply` moves eligible blobs to reversible trash; only `--purge-expired` deletes
trash past its recorded deadline. See [shared storage](shared-storage.md) for
the ownership protocol, retained history, JSON output and remaining cleanup scope.

Projects sharing a store can also [reuse complete native count, normalization/DE and correlation results](shared-results.md)
when scientific inputs/settings match. This verifies the source generation and
publishes independent numerical files with current local metadata and lineage;
concurrent identical requests compute once. Fresh native count, analysis and
reference payloads have read-only independent-inode shared views. Results made
before sharing was enabled stay private. Reference manifests and
unregistered metadata stay private; sharing does not authorize original-file
pruning. See [shared storage](shared-storage.md) for admission, ownership and
remaining input-view/cache-authority scope.
Shared storage requires schema 6. Inspect earlier stores with their producing
RNAA release and keep their matching project and store backups.

Project generations have a separate dependency-aware collector:

```sh
rnaa storage generations gc
rnaa storage generations gc --apply
rnaa storage generations keep GENERATION_ID --label publication
rnaa storage generations unkeep GENERATION_ID
rnaa storage generations restore GENERATION_ID
rnaa storage generations gc --apply --purge-expired
```

Current results, active artifact views, QC evidence, input bindings and pruning
proofs stay protected. Restore includes required retired dependencies. Workers and
pinned path snapshots block collection. Unresolved retained-input receipts
hold collection until their committed producers can be verified. See
[generation cleanup](generation-cleanup.md).

Stopped jobs' tracked unpublished generation directories have their own preview,
trash, diagnostic restore and expired purge:

```sh
rnaa storage generations unpublished gc
rnaa storage generations unpublished gc --apply
rnaa storage generations unpublished restore GENERATION_ID
rnaa storage generations unpublished gc --apply --purge-expired
```

Restored files remain unpublished. Unindexed directories, referenced paths and
unresolved retained-input receipts remain protected. See
[unpublished cleanup](unpublished-cleanup.md).

Scratch from retired development converters stays in place for manual inspection. See
[codec scratch cleanup](codec-scratch-cleanup.md).

Count-backed FASTQ/SRA inputs have reversible file cleanup:

```sh
rnaa storage files clean --mode fastq
rnaa storage files clean --mode fastq --apply
rnaa storage files status
rnaa storage files restore TRASH_ID
rnaa storage files gc --apply --purge-expired
rnaa quant --cleanup fastq --cleanup-on success --trash-days 7
```

Cleanup preserves sealed count results and their missing-input evidence. Restore
handles complete run groups; recovery can restore reads for a new fit before
trying a download. Automatic FASTQ trash takes precedence over permanent FASTQ
retention when enabled. See [input cleanup](input-cleanup.md) for ownership,
scheduling, expiration and recovery contracts.

### Choosing a reference

`[refs]` in `rnaa.toml` selects the reference of all commands. By default it is the newest human GENCODE
release. `organism` can be `human` or `mouse`, and `ensembl` a release or `"latest"`. For
your own transcripts, set both files:

```toml
[refs]
organism = "saccharomyces_cerevisiae"
custom_cdna = "/data/refs/yeast.fa.gz"
custom_gtf = "/data/refs/yeast.gtf.gz"
```

In general `rnaa.toml` holds the lasting settings and an option holds for one command. That matters for models too:
`corr` checks the matrix of `deseq2` against `[deseq2]` in the file, and `export --require-current` checks all
results against it. Put a design or correlation model there if several commands should use it.

The options of `rnaa refs prepare` (`--organism`, `--ensembl`, `--cdna`, `--gtf`, `--include-alt`) hold for that command
only. If they differ from `rnaa.toml`, it warns that `quant` and `run` will use the reference of `rnaa.toml`.
`rnaa refs import` does write its settings there. [One reference for many projects](shared-references.md)

The first time `"latest"` is resolved, RNAA pins the concrete release in the
machine-owned `rnaa.lock.toml` beside `rnaa.toml`. If `"latest"` later resolves to
a different release, reference preparation (and `rnaa run`) stops and names both
releases. Set `refs.ensembl` to the pinned release to keep it, or delete the
`[reference]` table from `rnaa.lock.toml` to move to the new one; results built on
the old reference are not changed. Explicit releases and custom references are not
pinned. Commit `rnaa.lock.toml` with `rnaa.toml` when sharing a project setup.

## Worker ownership and recovery

Download, extraction, preprocessing, quantification, normalization/DE and correlation attempts
are recorded durably. Each claim has an owner, a monotonically increasing fencing
token, a 45-second lease and a heartbeat every five seconds. Opening `status` or a
second worker preserves live work. A stopped process with a recorded attempt
becomes retryable once its lease expires and recovery can acquire its writer lock.

Inspect the most recent 100 attempts, or request cancellation:

```sh
rnaa jobs list
rnaa jobs list --json
rnaa jobs cancel ATTEMPT_ID
```

`run` retains and joins its background downloader before proceeding to analysis.
If ingest fails, it stops its own download queue, cancels its exact active attempts
and joins their workers before cleanup and return. Other downloader commands keep
their ownership. Cancellation is cooperative: an in-flight network call can take
until its configured HTTP timeout, and ongoing verification must reach a check.


Cancellation is cooperative: it rejects further worker database writes and successful
completion. An in-process scientific engine may finish its current computation
before the command observes cancellation. Writer locks still protect ingest outputs,
shared reference/configuration changes and other work awaiting full generation
conversion. They prevent a paused or expired process from overlapping a replacement
writer. Stop an unresponsive process before retrying its
work. Lock files under `.rnaa-locks/` are persistent coordination files; their
presence alone does not mean work is active, and normal recovery does not delete them.

Finite download and pipeline commands return a failure status when requested work
fails. Attempt records preserve failure details and cancellation/interruption state.

## Reference integrity

Reference preparation publishes the source FASTA, source GTF, annotation tables,
index and manifest as one verified generation. Cache reuse requires matching source
hashes, ID policy, index settings and engine identity. Custom references may be plain
or gzip files. Presets use one concrete GENCODE release with matching FASTA/GTF and
provider checksums. Existing reference folders without this provenance are rebuilt
once; previous files remain available.

`[refs]` defaults to `index_k = 31` and `index_threads = 0`. The k-mer length must be
odd and between 5 and 31. Zero threads uses the reference build's CPU budget.
An explicit positive thread limit is capped at that budget. Changing k rebuilds
the index. Changing thread count preserves cache identity. Reference preparation
has its own durable job and can run inside an analysis job. Failure or cancellation
preserves the last committed reference bundle.

Fresh preparation now reserves source transfer/planning and complete build/publication
capacity from the shared pool. A bounded disk-backed scan counts distinct reference
k-mers before estimating native memory. It can need temporary disk and additional
planning time; conservative estimates still require production qualification.
`max_source_line_mb = 1` bounds decoded FASTA/GTF lines, and `max_decoded_mb = 0`
disables an optional aggregate decoded-source cap. These execution settings preserve
healthy reuse. See [reference resources](resource-reservations.md#current-reference-integration).

Compressed FASTA and GTF include every gzip member. Reference request revision 2
records this complete decoding contract; older bundles rebuild once without removing
their files. Byte-identical indexes continue to use the same count-binding identity.

The project records one selected reference with separate index and analysis
fingerprints. Annotation changes refresh DE/correlation while counts remain reusable
when the index identity matches. A changed index or scientific quantification request
blocks incompatible counts from analysis. Original count files remain available.
If required reads were pruned, RNAA fails rather than declaring incompatible counts
current. `rnaa quant` [recovers the reads](dependency-recovery.md), downloading the selected source again if
no compatible copy is left.

Analysis publication and cache reuse recheck the selected reference and settings.
Default correlation refuses a DE matrix bound to a different reference. `status`
prints `selected_reference`, `reference_index_sha256`, `reference_ready` and a reason
when the prepared snapshot is stale. Status does not build references or resolve a
new upstream release; an active analysis keeps its writer ownership.

Advanced integrations declare external transcript abundances with
`rnaa_ingest::quant::declare_external_quant_batch(runs, index_path, provenance)`.
Pass one or more `(run, directory)` pairs. All runs in the batch share the
reference transcript map.
The declaration validates kallisto-compatible TSV columns, complete transcript
IDs, physical lengths, and finite nonnegative values. It binds the TSV and
index hashes to the caller-supplied provenance in `rnaa_quant_import.json`.
RNAA reads that TSV for analysis. Revising supplied data requires a new
declaration. Opening the project through a directory alias preserves the
declaration's binding to the same run directory and payload. Run registration,
native quantification, and native cache lookup use separate entry points.

## Output generations

New native quantification stores exact counts, TPM and lengths in RNAA schema-1
`abundance.h5`, without a permanent transcript TSV. Normalization/DE read it
directly. Use `rnaa export --what transcripts --format tsv` (or `csv`) for an
interchange table. This HDF5 schema differs from historical kallisto HDF5;
declared external TSV inputs remain supported; retained TSV-era generations do not.
See [quant storage and upgrades](quant-storage.md).

New DE result tables and size factors also use canonical HDF5. Result annotations
share the same file; `rnaa export --what de` generates plain and annotated TSV/CSV,
and `--what all` includes size factors. Raw/normalized counts, transforms,
adjusted matrices and dense correlations also use HDF5 internally; text matrices
are generated during export. See [analysis storage and upgrades](analysis-storage.md).


Reference preparation, download, preprocessing, quantification, normalization/DE and correlation write complete output sets under
`.rnaa_generations/<generation-id>/payload/`. The database selects the current set
only after its required files, hashes and manifest verify and all files have been
flushed. Artifact registration, stage state, completion event and job success commit
with that selection. Engine failures and interruptions preserve the previous head.
QC rejection publishes its complete diagnostic generation with a failed attempt;
the run stays excluded. Prior output sets remain available by their permanent paths.
Normalization, DE and correlation can select an earlier verified generation when
the exact scientific request is repeated. Reuse preserves original files and
producer history while recording the new attempt. Inspect request variants with
`rnaa lineage --group de --all-requests --verify`; see the
[historical reuse contract](scientific-cache.md).
Preprocessing and native counts also support historical selection after retention,
using immutable bindings when current equivalent reads have newer paths. Reuse
checks current source/processing content and QC admission; valid old deletion
receipts alone cannot make a stale source current. A compatible healthy older QC
report can repair current report evidence without redownloading reads.
If no healthy report survives, `rnaa quant` reconstructs it from a complete original
read group, downloading the selected source when necessary. Matching recovered
inputs reuse the original counts; changed inputs require new counts. QC rejection
still excludes the run. Without recoverable originals, the command reports the
missing dependency and preserves the count payload.

Downloads and reference preparation also select verified history. Download reuse
requires a completed HTTP receipt that matches the source, checksum and length.
A matching publisher checksum supports offline selection. The currently selected
verified download also remains usable offline. Selecting an unchecksummed result
from history requires a fresh matching strong HTTP validator. If validation fails,
RNAA checks another candidate or acquires the source again. Reference reuse verifies
source content, annotation policy, index settings and engine identity before
changing the project selection. Provider metadata resolution still uses the
provider's listing/checksum service.

`rnaa status` prints each current generation's group, subject, ID and payload location.
Downloaded files are inside `payload/raw/<run-accession>/`, with a manifest under
`payload/manifests/download/`.
Quant files are inside `payload/quant/<run-accession>/<engine>/`;
preprocessing files are inside `payload/preprocess/<run-accession>/fasterp/`.
DE files are inside `payload/de/<project-id>/`; correlation files are inside
`payload/corr/`, with project outputs in its `<project-id>/` subdirectory. The library
API `ProjectPaths::with_generation_heads(&db)` returns paths pinned to those sets.
Keep that `ProjectPaths` value alive while consuming its files; clones retain the
same maintenance pin. `GenerationHead::paths` and `Generation::paths` now return
`Result<ProjectPaths>` and acquire a pin before exposing paths.
Analysis inputs retain their metadata snapshots inside each generation. DE verifies
upstream quant generations when present; default correlation verifies its DE
generation. Quantification and DE verify download generations when present and
preprocessing generations when enabled.
RNAA rejects damaged outputs or missing seals.

Retention can remove a generated raw or trimmed FASTQ only with a durable record connecting
its producer and a committed quantification consumer of the exact bytes. The original
seal remains unchanged. Verification accepts the authorized absence while requiring
all remaining files to match; reports and manifests cannot be pruned this way.

Catalogs from before 0.5.0 require their producing release. Create a fresh project
to rerun the workflow on 0.15.3. Run normalization or DE before using the default correlation
matrix. [Upgrade guide](releasing.md#upgrade-from-an-earlier-release)

Retained and abandoned generations count toward storage limits until explicitly
collected. Storage commands cover shared orphans, unreachable committed project
generations, reversible cleanup of tracked unpublished generations, and
logical and inode usage. FASTQ and SRA file trash has its own commands.
[Storage operations](shared-storage.md)

## Documentation

- [Public-data tutorial](../examples/public_yeast.md) and [offline installation check](../examples/README.md)
- [Model designs](model-designs.md), [technical runs](technical-runs.md), and [metadata refresh](metadata-refresh.md)
- [Export](export.md), [survey bundles](survey.md), and [analysis progress](analysis-progress.md)
- [Resource reservations](resource-reservations.md), [FASTQ preparation](fastq-preparation.md), [quantification resources](quant-index-resources.md), and [correlation resources](correlation-resources.md)
- [Dependency recovery](dependency-recovery.md), [generation cleanup](generation-cleanup.md), [input cleanup](input-cleanup.md), and [storage usage](storage-usage.md)
- [Linux support](linux-support.md), [architecture](architecture.md), and [release preparation](releasing.md)
- [Roadmap](../ROADMAP.md)

## Repository Layout

- `crates/rnaa`: CLI binary
- `crates/rnaa-storage`: project catalog, configuration, generations, shared store, leases and reservations
- `crates/rnaa-ingest`: resolver, downloader, extraction, references, preprocessing and quantification
- `crates/rnaa-analysis`: in-memory numerical routines and model fitting
- `crates/rnaa-stages`: project-backed analysis and format adapters
- `crates/rnaa-formats`: matrix readers and writers
- `crates/rnaa-stages/src/tximport.rs`: native kallisto abundance-to-gene aggregation
- `fixtures/`: offline test fixtures
- `crates/rnaa/tests`: CLI integration tests, shared fixtures and workflow scenarios
- `docs/systemd/`: example Linux services
- `validation/real-data-smoke/`: checksummed real-data run record for the native Rust workflow

## Contributing

Run before submitting:

```bash
cargo fmt --all -- --check
cargo clippy --workspace --all-targets --all-features -- -D warnings
cargo test --workspace --all-features
```

Direct dependency versions were checked against stable crates.io releases on 2026-12-27.
Dependencies were audited for 0.10.0; later releases took minor updates of them. See the [dependency audit](../validation/dependencies/2026-12-27-0.10.0.json).
Run it again with Python 3.11+:

```sh
python3 scripts/check_dependencies.py
```

The audit checks both version requirements and resolved lockfile versions. Update
the lockfile with `cargo update`, then run the full checks.
Upstream requirements can retain older transitive versions: `crypto-common 0.1.7`,
for example, requires `generic-array =0.14.7`. These are not forced across incompatible
constraints. Dependabot is configured to propose weekly Cargo updates.

`mincorr` comes from its crates.io 0.5.1 release, published from the commit
tagged `v0.5.1`. The workspace uses its MIT-licensed library with the standalone
command-line feature disabled.
[mincorr 0.5.1 source](https://github.com/deminden/min-rust-corr/commit/921ee5a43bfc92dca332a1b71d64921f0e118670)
Engine versions are generated from Cargo.lock at build time. The identity of a result includes its engine and the
locked dependencies of that engine, so other dependencies can change without a new quantification. A digest of dependencies
that were checked to give the same results is listed with the earlier one in `crates/rnaa-storage/Cargo.toml`.
[Count identity](adr/0068-keep-counts-across-releases.md)
fasterp selects the system zlib on macOS and zlib-ng on Linux for every gzip
decoder in the executable. Compressed bytes from RNAA's other gzip outputs can
therefore differ between platforms. Their decoded contents do not.

## License

MIT.

## Filesystems

**A project can be on a network filesystem** such as BeeGFS, Lustre, GPFS or NFS. Its catalog (`state.sqlite`) is an SQLite database, which needs locks and
shared memory that these filesystems do not give to several computers. So commands work on a copy of it on local disk, and the project gets a complete
copy every 30 seconds and at the end of a command. Reads, counts and results stay in the project.

| `catalog_dir` under `[storage]` | Where commands work on the catalog |
| --- | --- |
| absent (default) | In the project. If that is on a network filesystem: `/tmp/rnaa-catalog-UID/` |
| a directory on local disk | There, for any project |
| `"project"` | In the project, also on a network filesystem. Not safe there |

- **One computer at a time changes a project.** Several commands on this computer can work together, as usual. A command on another one stops after a few
  seconds and names the computer that has the project. `--wait 600` lets it try for 10 minutes first, and `--wait 10` ends it after 10 seconds in any case. Both end with an error if the project
  does not become free.
- **`status`, `report`, `lineage` and plans work on every computer.** While another one has the project, they show the last copy, say how old it is, and change nothing.
- **After a kill.** With SIGTERM, such as at a time limit of Slurm, nothing is lost. A command that still hangs 90 seconds later, for example at a filesystem that does not answer, is stopped. After SIGKILL or a crash, a command on the same computer goes on with the local file.
  Another computer takes the project over after two minutes without a sign of the first one, and repeats what the last 30 seconds recorded.
- **Older versions** find the catalog in its old place. Do not use them while a newer one works.

A shared `[storage] shared_root` has a catalog of its own, which must be on a local disk. The default `resources.pool_root` is on local disk too, if the home
directory is not.

### Repair

RNAA before 0.14.1 worked in the project itself, and catalogs on BeeGFS were damaged when a second node, even with `rnaa status`, used a project that was
at work. `download`, `quant` and `run` keep the last two checked copies of the catalog in `.rnaa_catalog_snapshots`, made at the
start, every ten minutes and at the end. If the catalog is damaged when one of them starts, it puts the newest good copy in its place,
says so and goes on. By hand:

```bash
rnaa --root project doctor            # is the catalog in order?
rnaa --root project doctor --repair   # replace a damaged one by its newest good copy
```

Downloads, counts and results are files of their own and stay. What was recorded after the copy was made is
done again. The damaged file stays beside the new one as `state.sqlite.damaged-TIME`.

`digests.sqlite` keeps checksums of large files between commands. It is a
cache and can be deleted while no command is running. An entry holds on every
computer, as long as the file keeps its size, times and inode. RNAA then reads the
files again. Run `rnaa lineage --verify` to check stored bytes regardless of
the cache.

**With hundreds of runs, a [queue](queue.md) is faster** than one command on one node.

If the shared filesystem is slow, keep the whole project on the disk of the node, and register large inputs from where they are. Reads do not have to fit on the local disk together. This keeps only the runs in progress there, up to the limit:

```bash
rnaa --root /tmp/project run --until quant --storage-limit 200GB \
  --fastq-retention none --cleanup all --trash-days 0
rnaa --root /tmp/project export --per-run /shared/counts
```

Prepare the reference once and give it to each project with
[`refs export` and `refs import`](shared-references.md). Collect the results with
[`rnaa export --per-run DIR`](export.md#one-directory-per-run) before the node-local directory
is removed.

## Status output

While a command downloads, the speed is what arrived over the last ten minutes, in MB/s, and `status` shows the same number as that command. Without
a running command it comes from the recorded downloads. ETAs go by bytes, not by runs, and appear after one minute of
measurements. ENA varies a lot from minute to minute.

`rnaa status` is short for any number of runs: progress, failures, disk use and the `next` step. `--details` adds every run,
result directory and QC decision, `--reads` prints a table of the reads per run, and `--json` is for programs.

**`now` says what a command does at this moment**, also on another computer: `now  \`rnaa run\` on node65: verifying files 412/1942 (3 s ago)`. The states of runs are as they were
written last. After a kill they still say `DOWNLOADING` or `QUANT_RUNNING`. `status` then says that no command has reported for a minute, and gives no ETA.

| In `status --json` | Content |
| --- | --- |
| `now` | `command`, `host`, `pid`, `step`, `done`, `total` and `updated_ms`, or null without a command at work |
| `states_are_stale` | true if runs look busy, but no command is |
| `catalog_copy` | `age_seconds` and `in_use_by` if another computer has the project |
| `active_runs` | For each run: `run_accession`, `state`, `last_error`, `updated_at`, and the class of its failure |
| `state_counts` | Number of runs in each state |

A run goes through the states `RESOLVED`, `DOWNLOADING`, `VERIFIED`, `EXTRACT_…` (archives), `PREPROCESS_…` (trimming), `QUANT_RUNNING` and
`QUANT_DONE`, or ends in one with `FAILED`.

**Which run holds everything up?** `rnaa runs` lists the runs that are not counted yet, first the one that has not moved for longest, with its state, the time in it, the
attempts at its last step and the last error. `--state DOWNLOADING,DOWNLOAD_FAILED` selects, `--all` adds the counted runs, and `--json` is for programs. `rnaa status` names
the last five in lines that begin with `unfinished`.

### Start and resume

A command that is started again first makes sure that the known files are unchanged. It reads files that it does not know yet, several at a time, and says how far it is
(`Stage  verifying files | 412/1942`). Checksums are kept, so the next start only looks at size and times. `run` and `resolve` also use the answers
of the archives from earlier commands: for 90 days about a run, and `run` for a day about a study, which can get more runs. So adding 100 runs to a project with 26,000 asks for
these 100 only and takes seconds. `rnaa resolve --force` asks for everything again, which takes minutes for thousands of runs.

**How long a restart takes** follows from the files, not from the counts that are left. With known checksums, some thousand files are looked at within seconds to a few minutes, slower on a
busy cluster filesystem. The check of the counted runs then takes some hundredths of a second for each run. Files without a known checksum are read
in full: 1 TB at 1 GB/s takes about 17 minutes. Both show their progress, so a line that still counts is not a command that hangs.


`quant` and `run` print a status block with the stage, the active work and the workers. On a
terminal it is refreshed every 10 seconds. In a log file the block appears once.
Later only its changed lines follow, with the elapsed time and the ETA at that moment.

## Failed runs

`resolve`, `download`, `quant` and `run` end with one line on stderr for each failed run or accession: the stage,
the cause and a class. `rnaa status --json` has the class for each failed run in
`active_runs`, with `failed_stage` and, when RNAA knows it, `failure_setting` or
`failure_resource`.

| `failure_class` | Meaning | Repeat unchanged? |
| --- | --- | --- |
| `permanent_data` | The data cannot be used, such as a malformed file, an unknown accession, or a file that no server gives out | No |
| `needs_setting` | A key of `rnaa.toml` or a metadata column has to change. `failure_setting` names it, such as `library_layout` or `extract.incomplete_spots` | No |
| `needs_resources` | `failure_resource` is `cpu`, `memory` or `disk`; it is empty for a time limit | It can help when other work held the resource, otherwise raise the limit |
| `temporary` | A network or server error, an interruption, or an unknown cause | Yes |

Exit codes of these commands:

| Code | Meaning |
| --- | --- |
| 0 | No run failed. `rnaa run` also ends with 0 when enough runs succeeded |
| 1 | The command itself failed, for example while preparing the reference |
| 2 | Wrong command line |
| 3 | Runs failed, and all of them would fail again unchanged |
| 4 | Runs failed, and at least one may succeed when the command is repeated |

Runs that the QC gate excluded count as failures that need a setting.

## Partial failures in `rnaa run`

`rnaa run` continues to normalisation, DE and correlation when at least
`--min-success-fraction` (default 0.9) of the requested runs downloaded,
quantified and passed QC; the others are reported and excluded. Below that
fraction, or when no run is usable, it stops with an error as before. Use
`--min-success-fraction 1` for the previous all-or-nothing behaviour. A contrast
that loses its minimum replicates still fails in the DE stage.

So one run out of 1,944 does not hold up an analysis. `--min-success-fraction 0.99` accepts at most 1% without counts. `deseq2`, `normalize` and `corr` alone also work
with the runs that are counted.

**A download that no longer moves ends.** If less than 1 MB of a file arrives in 15 minutes, its run becomes `DOWNLOAD_FAILED` with this
reason, and the others go on. The next `run` or `download` tries it again. A run that is marked as in work although no command works on it, such as after the repair of a damaged
catalog, begins again when a command starts or looks for work.
