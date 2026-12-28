# Reads from SRA archives

`rnaa download` can choose the SRA archive of a run instead of FASTQ files. `rnaa quant` and
`rnaa run` then decode the archive before they trim and count its reads. RNAA does this
itself with [rsra](https://github.com/deminden/rsra), a reader in pure Rust. There is nothing
to install, and one CPU is enough.

RNAA 0.9 and earlier called the separate program xsra 0.2.29. Both give the same bytes, so
finished extractions and counts of older projects stay valid.

## Commands and configuration

`download` publishes a selected SRA file as `EXTRACT_PENDING`, never as ready FASTQ. `quant`
extracts it before preprocessing or quantification. A complete FASTQ selection is used
directly. Unsupported layouts and incomplete pairs fail, and earlier results stay.

The `[extract]` settings default to:

```toml
[extract]
max_output_bytes = 0
fetch_references = true
reference_cache = ""
incomplete_spots = "fail"
layout_mismatch = "fail"
max_line_bytes = 1048576
timeout_seconds = 86400
```

`max_output_bytes = 0` takes the size of the extracted files from the archive. RNAA then
requires that much free disk space before it writes them. Projects made before 0.7.0
have a 64 GiB limit in their `rnaa.toml`, which stops runs above about 145 million
read pairs. Set it to 0 there.

`executable`, `child_memory_bytes` and `allow_remote_references` belonged to xsra. RNAA accepts
them in existing files and ignores them.

## Supported archives

RNAA reads ordinary archives, archives of [aligned reads](#aligned-archives) and SRA Lite
archives. This includes log-odds and four-channel qualities of early Illumina runs, and the
colours of ABI SOLiD, which become bases. An archive in another form fails with a message that
names it, and with the class `permanent_data`. Every block of an archive is checked against
its stored checksum.

## Disk space

With trimming on (`--preprocess`), extraction hands the reads to the trimming
engine in memory. Only trimmed, compressed reads are written. RNAA still computes the
SHA-256 of each untrimmed FASTQ, so results have the same identity as those of RNAA 0.8
and the extraction manifest shows `streamed: true`. The space needed at the peak is the
archive plus the trimmed reads, and is printed before decoding:

```text
disk: SRR22512357 needs about 5.4 GB at its peak (1.4 GB archive, 4.0 GB trimmed reads)
```

The size of the trimmed reads is an estimate with a margin, 0.4 times the text of the reads.

The trimmed reads wait in `.rnaa_support/trimmed` for a moment until the preprocessing
job registers them. If RNAA is stopped in between, the next `rnaa quant` uses them, or
decodes the archive again if they are gone. The archive is also decoded again when a later command
needs the untrimmed reads, for example after trimming is turned off.

Some runs are still extracted to FASTQ files before trimming, and need space for the uncompressed
text of their reads:

- runs without trimming, because the files are their input for counting,
- runs with [joined mates](#joined-mates), because the role of each mate is known only at the end,
- runs whose reads have a mean length above 512 bases, or a single read above 1,536 bases,
- projects with a limit in `quant.preprocess_max_input_mb` or `quant.fastq_max_decoded_mb`,
- and runs for which `resources.memory_mb` leaves no room for the decoder and the trimming
  engine together.

`extract.max_output_bytes` applies to these files only.

When the disk is full, RNAA says so and waits up to `resources.wait_seconds` (300) for space that its other tasks
free, or one minute if there are none. After that the run fails with the class `needs_resources` and the resource `disk`.

## Base qualities

Some archives hold reads of unknown quality with values above 93, for which FASTQ has no character. RNAA writes them as `~`, the highest one,
as ENA does in its FASTQ files.

## Aligned archives

Some archives store reads as alignments and leave the sequence to a reference at
NCBI, for example SRR6129069. RNAA lists the sequences that such an archive needs, fetches
them from NCBI before it decodes any read, and checks their published size and MD5. NCBI
publishes no MD5 for whole-genome shotgun projects, such as JTFH01 with the decoys of GRCh38.
Their blocks have checksums of their own.

The sequences stay in `extract.reference_cache`, by default
`$HOME/.cache/rnaa/refseq/v1`, and are checked again before each use. A human
assembly takes about 0.7 GB. On a cluster, point the setting to a directory that the
nodes share. The extraction manifest and `rnaa lineage` list the accession, address,
size and MD5 of each sequence.

These archives need more memory: a quarter of a byte for each base of the references, and 1 GiB
for alignments whose mates lie far apart. That is about 2 GB for human reads. With
`fetch_references = false` such a run fails with the class `needs_setting`.

## Incomplete spots

A paired archive can hold spots with a read of only one mate, for example when reads were
filtered before submission. In SRR25432047 the first 96,276,332 spots have both mates, and
the other 33,099,909 have one. A spot can also have no read at all. RNAA looks at
the read lengths of all spots before it decodes any, which takes seconds, and names the first
such spot. Then:

- If ENA lists FASTQ files with the complete reads, and ENA counted as many spots as the archive
  has, RNAA downloads and uses them. It prints a note, and the download manifest records
  the reason. ENA puts reads without their mate into a third file, which RNAA leaves out.
  Resolving the run again keeps this choice while the archive is the same.
- Otherwise the run fails with the class `needs_setting` and the setting
  `extract.incomplete_spots`.

`incomplete_spots = "skip"` under `[extract]` leaves such spots out of the archive's reads
and needs no second download. RNAA prints how many spots it left out, and the
extraction manifest lists them as `skipped_spots`. The setting changes nothing for
archives with complete spots, so results of other runs in the project stay valid.

## Layout conflicts

RNAA compares the declared layout with the reads and by default refuses a run whose reads
do not fit it. For an archive it looks at the read lengths of all spots, which takes seconds,
before it decodes any base. Reads that the archive marks as technical do not count. Files
from ENA are compared by their number before the download, and by their reads after it.

| Declared | Reads | Suggested layout |
| --- | --- | --- |
| `SINGLE` | Two similar reads in each spot, or the files `RUN_1` and `RUN_2` | `PAIRED` |
| `SINGLE` | Two reads, one under 30 bases or under 60% of the other | none: probably a barcode, a molecular identifier or an index read |
| `SINGLE` | `RUN_1`, `RUN_2` and a file with reads that lost their mate | none; use the archive with `download.prefer = "sra"` |
| `PAIRED` | One read in each spot, or one file | `SINGLE` |
| `PAIRED` | [Joined mates](#joined-mates) | `PAIRED_JOINED` |
| `PAIRED` | One read in each spot, in two places of the spots, but not as two equal blocks | `SINGLE`, but never used by itself |
| `PAIRED` | One file with both mates in another order | none |
| any | Three or more biological reads in each spot | none |

`rnaa status --json` gives such a run `declared_layout`, `reads_per_spot`,
`mean_read_lengths` and `suggested_layout`, which is `null` where the table says none. Its
`failure_class` is `needs_setting`. `download`, `quant` and `run` print the same facts in the
line of the failed run. `reads_per_spot` is `null` for files that were not downloaded.

### Use the layout that the reads show

```toml
[extract]
layout_mismatch = "archive"
```

`rnaa quant` and `rnaa run` have the flag `--layout-mismatch` for it.

| Value | Effect |
| --- | --- |
| `fail` | Refuse the run. This is the default. |
| `archive` | Use the suggested layout if it is `PAIRED` or `SINGLE`. |
| `archive+joined` | Also use `PAIRED_JOINED`. This assumes that both blocks have the same order. |

Two reads of a run that was declared `SINGLE` also have to pass the
[pairing check](#joined-mates) on the first million pairs, like joined mates. If they do not,
the run fails, and RNAA does not count the first read alone.

RNAA decides within the same command and does not download the archive again. It prints a
note, and records the declared layout, the layout used, the rule, the read lengths and the
pairing check in the manifests of the extraction and the counts, and in `rnaa lineage`. `rnaa status`
lists the runs. The sample sheet keeps the original value in `declared_library_layout`.
Resolving the run again keeps the layout while its files are the same.

### Give a layout by hand

A layout from a metadata table always wins, also if it repeats the declared one:

```text
run_accession	library_layout
SRR0000001	SINGLE
```

```bash
rnaa add --metadata layouts.tsv
rnaa resolve
```

The values are `SINGLE`, `PAIRED` and `PAIRED_JOINED`. The file roles follow the
corrected layout, so a single FASTQ from ENA becomes usable for such a run too.

## Joined mates

Some paired runs are one stream with all reads of one mate followed by all reads of the
other. The six runs of GSE131616 that were declared paired, for example SRR12513944, are
like this. ENA lists one FASTQ file for them, and the archive has one read per spot.
RNAA recognises the pattern when each read says which mate it is, the mate changes
exactly once and both blocks have the same number of reads. The label is the
segment of the spot in an archive, and `/1` or `/2` in the read name of a FASTQ file.
Either mate can come first.

The read names do not record which reads form a pair, so RNAA refuses the run and asks for
a decision, unless [`layout_mismatch`](#layout-conflicts) is `archive+joined`:

| `library_layout` | Use of the reads |
| --- | --- |
| `PAIRED_JOINED` | Read i of one block is paired with read i of the other. Trimming, strand detection and counting then work as for any paired run. |
| `SINGLE` | Each mate counts as a fragment of its own, so **every fragment is counted twice**. Counts per orientation have no meaning, because the mates of a pair have opposite orientations: use neither `--strand forward` nor `reverse`, and ignore unique counts by orientation. |

`PAIRED_JOINED` assumes that both blocks list the fragments in the same order. RNAA checks this
on the first million pairs before it counts the run. It maps the reads as pairs and as
single reads, and requires that

- at least 80% of the pairs with two mapped mates fit a common transcript,
- the mapping rate of the pairs is at least 90% of the rate of the single reads, and
- the median fragment has at most 700 bases.

Otherwise the run fails with these numbers, also when fewer than 100 pairs have two mapped
mates. In SRR12513951, mates of 99.3% of these pairs fitted one transcript, 94.7% of the pairs
and 95.6% of the single reads mapped, and the median fragment had 188 bases.

The check cannot see a shift that starts after the first million pairs. Compare
`n_pseudoaligned` of the complete run with the `paired_rate` of the check, which
should be similar. Both were 94.6% to 94.7% in SRR12513951.

`PAIRED_JOINED` refuses blocks of different size, a second change of the mate and reads
without a mate label. The manifests of extraction and counts record the declared layout, the
pattern, the block order, the layout used and the check. `rnaa lineage` shows them as `library`.

With `download.prefer = "fastq"`, the default, `PAIRED_JOINED` uses the FASTQ file and
splits it. The separated reads are stored uncompressed, about 28 GB for
SRR12513944.

## Archive discovery

`resolve` and `run` preserve complete FASTQ selections by default. They also read
ENA's archive columns. With `download.prefer = "sra"`, or when no complete FASTQ
group is available, they can discover a missing public archive through
[NCBI's SRA Data Locator v2](https://www.ncbi.nlm.nih.gov/Traces/sdl/2/). Sample
filters apply before those extra requests. Rerun `resolve` or `run` after changing
the preference; a standalone `download` uses its already resolved sources.

The lookup requests SRA Normalized data and verifies the exact accession, size,
MD5 and a stable public HTTPS location. It excludes SRA Lite/simplified qualities,
cache companions and locations requiring credentials, cloud identity, payment or
rehydration. Missing supported archives leave the declared sources available for
normal preference fallback. Invalid or unavailable metadata fails resolution
without replacing the previous cohort. No charges or credentials are authorized
by the lookup.

Each lookup admits one CPU and approximately 64 MiB before fetching/decoding a
response capped at 1 MiB. Requests have a 30-second timeout and at most three
transient attempts, with cancellation checks during reads and retry waits. This
bounds this optional metadata phase; initial ENA/cohort objects and broader
combined resource estimates still have separate work in the roadmap.

## Extraction contract

The caller supplies an extraction job lease, a run with a declared
single-end or paired-end layout, and a local SRA file verified against the
selected download. RNAA decodes into the unpublished extraction generation
and seals and commits the complete result. Existing attempt directories are
refused.

The archive is verified against its recorded SHA-256 and read in place. It must have the
same file identity after decoding. Every spot must give one or two complete biological reads
for the declared layout, and the mates must have the same places in all spots. Invalid
Phred+33 qualities fail. RNAA does not invent or repair missing qualities. The size of the
output must equal the size that the read lengths give.

Run IDs contain 1–240 ASCII letters/digits or `_.-`, with one safe path component.
Headers become `@RUN.SPOT` for single-end reads and `@RUN.SPOT/1` / `/2` for pairs.
The request includes this prefix, the layout and the version of the reader's output. That
version changes only when the same archive gives other reads. Archive filename aliases and operational caps are excluded from
scientific identity. The final files also pass RNAA's normal complete FASTQ validator.

## Owned publication and reuse

`extract_owned` with `ReadDemand::Physical` consumes an `extract` job lease on the same `run:ID` resource used
by download, preprocessing, quantification and retention. Its supplied archive
must be the only SRA in the exact verified selected SRA-only download generation.
It checks the current source request, declared layout and catalog/on-disk source
policy before work and before publication. Unsealed files, copied aliases outside
the selected producer, and another stage's lease grant no extraction authority.

Extraction has a distinct output group and `payload/extract/RUN` directory. Project
root and download/raw mappings remain unchanged. Complete validated FASTQ and manifest witnesses
are sealed with the full scientific request and archive dependency. Output rewrites
after validation cannot acquire new trusted digests during publication. The head,
registrations, event, job success and `VERIFIED` run state change in one transaction.
Errors preserve the previous head and record `EXTRACT_FAILED`; cancellation and
expired-owner recovery retain their normal durable-job rules.

Per-run metadata is sized with scalar catalog queries before decoding. A cache
miss drops its decoded metadata and claims before waiting for storage/execution.
Fresh publication admits metadata and the peak execution envelope atomically,
then retains the metadata allowance through sealing and commit. An impossible
combined memory request fails before creating a generation. Growing metadata/tree
reads are refused under the admitted limits. These cooperative estimates still
need large-history qualification.

Exact archive-byte aliases can reuse
the original immutable result through a verified use-time binding to the current
archive producer. Execution caps, line limits and timeouts are operational settings:
they do not invalidate completed identical output or cap a cache hit. Pruned or
missing output cannot satisfy this extraction API's physical FASTQ requirement.
`extract_owned` with `ReadDemand::Evidence` consumes a separate `extract_source` lease on the same run
resource. It selects verified read provenance, including exact authorized pruning
receipts, and binds byte-identical archive aliases without native decoding. A
cache miss returns no selection; this API never creates a generation or marks
physical reads ready. Its success/failure preserves run progress at the library
boundary. The CLI follows selection with protected count/QC reconciliation before
scheduling consumers. An unchanged count request can reuse pruned reads as evidence;
a new request must restore or reconstruct physical inputs. Selection verifies the
selected archive, extraction request, complete
read roles and current registrations.
Consumers retain the witnessed source through their final catalog checks; large
inspection claims shrink to resident witnesses between validation phases.

Count-backed extracted FASTQs participate in normal retention and reversible file
cleanup. A changed request can restore a complete trashed input group, extract a
retained archive or redownload the selected archive after permanent purge. An
archive at an unregistered path is not adopted. `--no-download` prevents required
archive redownload as well as FASTQ redownload. Switching to a direct FASTQ source
retires active extraction registrations while preserving immutable history.
A manual restore can recover the old extracted files at their original paths.
While the direct download remains selected, those files stay outside the active
read registry even if the direct reads have since been pruned.

Workers start independent ready FASTQ work before extraction. A follower protects
a live extraction or source-selection owner and does not retry an observed
failure/cancellation in the same invocation, including when a newer owner has
already claimed the run. Observations made during initial reconciliation carry
into scheduling. Source selection runs in a joined worker and releases reservations
on cancellation. After parent death the scheduler honors the actual 45-second lease,
abandons partial work and creates a fresh generation. A failed replacement
preserves earlier counts and returns an unsuccessful command status.
Progress identifies active/pending extraction separately and does not count
decoded FASTQ bytes as additional downloads. Extraction time remains an unknown
ETA rather than being omitted from a numerical completion estimate.

Run states are stored as text, so the new extraction states need no schema rewrite.
Existing projects reopen without data migration. Older binaries that do not know
these labels cannot safely manage projects containing them; do not downgrade an
active extraction project. `lineage --group extract` can inspect its provenance.

## Execution and capacity

Threads decode blocks of the archive, and one thread puts them in order, hashes them and
writes them. RNAA uses up to four threads, or two beside trimming, and fewer when
`resources.memory_mb` or the CPUs are short. Each thread takes 128 MiB. Aligned archives
[need more](#aligned-archives). Disk space for the exact size of the output is reserved before
decoding. Cancellation and the deadline (`timeout_seconds`, 24 hours) stop the threads at the
next block.

## Evidence

The reads of rsra were compared byte by byte with those of NCBI's own library, for more than 100
public archives of different years, instruments and layouts. The
[list](https://github.com/deminden/rsra/blob/main/docs/comparison.md) is in its repository. RNAA's
tests decode small archives through complete commands. They cover damaged archives, changed
sources, pruning and recovery of reads, cancellation, competing capacity, restarts and the reuse
of extractions from RNAA 0.9.
