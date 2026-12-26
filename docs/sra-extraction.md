# SRA extraction implementation status

The normal `rnaa quant` workflow and `run`'s shared ingest scheduler now route a
selected SRA-only download through the owned `xsra` extraction producer. Archives
and decoded reads have separate sealed generations, source checks and durable
attempts. Offline whole-command tests exercise native preprocessing/counts,
retention/recovery, concurrent commands and real-lease restart. Release-profile
real-xsra CLI checks now pass on macOS/Linux ARM64 for single/paired inputs,
native counts/preprocessing, aliases and reconstruction. That probe seeds resolved
descriptors and uses a synthetic reference. A separate [public SRA cohort
qualification](../validation/cli/sra-cohort-qualification.json) now passes a fresh
four-sample `run`, native analysis, explicit contrast, strict export/survey and
unchanged reuse of all 15 heads on both platforms, without seeded descriptors or
scientific outputs. Larger archives/histories and combined scale remain open. The optional native VDB skeleton remains deferred until
the wrapper is stable, as specified in the development plan.

Default FASTQ workflows retain their linked-library requirements. The adapter
requires an explicitly installed `xsra 0.2.29` executable; RNAA does not install or
bundle it. Building that tool can require its own C/C++/CMake prerequisites.

## Commands and configuration

`download` publishes a selected single SRA file as `EXTRACT_PENDING`, never as
ready FASTQ. `quant` extracts it before preprocessing or quantification. `run`
uses the same producer after its resolution/download steps. A complete direct
FASTQ selection continues to use its download producer and needs no xsra tool.
Unsupported layouts and incomplete paired output fail with prior results intact.

The optional `[extract]` settings default to:

```toml
[extract]
executable = "xsra"
max_output_bytes = 0
child_memory_bytes = 1073741824
fetch_references = true
reference_cache = ""
incomplete_spots = "fail"
max_line_bytes = 1048576
timeout_seconds = 86400
```

The executable can be an explicit path or a name resolved from absolute PATH
entries. Other limits must be positive and fit checked memory/deadline arithmetic.
`max_output_bytes = 0` derives the size of extracted files from the archive. RNAA then
requires that much free disk space before it writes them. Projects made before 0.7.0
have a 64 GiB limit in their `rnaa.toml`, which stops runs above about 145 million
read pairs. Set it to 0 there.
Fresh decoding requires a local worker budget and shared capacity of at least
three nominal CPUs, and uses up to four more to trim the reads meanwhile; a verified cache selection can use one. `doctor --json`
reports tool availability without executing it, installing it or opening a
resource pool. A missing optional tool does not make a FASTQ-only project invalid.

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

When the disk is full, RNAA waits up to `resources.wait_seconds` (300) for space that other jobs
free. After that the run fails with the class `needs_resources` and the resource `disk`.

## Aligned archives

Some archives store reads as alignments and leave the sequence to a reference at
NCBI, for example SRR6129069. RNAA recognises them from their list of tables. While
xsra decodes such an archive, it asks RNAA for each reference sequence on a local
address. RNAA fetches the sequence from NCBI, checks its published size and MD5, and
passes it on. xsra itself has no access to the network. The bases are also checked
against the checksums in the archive.

The sequences stay in `extract.reference_cache`, by default
`$HOME/.cache/rnaa/refseq/v1`, and are checked again before each use. A human
assembly takes about 0.7 GB. On a cluster, point the setting to a directory that the
nodes share. The extraction manifest and `rnaa lineage` list the accession, address,
size and MD5 of each sequence that was used.

These archives need more memory: RNAA allows xsra at least 6 GiB. A run of 68 million
pairs, SRR10215494, reached 2.1 GB, and one of 61 million single reads, SRR19378991,
4.3 GB. With `fetch_references = false` such a run fails with the class
`needs_setting`.

xsra can crash with a segmentation fault on these archives, mostly with GRCh38 and its many
short sequences. The NCBI library in xsra loads each sequence in a new thread, and goes wrong
when that thread ends before the one that started it runs on. With SRR16313925 this stopped one of
four decodings on an idle computer, and more on a busy one. RNAA starts a crashed decoder again, up
to three times, and then fails the run with the class `temporary`. The complete output of an
attempt is unaffected.

The setting does not change the identity of an extraction. Projects of RNAA 0.8.1 and
earlier can have `allow_remote_references`. It only keeps their finished extractions
valid.

## Incomplete spots

A paired archive can hold spots with a read of only one mate, for example when reads were
filtered before submission. In SRR25432047 the first 96,276,332 spots have both mates, and
the other 33,099,909 have one. A spot number can also be missing altogether. RNAA stops
at the first such spot and says which one it is. Then:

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
Spots that are out of order, or an archive that ends before its described number of
spots, are errors with either setting (`permanent_data`).

## Layout conflicts

RNAA compares the declared layout with the archive before decoding. A run that is
declared `PAIRED` but has one biological read per spot is refused, because the bases
can be one read or two mates. RNAA reads such an archive once more to look for
[joined mates](#joined-mates), which takes as long as extracting it. To correct the
layout, add a metadata table and resolve again:

```text
run_accession	library_layout
SRR0000001	SINGLE
```

```bash
rnaa add --metadata layouts.tsv
rnaa resolve
```

The values are `SINGLE`, `PAIRED` and `PAIRED_JOINED`. The file roles follow the
corrected layout, so a single FASTQ from ENA becomes usable for such a run too. The
sample sheet keeps the original value in `declared_library_layout`.

## Joined mates

Some paired runs are one stream with all reads of one mate followed by all reads of the
other. The six runs of GSE131616 that were declared paired, for example SRR12513944, are
like this. ENA lists one FASTQ file for them, and the archive has one read per spot.
RNAA recognises the pattern when each read says which mate it is, the mate changes
exactly once and both blocks have the same number of reads. The label is the
segment of the spot in an archive, and `/1` or `/2` in the read name of a FASTQ file.
Either mate can come first.

The read names do not record which reads form a pair, so RNAA refuses the run and asks for
a decision:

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
splits it without `xsra`. The separated reads are stored uncompressed, about 28 GB for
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

## Adapter contract

The caller supplies an extraction job lease, a run with a declared
single-end or paired-end layout, and a local SRA file verified against the
selected download. RNAA decodes into the unpublished extraction generation
and seals and commits the complete result. Existing attempt directories are
refused.

Embedding programs dispatch the internal guardian before normal startup.
The RNAA binary and qualification example both dispatch it. A library
caller can supply a `GuardianLaunch`. The extraction job passes its writer
lock and generation-store pin to the guardian and native tool. The inherited
locks protect the run and its files after parent death.

The executable is copied through a verified reader into a temporary private file.
The archive is verified and read in place through a private name, and must have the
same file identity after decoding. VDB settings disable remote/site/user repositories, except for RNAA's own local address
for the references of [aligned archives](#aligned-archives);
the command receives an existing local archive, not an accession. This is tool
configuration, not an operating-system network isolation boundary. Frozen input and
executable digests are recorded, and their original sources are checked again before
success. Temporary tool and settings copies are removed on normal completion.

Extraction uses one xsra worker, uncompressed FASTQ on a supervised stdout pipe,
`--skip-technical`, `--min-read-len 0`, and no sampling or spot limit. Every spot
reported by xsra's archive description must yield exactly one or two complete
biological reads for the declared layout. IDs must be consecutive and segments
consistent. Missing mates, reordered/extra/missing spots, empty reads and invalid
Phred+33 qualities fail. RNAA does not invent or repair missing qualities.

Run IDs contain 1–240 ASCII letters/digits or `_.-`, with one safe path component.
Headers become `@RUN.SPOT` for single-end reads and `@RUN.SPOT/1` / `/2` for pairs.
The request includes this prefix, layout, decoder revision, tool version and
executable digest. Archive filename aliases and operational caps are excluded from
scientific identity. The final files also pass RNAA's normal complete FASTQ validator.

## Owned publication and reuse

`extract_owned` with `ReadDemand::Physical` consumes an `extract` job lease on the same `run:ID` resource used
by download, preprocessing, quantification and retention. Its supplied archive
must be the only SRA in the exact verified selected SRA-only download generation.
It checks the current source request, declared layout and catalog/on-disk source
policy before work and before publication. Unsealed files, copied aliases outside
the selected producer, and another stage's lease grant no extraction authority.

Extraction has a distinct output group and `payload/extract/RUN` directory. Project
root and download/raw mappings remain unchanged. The frozen scratch copies also
stay inside the attempt payload. Complete validated FASTQ and manifest witnesses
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

Cache lookup requires the currently installed executable's exact SHA-256, even
when decoding can be skipped. Missing tools are an error; a changed executable
cannot reuse a previous executable's request. Exact archive-byte aliases can reuse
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
read roles, current registrations and currently selected executable bytes.
Retargeting a tool symlink cannot silently preserve an older tool identity.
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

The developer example seeds a witnessed archive into a synthetic
download generation and exercises this library workflow. It is separate from
normal CLI scheduling and is not evidence of whole-command SRA recovery.

## Execution and capacity

Defaults are a 24-hour whole-adapter deadline, 1 MiB line limit, no fixed output cap
and a 1 GiB child-memory allowance. Execution keeps one peak CPU and
memory claim across freezing, probing, and streaming, and resizes its disk
promises. Probing and streaming use three nominal CPUs (extractor, guardian and
parent), child memory plus a separate 32 MiB guardian allowance. Probing adds
1 MiB for control parsing; streaming adds `16 × line_limit + 16 MiB` for parent
parsing and 8 MiB for output blocks. Disk space for the expected output is reserved
before decoding, and at least a 64 MiB window when the archive does not describe its
reads. Promised bytes shrink only after visible writes. A refused growth stops the
child and leaves no success manifest.

Linux/macOS supervision uses a fresh guardian in a private session/process group.
Native data has a separate bounded nonblocking socket; control requests are capped
at 64 KiB, private replies at 4 KiB and diagnostics at 64 KiB. The guardian checks
its kernel parent relationship as well as its lifeline, so a concurrent fork cannot
hide parent death by retaining a copied socket. Parent death, deadline, memory
refusal or cooperative cancellation stops the native process group. An exited
guardian's PID stays reserved until group shutdown to avoid signaling a reused ID.
Stopped child events are distinct from terminal exit events.

Supervision refuses nondefault `SIGCHLD` handlers, ignored `SIGCHLD` and
`SA_NOCLDWAIT` before spawning a child. Embedding applications must also refrain
from changing that disposition or independently reaping supervised children with
`waitpid(-1)` while work is alive; this unsupported concurrent policy cannot be
detected from a one-time disposition check.

Sampled RSS refusal is not an operating-system hard memory ceiling. On platforms
where task inspection disappears before the exit becomes waitable, a bounded
100 ms retry continues parent/deadline/exit checks; persistent inspection failure
still refuses the operation. Fast native exits have a repeated regression check.

Resource owner descriptions are intentionally inherited by both guardian and
qualified native tool. Releasing an exported reservation probes a fresh lock description
before removing capacity; surviving inherited owners keep its catalog row held.
Generation pins use the same explicit inheritance. No global parent descriptor
flags are changed. If **both** supervisors are killed, a surviving native process
can retain capacity and cleanup exclusion until it is terminated. The qualification
probe exercises that case with explicit native termination; it does not claim that
a killed guardian can continue supervising.

Transport endpoints and ownership handles are privately duplicated away from
standard descriptor slots before launch. Tests include closed stdin/stdout and a
real inherited lock originally opened at descriptor zero, so child stdio setup
cannot silently overwrite maintenance ownership.

The real single-parent SIGKILL and native-only lock-retention boundaries are
qualified for the recorded xsra binaries on both platforms. Controlled CLI tests
cover synthetic archives/failure tools with real downstream native engines;
the separate [public CLI record](../validation/cli/README.md) covers real-xsra
release binaries. Neither qualifies every archive layout or large workloads. Abrupt parent
death can also leave frozen copies in its private attempt for later owned cleanup.
Archive types needing unavailable auxiliary data, irregular biological layouts,
missing qualities and other xsra limitations are not silently approximated.

## Evidence

[Adapter qualification](../validation/sra-adapter/README.md) records real single-end
and paired archives compared record for record against publisher-checked ENA FASTQ.
Offline tests additionally exercise malformed/incomplete records, source mutation,
output/capacity refusal, cancellation after child startup, diagnostic flooding and
inherited pipe writers. Separate CLI tests cover single/paired count production,
tool/output refusals, scientific invalidation, cache aliases, pruning/trash/purge
recovery, cancellation, competing capacity and real 45-second lease restart.
These synthetic cases do not qualify every SRA layout or large biological workloads.
