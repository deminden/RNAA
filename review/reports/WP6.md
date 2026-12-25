# Phase 6 — Docs and process

| Item | Status |
|---|---|
| Two-page README, `ROADMAP.md`, ADRs, `docs/glossary.md`, `CONTRIBUTING.md` | done (`a0133dc`) |
| Network filesystems detected at `init` and in `doctor` | done (`fa9c443`) |
| Resource-estimate calibration | correlation and edge annotation, modules, reference builds, DE, quantification, preprocessing, exports, surveys, FASTQ downloads, archive discovery, owned SRA extraction, and project reports |

## Memory calibration

`bench/calibrate.py` runs the `rnaa-bench analysis` scale probes on synthetic
matrices. It adds the stage's fixed allowance to the probe's working estimate
and checks it against process RSS. The phase probes read live claims from
disposable resource pools and check each RSS sample against the combined
claim present during the sample.

    measured peak  <=  admitted memory  <=  8 x measured peak

RSS includes the process baseline. The first qualification on the
development Mac (Apple M5) is saved in
[`2026-11-18-memory-calibration.json`](../../bench/baselines/2026-11-18-memory-calibration.json).

### Active phase evidence

The measurements below follow the admission points in the current code.
Resident index and source-metadata claims are counted with the work they
protect. Where a release reading supplements the live sampler, the report
identifies the short reservation it covers.

| Workflow | Phases checked | Evidence |
| --- | --- | --- |
| Reference preparation | Cached remote source verification, local workspace setup, FASTA and GTF planning, native build, publication | [Current reference calibration](#check-current-quantification-and-reference-admission), [cached remote source](#calibrate-cached-remote-reference-verification) |
| Download and archive discovery | Active storage inspection, transfer prefix, transfer, verification, publication, archive descriptor lookup | [Download phases](#check-memory-during-each-download-phase), [archive lookup](#archive-descriptor-lookup) |
| Extraction | Input witness, inspection, cached proof, execution, publication, and downstream source inspection, verification and recheck | [Extraction phases](#measure-extraction-and-source-checks-by-phase) |
| Preprocessing | FASTQ capture, engine, publication inspection, publication | [FASTQ capture](#account-for-resident-memory-during-fastq-capture), [reference handoff](#carry-reference-repair-memory-into-preprocessing) |
| Quantification | Input scan, cold index load, mapping, publication inspection and publication, plus shared result discovery, validation and copy | [Mapping and publication](#measure-mapping-and-publication-reservations-separately), [index load](#check-the-cold-index-reservation-before-mapping-starts), [shared counts after repair](#share-counts-and-normalization-after-reference-repair) |
| Normalization and DE | Request inspection, planning and preparation, abundance inspection, fit, publication inspection and publication, plus shared source validation and copy | [Normalization phases](#measure-all-normalization-phases-and-charge-process-memory-once), [contrast phases](#measure-contrast-fitting-by-phase), [shared repair](#reuse-shared-results-after-a-reference-rebuild), [shared normalization](#share-counts-and-normalization-after-reference-repair) |
| Correlation | Metadata, cache checks, model inspection and preparation, execution verification, selection, adjustment, network, modules, annotation and publication | [Correlation cache](#measure-correlation-selection-and-local-cache-reuse), [module command](#calibrate-module-enrichment-in-the-correlation-command), [reference handoff](#cover-correlation-after-a-reference-rebuild), [dense publication](#account-for-retained-memory-after-dense-correlation) |
| Exports and reports | Matrix and edge reads, export and survey inspection and writing, project report inspection and rendering | [Export and survey](#measure-export-and-survey-reservations-separately), [native reader](#reuse-the-native-reader-allowance-across-export-and-validation), [project report](#measure-project-report-inspection-and-rendering-separately) |
| Retained views | Inventory inspection, execution, verification and report writing | [Retained shared views](#retained-shared-views), [migration report](#keep-resident-memory-covered-while-writing-the-migration-report) |

| probe | method | genes x samples | admitted | peak | ratio |
|---|---|---|---:|---:|---:|
| correlation top-k | Pearson | 2,000 x 50 | 110.3 MiB | 51.6 MiB | 2.14 |
| correlation top-k | Pearson | 8,000 x 100 | 137.5 MiB | 69.3 MiB | 1.98 |
| correlation top-k | Pearson | 20,000 x 500 | 434.0 MiB | 221.4 MiB | 1.96 |
| correlation top-k | Spearman | 8,000 x 100 | 137.5 MiB | 69.2 MiB | 1.99 |
| correlation top-k | bicor | 8,000 x 100 | 97.5 MiB | 28.9 MiB | 3.37 |
| correlation top-k | Kendall | 1,500 x 30 | 68.0 MiB | 10.4 MiB | 6.51 |
| modules | Spearman | 2,000 x 30 | 76.1 MiB | 13.1 MiB | 5.82 |
| modules | Spearman | 8,000 x 50 | 118.8 MiB | 32.5 MiB | 3.66 |

One formula was wrong and is fixed: the edge-statistics term counted three
2^20-entry arrays (24 MiB) but the finishing pass holds five at its peak (the
shared atomic bins, their loaded copy, `above`, `largest`, `floor`: 40 MiB).
Before the fix, the working estimate alone (without the 64 MiB allowance) was
below the measured peak for Pearson and Spearman at 2,000 and 8,000 genes;
with the allowance, admission was never exceeded. The large ratios for small
inputs come from the fixed allowance; at realistic sizes the correlation
estimate is about twice the peak.

The 20 November module PCA calibration adds a 60-gene, 2,000-sample case.
The smaller eigensolver reserves 72.2 MiB with a median peak of 11.7 MiB.
Across four shapes and three repeats, all revised reservations stayed within
the calibration bounds. [Raw results](../../bench/baselines/2026-11-20-module-pca.json)

### Module enrichment with scaled pathway sets

The pinned rsfgsea simple-permutation engine accumulates counts in place.
Its parallel implementation also keeps a block of at most 4,096 score
vectors, each bounded by the widest eligible pathway. Module admission now
charges that block or the alternative parallel engine's partial tallies,
whichever is larger. The GMT reader enforces the widest pathway observed
during planning before delivering any wider row to the parser.

The release `--module-pathways` calibration ran on Apple M5 with APFS.

| Pathways × members | Permutations | Threads | Old reservation | Revised reservation | Peak RSS | Revised / peak |
|---|---:|---:|---:|---:|---:|---:|
| 2,048 × 20 | 10,000 | 4 | 715.0 MiB | 93.0 MiB | 15.0 MiB | 6.22 |
| 256 × 20 | 1,000 | 1 | 77.4 MiB | 69.6 MiB | 9.9 MiB | 7.01 |
| 128 × 1,500 | 4,000 | 4 | 171.3 MiB | 167.3 MiB | 40.0 MiB | 4.18 |

All six tables matched byte for byte in each of the three comparisons.
The optional parallel engine reserved the same 93.0 MiB and peaked at
16.7 MiB on the many-pathway case. The contention fixture uses GMT input
size to create a real memory refusal. The overflow test checks that the
maximum integer permutation count leaves room for the engine's pseudocount.
All 24 focused Rust tests passed, including the R module fixtures and
scientific output identity.
[Calibration results](../../bench/baselines/2026-11-23-module-pathway-calibration.json)

### Calibrate module enrichment in the correlation command

`--corr-modules-phase debug` runs the full correlation command with a
nuisance design and deterministic GMT pathways. It checks network preparation,
module enrichment, network execution and publication separately. It verifies
six module tables, the adjusted matrix, model design, metadata and network
against their sealed digests. The module manifest also verifies the pathway
count and permutation settings and confirms that the command found modules.

The 256-sample cases with 32 and 48 MiB of metadata left resident pages
after adjustment. Network preparation now keeps 4 MiB for reader buffers
and catalog work above those pages when they fill the process allowance.
Module and network execution add resident memory above the shared process
allowance to their existing working estimates at each phase boundary.

| Phase with 48 MiB of metadata | Previous claim / peak | Revised claim / peak |
| --- | ---: | ---: |
| Network preparation | 64.0 / 96.7 MiB | 99.8 / 96.0 MiB |
| Module enrichment | 81.7 / 101.3 MiB | 113.6 / 100.7 MiB |
| Network execution | 75.8 / 101.1 MiB | 110.7 / 99.4 MiB |

Six reservations exceeded their bounds in the two wide-metadata cases
before the change. All 20 revised phase checks and five whole-command
checks passed on macOS ARM64. Independently verified scientific requests
and 50 payload digests matched across the five paired cases. Six phase
checks also passed for a 1,024-gene correlation run without modules.
Formatting, strict CLI Clippy, 19 focused Rust tests including the exact
pipeline replay, and two benchmark driver tests passed.
[Module phase measurements](../../bench/baselines/2026-11-26-module-cli-phase-calibration.json)

The probe also measures annotation inspection and annotated-edge writing.
Both checks passed on each of the four current fixtures, including the case
with 48 MiB of metadata. Their reservations covered 1.02–1.50 times sampled
peak RSS. The probe verified the annotated edge file against the sealed
digest in each case, along with the ten previously checked files. All 24
phase checks passed, and the four requests and 40 earlier file digests
matched the previous calibration.
[Annotation phase measurements](../../bench/baselines/2026-11-26-worktree-qualification.json)

## Reference builds

`python3 bench/calibrate.py --refs` runs `rnaa refs prepare` on the benchmark
transcriptomes and on two generated stress cases (`branchy`: transcripts built
from a shared pool of short exons, so most k-mers sit near a junction; `tiny`:
1.5 million 40 bp transcripts), at 1 and 8 index threads, and compares the
build reservation with the process peak. Results in
`bench/baselines/2026-11-18-reference-calibration.json`.

The previous formula reserved far more than any build used, enough to make
ordinary transcriptomes inadmissible: for the 93 MB `matrix` transcriptome it
asked for 54.3 GB of memory and 29.6 GB of index disk, against a 2.4 GB peak and
a 67 MB index (`rnaa-bench setup` failed at the default 16 GB pool). The memory
terms charged 512 + 2k bytes per unique k-mer and 64 per position. A fit over
the five transcriptomes gives about 11 bytes per unique k-mer, 14 per position,
470 per transcript and 4 per decoded byte, plus roughly 16 MiB and half a byte
per position for each extra thread. The reservation is now twice each term plus
64 MiB:

| transcriptome | threads | old reservation | new reservation | peak | new / peak |
|---|---|---:|---:|---:|---:|
| micro | 1 | 2.23 GiB | 417 MiB | 114 MiB | 3.66 |
| matrix-ci | 1 | 2.15 GiB | 387 MiB | 111 MiB | 3.50 |
| matrix | 1 | 50.5 GiB | 6.08 GiB | 2.22 GiB | 2.74 |
| branchy | 1 | 20.9 GiB | 4.51 GiB | 1.74 GiB | 2.59 |
| tiny | 1 | 10.9 GiB | 3.15 GiB | 1.29 GiB | 2.45 |
| matrix | 8 | 50.6 GiB | 6.46 GiB | 2.39 GiB | 2.71 |
| branchy | 8 | 20.9 GiB | 4.91 GiB | 1.88 GiB | 2.62 |
| tiny | 8 | 10.9 GiB | 3.31 GiB | 1.35 GiB | 2.45 |

The index allowance became 64 MiB + 48 per unique k-mer + 4 per position + 256
per transcript (+ names): 4.9x the largest observed index per unique k-mer
(`branchy`) and 6.7x for `tiny`; `validate_outputs` still fails a build whose
index exceeds it.

### Human reference

The pinned GENCODE 48 FASTA and GTF produced an index for 412,044 transcripts
with 586 million k-mer positions. The original estimate refused this input
in a 26 GiB pool. A calibration run with a larger admission ceiling measured
how much memory the build actually used. The revised estimate budgets two
`u64` words plus two bytes per position for collection and radix sorting. It
retains the other graph and worker terms. The planner uses 16 MiB of its
existing base allowance to sort more words before writing a merge run.
[GENCODE release 48](https://www.gencodegenes.org/human/release_48.html)

| Index threads | Old reserved | Revised reserved | Old peak | Revised peak | Revised ratio |
|---:|---:|---:|---:|---:|---:|
| 1 | 28.77 GiB | 21.12 GiB | 4.57 GiB | 4.86 GiB | 4.35× |
| 8 | 30.79 GiB | 23.15 GiB | 3.44 GiB | 4.26 GiB | 5.44× |

Each revised build fit a 24 GiB pool. Across one run per build and thread
count, all five published payload digests and the reference request matched.
The ten revised synthetic builds also passed. Their reservations ranged from
1.92× to 3.34× peak resident memory, and each index met its output size bound.
[Reference calibration](../../bench/baselines/2026-11-23-reference-build-memory.json)

From 0.7.0 large references use a second, lower estimate, checked with GENCODE
v50. The ten synthetic builds reserved 1.83 to 3.27 times their peak.
[Large references](../../docs/adr/0070-estimate-equivalence-classes-from-depth.md)

### Publish local and shared references under the measured memory allowance

`bench/calibrate.py --refs-shared debug` builds synthetic references with
20,000, 80,000, and 320,000 transcripts at 1, 4, and 8 threads. It records
the largest combined claim at each reservation change and samples resident
memory while publication holds the same claims on either side of the
sample. Every publication run recorded samples at its peak claim. The
probe also checks the maximum claim against the OS peak for the whole
command.

The previous shared publication claim was 206.4 MiB, while resident memory
reached 233.0 MiB for the 320,000-transcript reference. The native build
thread had joined, and its allocator could still retain pages. The build
now carries the observed resident bytes above the existing 64 MiB process
allowance into its control reservation before relinquishing the build
claim. If the OS cannot report RSS, it uses the build estimate as the
upper bound.

| 320,000-transcript shared publication | Reserved | Sampled peak | Ratio |
| --- | ---: | ---: | ---: |
| macOS before | 206.4 MiB | 233.0 MiB | 0.89× |
| macOS after | 332.6 MiB | 191.5 MiB | 1.74× |
| Ubuntu ARM64 after | 328.7 MiB | 187.5 MiB | 1.75× |

All 12 revised local and shared publication measurements fit at 1.58–3.50×
peak RSS. All 12 whole-command measurements passed at 2.94–3.97×. The same
encoded inputs produced identical scientific requests and all five payload
digests across both macOS builds and Ubuntu. The probe verifies independent
read-only project and shared files, committed owners, and release of all
reservations.

Formatting, strict workspace Clippy, 44 focused macOS tests, and 36
focused Ubuntu ARM64 tests passed. The local Ubuntu run matched 1,076 input
hashes to the macOS worktree. Tests covered reference admission,
cancellation, shared views, and exact scientific output replay.
[Reference publication measurements](../../bench/baselines/2026-11-25-reference-publication-memory.json)

### Measure all six reference preparation phases

The local and shared reference probe now checks source verification,
workspace setup, FASTA planning, GTF planning, the native build, and
publication on 20,000-, 80,000-, and 320,000-transcript fixtures. The probe
samples the longer phases while their claims are stable and uses opt-in
release readings to capture both source checks and setup even when they
finish between polls. The build sampler stops counting its reservation
when it loses its CPU slot and becomes publication's retained allowance.

Source verification and workspace setup both reached about 30 MiB while
holding 16 MiB reservations. Both now use the existing 64 MiB process
allowance. The other reference reservations retain their existing bounds.

All 36 phase checks and all six process checks passed on macOS ARM64. The
phase reservations covered 1.67–3.85 times sampled peak RSS. Each paired
trial reproduced its reference request and all five published file digests.
The probe also verified the independent shared files and committed owners.
Formatting, strict Clippy for the affected crates, 80 focused Rust tests
including the exact pipeline replay, and two benchmark driver tests passed.
[Reference phase measurements](../../bench/baselines/2026-11-26-reference-phase-calibration.json)

## DE stage

`python3 bench/calibrate.py --de` runs the `de` benchmark scenario on four
synthetic cohorts (two new intermediate datasets, `matrix-48` and `matrix-96`,
were added to `bench/run.py`) and compares the admitted memory recorded in the
catalog with the `rnaa deseq2` process peak.

The old model (`native-de-import-fit-publication-v3`) charged eight bytes per
byte of all inputs together, 128 per transcript-sample and 384 per
mapping-row-sample, and sized outputs for 384-character decimal text although
DE now writes native HDF5. It reserved 9 to 29 times the peak, and the
200-sample `matrix` cohort (36 GB planned memory, over 90 GB planned disk) could not
be admitted on the 32 GB development Mac at all. Measured, the peak is about
40 MiB plus 26 bytes per transcript-sample. The v4 model charges 64 MiB, eight
times the largest single input (inputs are decoded one sample at a time), 128
bytes per transcript, 32 per transcript-sample, 64 per mapping-row-sample and
1,024 per mapping row; output disk follows the native HDF5 layout (counts as
u32, two f64 matrices and one table per contrast, with chunk metadata and three
label copies).

| cohort | samples x transcripts | old reserved | new reserved | peak | new / peak | output: old / new / written |
|---|---|---:|---:|---:|---:|---|
| matrix-ci | 12 x 8,000 | 364 MiB | 229 MiB | 40 MiB | 5.66 | 334 MiB / 39 MiB / 1.1 MiB |
| matrix-48 | 48 x 50,000 | 2.38 GiB | 568 MiB | 131 MiB | 4.35 | 7.1 GiB / 153 MiB / 15 MiB |
| matrix-96 | 96 x 100,000 | 8.46 GiB | 1.35 GiB | 298 MiB | 4.63 | 27.9 GiB / 379 MiB / 53 MiB |
| matrix | 200 x 200,000 | 33.8 GiB (not admissible) | 4.38 GiB | 1.11 GiB | 3.93 | over 85 GiB (computed) / 1.12 GiB / 205 MiB |

The 200-sample cohort ran in the default pool (15 s). Calibration covered
single-run HDF5 abundance inputs with small contrast counts. Multi-run
pooling now carries a separate memory allowance for retained transcript
rows and pooling maps. See [WP1.5](WP1.md#wp15-hdf5-read-in-place).

The newer estimate reserves memory for Cook's replacement and the bounded
cohort QC panel. The same four synthetic cases still meet the admission bound.
[Calibration results](../../bench/baselines/2026-11-20-de-calibration.json)

| Cohort | Reserved MiB | Peak MiB | Reserved / peak |
| --- | ---: | ---: | ---: |
| matrix-ci | 237.9 | 39.3 | 6.05 |
| matrix-48 | 789.9 | 119.6 | 6.61 |
| matrix-96 | 2,265.1 | 307.2 | 7.37 |
| matrix | 8,151.0 | 1,137.2 | 7.17 |

The ashr allowance previously assumed the largest representable mixture grid.
On the unmodified 48-sample fixture that reserved 4.08 GiB with a peak of
134.2 MiB, or 31.1×. The fit now prepares its actual mixture grid and extends
the existing reservation before allocating the likelihood and optimizer
matrices. The same prepared grid supplies the shrinkage calculation. A
refused extension returns `ResourceRefused` and preserves the published DE
generation, as verified with a 252 MiB limit.

`bench/calibrate.py --de debug --quick` measures a 12-sample Wald fit and a
48-sample fit with planted outliers and ashr. The larger fixture contains
50,000 transcripts. Its manifest reported 24 refitted genes. The live memory
claim grew by 27.1 MiB to 816.9 MiB, or 5.17× the 158.1 MiB peak.
The ordinary Wald case reserved 237.8 MiB, or 3.82× its peak. All 23 scientific
reference tests and the pipeline output identity test passed, along with
strict Clippy and formatting.
[Calibration results](../../bench/baselines/2026-11-23-de-shrinkage-memory.json)

### Likelihood-ratio fits

The DE calibration now measures likelihood-ratio testing against `~ batch`
with the full `~ batch + condition` model. The default likelihood-ratio
table and four native expression and size-factor outputs are checked
against the selected generation's catalog digests. The disposable pool
records peak combined memory across all phases, including request
preparation, fitting, publication and ashr growth.

| Samples | Genes | Reserved MiB | Peak MiB | Reserved / peak |
| ---: | ---: | ---: | ---: | ---: |
| 12 | 1,988 | 236.5 | 59.9 | 3.95 |
| 48 | 12,461 | 575.4 | 142.1 | 4.05 |
| 96 | 25,036 | 1,288.9 | 294.8 | 4.37 |

All five measured cases passed on macOS ARM64 with debug binaries. The
12-sample Wald control fit at 3.91× peak RSS. The 48-sample ashr control
refitted 24 genes and fit at 3.79× peak RSS. Eight typed-design and exact
output replay tests passed. [Measurements and output digests](../../bench/baselines/2026-11-24-likelihood-ratio-calibration.json)

### Measure contrast fitting by phase

`bench/calibrate.py --de debug` now measures all seven active reservations for
Wald, likelihood-ratio, and ashr fits. It verifies the requested test, the
outlier refit and shrinkage reservation when applicable, and the published
HDF5 checksums.

The eight-case run passed 63 of 64 checks. Input inspection on the 200-sample
fixture reserved 391.3 MiB against 45.4 MiB RSS, or 8.63×. Inspection now bases
its workspace on the bounded reader and the distinct-gene map. Fitting keeps
its previous decoder allowance. The 96-sample ashr case with the revised
estimate reserved 158.2 MiB for inspection against 42.9 MiB RSS.

The 200-sample follow-up opened a project prepared under the previous engine
pin and rebuilt its reference in the DE process. The build's peak claim was
5.6 GiB. The 674 MiB release reading described its resized control claim.
The first DE request inspection held about 737 MiB against a 64 MiB claim.
All five published HDF5 digests matched the original fit.

A separate process with the current reference measured the revised
200-sample inspection at 251.3 MiB against 46.0 MiB RSS, or 5.46×. A
384 MiB pool admitted the inspection and refused fitting as expected.
The existing result stayed selected.
[Contrast phase measurements](../../bench/baselines/2026-11-26-de-contrast-phase-calibration.json)

### Cover memory retained after a reference rebuild

An automatic reference rebuild can leave allocator pages resident in the DE
process. DE carries that excess into request inspection, planning and
preparation, abundance inspection, and fitting. Publication already observes
what the fit leaves resident. Reference publication now releases its work
claim before releasing the retained build memory.

In the 96-sample replay, the first DE request inspection rose from 64.0 MiB
against 288.7 MiB RSS to 313.9 MiB against 298.0 MiB RSS. Five active phases
previously had samples above their combined live claims. The revised run had
zero. Both runs published the same scientific request and five HDF5 digests.
The active build stayed within its claim in both runs. The 12-sample quick
probe also passed all nine phase checks. Formatting, strict Clippy and 28
focused Rust tests passed, including exact scientific replay.
[Handoff measurements](../../bench/baselines/2026-11-26-reference-de-handoff.json)

### Cover correlation after a reference rebuild

Correlation includes allocator pages left resident by a reference repair in
metadata, request and cache inspection, execution verification, gene
selection, adjustment, and annotation. The model and cache plans carry that
allowance from their inspection claim. The bounded fast paths still apply
when the process fits the 64 MiB startup allowance.

The 48-sample fresh replay's annotation inspection previously reserved
64.0 MiB against 173.5 MiB RSS. It now reserves 183.2 MiB against
167.3 MiB RSS. The probe also repeats the repair with a sealed correlation
result present, measures both cache reservations, and verifies the
scientific files after the command. All 76 phase checks and four command
checks passed at 12 and 48 samples. Phase reservations ranged from
1.02 to 2.59 times peak RSS. Samples above a live claim fell from 3,944
to zero. All four paired scientific requests and 24 paired payload digests
matched. A separate 48-sample replay reused its sealed correlation output
with a valid reference and passed all nine checks.
[Reference-to-correlation measurements](../../bench/baselines/2026-11-26-reference-correlation-handoff.json)

### Reuse shared results after a reference rebuild

Shared DE and correlation account for the memory left by reference repair
during source discovery, validation, copy, and local publication. The
retained source proof holds its usual metadata allowance between phases.
The active discovery and work reservations include the extra resident memory.

Across 12- and 48-sample cohorts, 32 phase checks and eight command checks
passed. The phase reservations ranged from 1.14 to 2.82 times measured
peak RSS. The paired 12-sample runs went from 522 uncovered RSS readings
to zero. Both receivers selected the original foreign generation and
matched the producer's scientific request and sealed payload digests at
both cohort sizes.

The calibration now uses the same producer and consumer for both commands.
The setup reference builds per cohort fell from four to two, and both
measured repairs still run. The optimized quick replay took 43 seconds and
passed all 20 phase and command checks with identical digests. The ordinary
shared analysis control passed 28 checks. Formatting, strict Clippy for
the affected crates, and 95 focused Rust tests passed.
[Shared repair measurements](../../bench/baselines/2026-11-26-reference-shared-analysis-handoff.json)

### Share counts and normalization after reference repair

Count reuse carries the scheduler's resident memory allowance into source
discovery, validation, copy, and publication. Publication gives back its
work reservation before releasing the foreign proof it verifies.

The repaired two-library receiver reused the original producer. Discovery
reserved 136.0 MiB against 119.0 MiB RSS. Before the change, the combined
discovery claim was 67.7 MiB against 117.1 MiB RSS. The seven phase checks
and the whole-command check passed. Readings above their live claims fell
from 104 to zero. Scientific requests and abundance digests matched the
previous build, and each receiver matched its producer's sealed run info.
The ordinary shared-count quick check, seven focused Rust tests and strict
Clippy passed.

A separate `matrix-ci` receiver repaired its reference and reused a
sealed normalization result. All seven phase checks passed under the
existing shared analysis allowance. The scientific request and all four
HDF5 digests matched the original producer.
[Shared count and normalization measurements](../../bench/baselines/2026-11-26-reference-shared-count-handoff.json)

### Normalization

`bench/calibrate.py --normalize debug` measures normalization separately
from contrast fitting. It runs the 12-, 48-, and 96-sample matrix datasets
with four fitting threads. The disposable resource pool records every
reservation transition, and the probe fingerprints the scientific request
and the four numerical outputs.

The fitting allowance now sizes decoded transcript rows for one import
batch at a time. The worker count caps later batches. The first sample
has a separate capacity bound for its growing vector. Complete gene
matrices, the transcript index, and pooled technical replicates retain
their own allowances. The revised estimate adds 11 Rust lines.

| Cohort | Previous reservation | Revised reservation | Revised peak RSS | Reservation / peak |
| --- | ---: | ---: | ---: | ---: |
| 12 × 8,000 transcripts | 237.8 MiB | 236.8 MiB | 61.1 MiB | 3.88 |
| 48 × 50,000 transcripts | 789.8 MiB | 728.7 MiB | 136.5 MiB | 5.34 |
| 96 × 100,000 transcripts | 2,264.9 MiB | 1,996.3 MiB | 325.5 MiB | 6.13 |

All three request digests and all 12 matrix digests matched. All 36 focused
tests passed, including resource refusal, normalization and DE reuse,
the tximport oracles, and exact scientific output identity. Formatting
and strict Clippy passed for the affected packages.
[Normalization measurements](../../bench/baselines/2026-11-23-normalization-memory-calibration.json)

#### Count genes before reserving normalization memory

The inspection and import stages use the same transcript-to-gene parser.
Inspection counts distinct normalized gene IDs in the authenticated mapping.
Gene matrices, replacement fits, and table output allowances use that count.
Transcript decoding and the full mapping table have separate allowances.

One paired debug trial per dataset on APFS used four fitting threads.

| Samples × transcripts | Genes | Old peak reservation | Revised peak reservation | Revised peak RSS |
| --- | ---: | ---: | ---: | ---: |
| 12 × 8,000 | 1,988 | 236.6 MiB | 231.5 MiB | 61.3 MiB |
| 48 × 50,000 | 12,461 | 728.3 MiB | 489.9 MiB | 125.7 MiB |
| 96 × 100,000 | 25,036 | 1,995.5 MiB | 970.7 MiB | 317.2 MiB |

The revised estimates were 3.06–3.90 times process peak RSS. The three
scientific requests and 12 published matrix digests matched. The
normalization harness now checks that the emitted gene count fits the
admitted count. Forty-two focused tests passed, including same-size mapping
substitution, preprocessing, and exact scientific output replay. Formatting
and strict Clippy passed for the affected crates. The production function
audit found no functions over 120 lines after shortening preprocessing.
[Gene-count measurements](../../bench/baselines/2026-11-24-normalization-gene-count-admission.json)

Technical replicates now pool within the import batch. Each active sample
holds one accumulated transcript map and the current run's decoder and
duplicate check. In paired debug trials using 48 runs grouped into 24
biological samples with 16,000 transcripts, one-thread fit admission fell
from 542.5 to 319.7 MiB and four-thread admission fell from 544.4 to 350.8 MiB.
The revised claims were 4.53 and 4.32 times measured peak RSS, respectively.
Each run matched the scientific request and all four matrix digests.
[Technical replicate calibration](../../bench/baselines/2026-11-23-technical-replicate-import.json)

## Quantification and preprocessing

The Ubuntu 24.04.5 ARM64 debug run on ext4 passed all four `micro-ci`
memory probes. On a VM with six vCPUs, the one- and eight-thread
quantification claims were 1.70× and 2.28× peak RSS. The corresponding
preprocessing claims were 3.69× and 4.23× peak RSS. Quantification opened
each of the 12 FASTQs once at both thread settings. All six abundance SHA-256
digests matched the macOS release baseline in both Linux runs.
[Raw measurements](../../bench/baselines/2026-11-23-linux-arm64-quant-calibration.json)

The initial `bench/calibrate.py --quant` probe ran `rnaa quant` with one worker on micro (6
samples, about 84 MiB of normalised FASTQ each), micro-ci and a new
`reads-large` dataset (2 samples x 2 million fragments, 849 MiB each), at one
and eight threads, with and without fasterp preprocessing. Results:
`bench/baselines/2026-11-18-quant-calibration.json`.

Quantification (one run's mapping/EM reservation plus the shared index,
against the command's peak) was already within bounds: 2.2-2.5x at one thread,
5.1-6.5x at eight. Its per-thread term is generous but under the 8x limit, so
it is unchanged.

Preprocessing was not. The estimate assumed a full in-flight window
(`threads + 1` batches of 32 MiB per mate) whatever the input size, so an
84 MiB run at eight threads reserved 5.3 GiB against a 0.5-0.9 GiB peak
(6-11x). The window is now capped at the number of batches the input holds
(estimate model `fasterp-native-defaults-v2`):

| run | threads | old reserved | new reserved | peak | new / peak |
|---|---:|---:|---:|---:|---:|
| micro | 8 | 5.30 GiB | 1.27 GiB | 891 MiB | 1.46 |
| micro | 1 | 698 MiB | 698 MiB | 325 MiB | 2.15 |
| micro-ci | 8 | - | 268 MiB | 172 MiB | 1.55 |
| reads-large | 8 | 5.30 GiB | 5.30 GiB | 1.33 GiB | 4.00 |
| reads-large | 1 | 698 MiB | 698 MiB | 176 MiB | 3.96 |

The preprocessing peak is the whole command's, which also quantifies, so the
lower bound is conservative. The micro peak at eight threads varied between
487 and 909 MiB across repeats (scheduling decides how full the window gets).

### Isolated stage measurements

The current `bench/calibrate.py --quant` measures `rnaa quant --no-preprocess`
with one worker and runs native fasterp separately for one verified run per
dataset. A trigger in the disposable quantification pool records the largest
combined reservation, including the loading index and changes to the run's
allowance. The fasterp check uses the accepted engine reservation from its
report. Both compare against process peak RSS at one and eight threads.

With preprocessing's retained sequence buffers sized from observed lengths,
all four macOS ARM64 debug `micro-ci` probes pass. The one- and eight-thread
preprocessing claims are 3.69× and 3.82× peak RSS. The seven long-description
preprocessing cases fit the calibration bound at all measured capacities.
[Measurements](../../bench/baselines/2026-11-24-preprocess-sequence-buffer-admission.json)

Quantification now accounts for the mapper's initial sequence buffer and adds
growth when the batch's maximum sequence span can fill it. Serial fasterp
accounts for one record per mate. Threaded fasterp chooses an initial record
density and increases its claim before accepting shorter records. When the
encoded-size heuristic requests too much disk, the stage can start with a
16 MiB decoded envelope and expand it during processing.

Fasterp now grows position statistics according to sequence length, with
record buffers accounted for separately. On the isolated 3,000-fragment
paired `micro-ci` case at two threads and 512 MiB capacity, the engine
reservation fell from 225.7 to 169.6 MiB. Peak RSS was 27.8 and 28.0 MiB,
putting the admission ratio at 6.06× after the change. At 192 MiB capacity
the case switched to streaming, with the same decoded trimmed files.
[Raw reservations and peak RSS](../../bench/baselines/2026-11-21-preprocess-sequence-admission.json).

All eight debug measurements across `micro-ci` and `micro` fit between peak
RSS and 8× peak RSS. The figures below are admitted memory divided by peak RSS.
The rerun reserved 64 MiB of disk headroom in its temporary projects because
the host could not reliably admit stages with the default 1 GiB headroom.
The larger headroom requirement triggered exact sizing for `micro`
preprocessing in the earlier run.
[Raw reservations and peak RSS](../../bench/baselines/2026-11-21-quant-preprocess-isolated-calibration.json).

| Dataset | Stage | Threads | Earlier | Current |
| --- | --- | ---: | ---: | ---: |
| micro-ci | Quantification | 1 | 2.51× | 2.47× |
| micro-ci | Quantification | 8 | 8.88× | 7.36× |
| micro-ci | Preprocessing | 1 | 7.68× | 6.73× |
| micro-ci | Preprocessing | 8 | 9.87× | 6.85× |
| micro | Quantification | 1 | 2.70× | 2.67× |
| micro | Quantification | 8 | 6.75× | 5.62× |
| micro | Preprocessing | 1 | 12.99× | 3.78× |
| micro | Preprocessing | 8 | 10.41× | 3.79× |

Charging fasterp for the live record buffer kept all four isolated `micro-ci`
and `micro` preprocessing measurements between 2.21× and 4.49× peak RSS.
Both `micro-ci` output digests matched the archived run. The 1,001-read gzip
fixture with a late 48 KiB header reserved 124.1 MiB in a 125 MiB pool and
peaked at 24.6 MiB. It opened one decoder and preserved the decoded bytes.
[Raw reservations, counters, and digests](../../bench/baselines/2026-11-23-preprocess-buffer-admission.json).

The isolated `reads-large` run used the default 1 GiB disk headroom and a
24 GiB memory budget. All four debug probes passed the peak RSS to 8× peak
RSS bound. The fixture contains two paired-end runs of two million fragments
each. The fixture's uncompressed read digests are pinned in `bench/datasets/`.
Run `python3 bench/calibrate.py --quant --quant-dataset reads-large --quant-profile debug`
with the current debug binaries to reproduce the measurement.
[Raw reservations and peak RSS](../../bench/baselines/2026-11-21-reads-large-isolated-calibration.json).

| Stage | Threads | Reserved MiB | Peak MiB | Reserved / peak |
| --- | ---: | ---: | ---: | ---: |
| Quantification | 1 | 350.5 | 125.3 | 2.80× |
| Quantification | 8 | 1,003.2 | 169.3 | 5.93× |
| Preprocessing | 1 | 202.6 | 52.4 | 3.87× |
| Preprocessing | 8 | 282.6 | 76.9 | 3.67× |

### Automatic strand inference

`--quant --quant-auto` measures the positional index and strand sampling at
one and eight threads. The initial fragment allowance now uses the encoded
input size with one mapper batch as its minimum. The reader grows the claim
before forwarding a longer record, a shorter mate, or more fragments than
the current allowance covers.

| Dataset with `--strand auto` | Threads | Reserved MiB before → after | Peak MiB after | Reserved / peak after |
| --- | ---: | ---: | ---: | ---: |
| micro-ci | 1 | 311.4 → 231.5 | 122.3 | 1.89× |
| micro-ci | 8 | 958.8 → 605.3 | 140.8 | 4.30× |
| micro | 1 | 368.7 → 288.8 | 135.4 | 2.13× |
| micro | 8 | 1,021.4 → 804.7 | 208.7 | 3.86× |
| Public yeast | 1 | 896.5 → 422.3 | 159.6 | 2.65× |
| Public yeast | 8 | 1,509.3 → 689.3 | 184.8 | 3.73× |

The yeast measurements reuse the pinned reference and the first 4,000 fragments
of each paired library. They verify the decoded FASTQ and compressed reference
digests from the [orientation fixture](../../validation/scientific/library_orientation.json).
The reverse call for `SRR6357072` and the unstranded call for `SRR22278189`
matched their recorded evidence. The eight-thread case previously exceeded the
8× limit at 8.09×. Across the six positional and two unstranded `micro-ci`
measurements, all abundance digests and decoder counts matched before and after.
[Reservations, process peaks and output digests](../../bench/baselines/2026-11-23-quant-positional-memory.json)

### Mapping worker stacks

Accounting for mapping and reader stacks separately cut the eight-thread
`micro-ci` claim from 455.8 to 269.8 MiB at 128.2 MiB peak RSS. The
eight-thread positional `micro` claim fell from 664.1 to 478.1 MiB at
211.1 MiB peak RSS. The updated eight-thread `reads-large` probe reserved
600.5 MiB and peaked at 172.3 MiB while reading four FASTQs once each.
The 16 MiB stack override added 154 MiB to the eight-thread `micro-ci`
claim for its eleven worker, producer, and coordinator stacks.
[Worker stack and RSS measurements](../../bench/baselines/2026-11-24-quant-worker-memory.json)

Positional index inspection now counts decoded coordinates in compressed bitmaps
before granting the loader's reservation. It charges four bytes per coordinate
for the resident arena and a second copy during loading. A 113 KiB bitmap that
represents 2 GiB of decoded words is refused under a 512 MiB limit before the
loader allocates it. The counting loader skips those bitmaps. The one- and
eight-thread `micro-ci` reruns after this change reserved 1.90× and 4.29× peak
RSS, with matching abundance digests, strand calls and decoder counts.

### Count publication with inactive runs

Count publication sizes the run metadata and registrations for the run it
publishes. Project-wide estimates still cover producer documents used in
cross-run lineage checks. The publication plan grows if the target run's
metadata increases after admission.

Each measurement published one paired library with 4,000 fragments at one
thread. The inactive runs each carried a 32 KiB description. The figures are
medians of three paired runs per catalog size on macOS ARM64.

| Inactive runs | Publication before (MiB) | Publication after (MiB) | Peak RSS after (MiB) | Overall reservation / peak RSS after |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 113.4 | 113.4 | 110.8 | 1.81× |
| 64 | 374.7 | 113.4 | 110.8 | 1.81× |
| 256 | 1,158.9 | 113.4 | 110.7 | 1.81× |

With 256 inactive runs, the previous overall reservation reached 10.46× peak
RSS and exceeded the 8× calibration limit. The revised command also published
under a 352 MiB budget, where the earlier command hit a resource limit before
publishing counts. Request and abundance digests matched in all successful
runs, and each run opened one decoder per mate.
[Raw reservations, process peaks and output digests](../../bench/baselines/2026-11-23-count-publication-calibration.json)

### Analysis with inactive runs

Normalization, DE publication and correlation use the frozen active cohort to
size run records and their metadata. The estimates still cover project-wide
producer histories. Correlation metadata preparation for custom matrices also
reads the run accession, sample accession and declared biological ID from
inactive runs so it can detect columns that name them.

A debug build on macOS ARM64 normalized 12 active libraries and computed a
64-gene top-k network. Each inactive run carried a 32 KiB description. These
figures show the largest simultaneous claim per command in a 4,096 MiB pool,
with a fresh project for every build and catalog size.

| Inactive runs | Normalization before / after (MiB) | Correlation before / after (MiB) |
| ---: | ---: | ---: |
| 0 | 197.7 / 197.7 | 149.5 / 149.5 |
| 64 | 426.2 / 197.7 | 731.5 / 149.5 |
| 256 | 1,203.6 / 197.7 | 2,286.2 / 149.6 |

With 256 inactive runs and a 768 MiB limit, the earlier build refused
normalization publication. The revised build completed both commands.
Normalization reserved about 3.6× peak RSS and correlation about 2.8×.
Both scientific request digests and all six output digests matched across
successful runs.
[Raw reservations, process peaks and output digests](../../bench/baselines/2026-11-23-analysis-publication-calibration.json)

The custom-matrix probe used a separate 64-gene TSV with the same 12 active
runs and inactive catalog sizes. The earlier checker loaded full inactive
records, including the 32 KiB descriptions. The revised checker reads only
the identity fields and still rejects inactive or ambiguous columns.

| Inactive runs | Peak reserved before (MiB) | Peak reserved after (MiB) | Peak RSS after (MiB) |
| ---: | ---: | ---: | ---: |
| 0 | 144.1 | 144.1 | 52.6 |
| 64 | 721.8 | 144.1 | 52.5 |
| 256 | 2,276.6 | 144.1 | 52.7 |

With 256 inactive runs, the revised command also completed in a 768 MiB
pool. Its request and both edge digests matched all successful probes.
The 26 focused tests covered the projected identity lookup, inactive
column refusal, custom-matrix export, and exact macOS output identity.
Formatting and strict Clippy passed.
[Custom-matrix measurements](../../bench/baselines/2026-11-23-custom-matrix-cohort-calibration.json)

## Native sample-matrix export

`python3 bench/calibrate.py --export` normalizes four synthetic cohorts and
exports each matrix as TSV, CSV, and AnnData. It reads the larger of the write
and inspection reservations from the export event and measures the CLI's
peak RSS using the operating system's per-child resource usage. All 12 cases
meet the bound after the estimate change. Before and after measurements are
in `bench/baselines/2026-11-19-export-calibration.json`.

| Samples | Previous reservation, all formats | TSV reservation / peak | CSV reservation / peak | AnnData reservation / peak |
| ---: | ---: | ---: | ---: | ---: |
| 12 | 145 MiB | 111 / 21 MiB | 111 / 22 MiB | 111 / 24 MiB |
| 48 | 312 MiB | 118 / 22 MiB | 118 / 22 MiB | 139 / 42 MiB |
| 96 | 784 MiB | 128 / 21 MiB | 128 / 22 MiB | 214 / 89 MiB |
| 200 | 2,704 MiB | 150 / 22 MiB | 150 / 22 MiB | 488 / 275 MiB |

TSV and CSV sample-matrix exports stream one cell window and the current row
labels. The new reservation covers the column labels, the largest row labels,
chunk metadata, and catalog work. AnnData also reserves the transposed payload,
builder buffers, and encoded annotations. Matrix layout inspection is bounded
before the write reservation. The November 19 measurements used the earlier
planner's 512 MiB cutoff. The current matrix planner inspects layout regardless
of file size. These measurements cover individual matrix exports below that
size. Concurrent verification shared the machine during the second run.

`python3 bench/calibrate.py --export-large debug` exercises the current planner
at 16.9 and 527.3 MiB. The benchmark creates sealed native expression matrices
with row annotations. It checks source identity and output dimensions in each
manifest and records the output digests. The larger fixture has 131,072 genes
and 520 samples.

| Format | Reservation / peak at 16.9 MiB | Reservation / peak at 527.3 MiB |
| --- | ---: | ---: |
| TSV | 130.1 / 38.8 MiB | 138.1 / 39.0 MiB |
| CSV | 130.1 / 38.7 MiB | 138.1 / 38.8 MiB |
| AnnData | 207.4 / 70.0 MiB | 2,324.2 / 796.5 MiB |

All six debug runs on the Apple M5 met the 8× bound. The text export peaks
stayed near 39 MiB across both source sizes. The reservation increased by
8 MiB for the larger native chunk index allowance. AnnData's reservation
covered its transposed array and encoded chunks at both sizes.
[Reservations, peak RSS, and digests](../../bench/baselines/2026-11-23-large-matrix-export.json)

## Native transcript and DE table export

Native transcript export uses fixed numeric windows and bounded identifier
buffers. DE tables reserve the widest gene ID, symbol and biotype from their
authenticated offset arrays, alongside those fixed reader buffers. Each
before/after pair used the same sealed source generation. The CLI measured
each TSV or CSV export in a fresh process on the development Mac.

| Project and output | Reserved before | Reserved after | Peak after across formats |
|---|---:|---:|---:|
| `micro-ci` native transcript abundances | 135.6 MiB | 86.7 MiB | 38.2 MiB |
| `matrix-ci` DE tables | 142.1 MiB | 87.3 MiB | 38.8 MiB |
| 12 samples, 48,000 transcripts, DE tables | 176.1 MiB | 87.4 MiB | 38.9 MiB |

All six runs fit the memory bound at 2.25–2.27× peak RSS. The 20 export
digests matched for their respective formats. All 29 focused tests passed,
including a long annotation beyond the first offset window, export and
survey publication, and scientific output identity. The batch adds 99 Rust
lines including the regression fixture.
[Raw reservations, peaks, and digests](../../bench/baselines/2026-11-23-native-table-export-memory.json)

## Native sparse edge export

Sparse export reserves the native chunk index and buffers for the widest
decoded TSV record. The inspector measures record and field extents with
fixed-size buffers. The export plan reuses those bounds for the same sealed
digest after the resource wait. Disk admission still uses the decoded table
size. The quoted-record regression includes an identifier that spans three
native chunks.

`python3 bench/calibrate.py --export-edges debug` measures TSV and CSV exports
at three sizes. In the paired runs, both binaries read the same sealed source
generation. All six projection digests matched in two sweeps on the Apple M5.

| Edge rows | Previous reservation | Current reservation | Current peak RSS across formats |
| ---: | ---: | ---: | ---: |
| 50,000 | 187.8 MiB | 129.8 MiB | 38.5 MiB |
| 400,000 | 593.7 MiB | 129.8 MiB | 38.6 MiB |
| 1,000,000 | 1,289.5 MiB | 129.9 MiB | 38.8 MiB |

All six cases passed the memory bound. Measuring record extents adds one
decoded pass. The million-row debug export increased from about 1.2 to 1.8
seconds in the second sweep. All 21 focused tests passed, including scientific
output identity, quoted edges, surveys, and a source matrix changed during
write admission. Strict Clippy passed for both binaries.
[Reservations, peak RSS, and digests](../../bench/baselines/2026-11-23-sparse-edge-export-memory.json)

The follow-up inspects batches of field offsets using fixed byte and offset
buffers. Export and survey validation reuse their decoded record
buffers. In two paired debug sweeps, median million-edge TSV export time fell
from 1.88 to 1.42 seconds, and CSV fell from 1.86 to 1.43 seconds. Both used
the 129.9 MiB reservation and peaked below 39 MiB. All six TSV and CSV digests
matched across the two builds and both sweeps. All 46 focused tests passed,
including wide records, large quoted fields, survey validation, and scientific
output identity.
[Paired timings and digests](../../bench/baselines/2026-11-23-sparse-edge-record-throughput.json)

## Combined exports and surveys

`python3 bench/calibrate.py --survey debug` builds 12-, 48-, and 96-sample
synthetic cohorts with 8,000 transcripts. It runs design-checked combined
exports and stratified surveys for a 400-gene top-k network and a 1,300-gene
dense network. Each measured process includes the inspection and write phases.

The dense surveys exceeded the 8× limit because the summary reserved 32 times
the largest matrix's decoded byte count. The summary streams TSV records and
keeps gene and sample identifier sets. The revised estimate covers record and
header buffers, field offsets, and retained identifiers using the authenticated
matrix dimensions and label extents. Historical TSV matrices use their bounded
file sizes for the summary allowance.

| Samples | Dense survey reservation before | Reservation after | Peak RSS after |
|---:|---:|---:|---:|
| 12 | 649.6 MiB | 215.0 MiB | 47.0 MiB |
| 48 | 659.7 MiB | 225.8 MiB | 47.8 MiB |
| 96 | 674.0 MiB | 240.7 MiB | 48.8 MiB |

All 12 debug cases passed after the change. All 156 table and summary
digests matched across the builds. The 30 focused tests covered survey
compatibility, export capacity waits, native matrix projections, and the
scientific output-identity fixture. Formatting and strict Clippy passed.
[Raw reservations, peak RSS, and digests](../../bench/baselines/2026-11-21-survey-memory-calibration.json)

## FASTQ download

`python3 bench/calibrate.py --download debug` runs one download worker against
a loopback origin and checks that the largest combined reservation is between
the command's peak RSS and eight times that peak. SQLite triggers in a
temporary resource pool record each grant and resize, including claims that
end between sampling intervals. The probe verifies that all registered reads
were published and that the worker released every reservation. The RSS
measurement covers the complete CLI process.

| Fragments | Mates | Bases per read | Reserved MiB | Peak MiB | Reserved / peak |
|---:|---:|---:|---:|---:|---:|
| 3,200 | 1 | 100 | 80.3 | 40.7 | 1.97× |
| 3,200 | 2 | 100 | 96.4 | 40.9 | 2.35× |
| 40,000 | 2 | 100 | 96.4 | 41.6 | 2.31× |
| 250,000 | 2 | 100 | 96.4 | 41.8 | 2.31× |
| 4 | 2 | 1,048,575 | 96.4 | 45.2 | 2.13× |

The longest reads use the default 1 MiB line allowance including the newline.
Both cases in the release quick probe passed.
[Raw download measurements](../../bench/baselines/2026-11-21-download-memory-calibration.json)

### Multi-lane and shared download publication

The harness now measures shared 16- and 32-lane paired libraries, fresh
opaque archive publication, and publication with a pre-existing archive
blob. Each case records the prefix scan, transfer, verification and
publication claims. It checks the local file digests and requires a
committed owner and independent read-only inodes for each shared file.

The publication plan now sums the lengths of completed transfer receipts.
It budgets for pretty JSON output from that sum and applies a combined
encoded-byte limit while reading the receipts. The previous fixed per-file
term reserved 577.6 MiB for the 16-lane fixture, or 12.42× peak RSS. The
updated fixture reserved 145.9 MiB at 3.13× peak. The 32-lane claim was
227.5 MiB at 4.76× peak. All nine debug cases fit at 1.70–4.76×, and
payload digests matched in all four before-and-after cases.

All 75 selected Rust tests passed, including the aggregate receipt budget
regression, HTTP restart, SRA workflows and exact scientific output.
Formatting, strict Clippy and both benchmark unit tests passed. The
production change and its regression test added 52 Rust lines.
[Download receipt calibration](../../bench/baselines/2026-11-24-download-receipt-reservations.json)

## Owned SRA extraction

`bench/calibrate.py --extract` checks the two pinned public archives using
xsra 0.2.29 and the owned adapter example. The fixture seeds a sealed download
to isolate extraction. The probe records live pool commitments and samples
combined RSS for the adapter, guardian, and native decoder. It also records
the OS wait peak and the decoder's own observed peak. All three extracted
FASTQ digests match the earlier ENA qualification and the baseline build.

The extraction metadata claim now comes from the existing per-run catalog
and configuration. Final publication sizes its manifest and inventory from
the generated outputs. Removing the duplicate pre-decode allowance saves
512 MiB per active extraction. The configured decoder memory limit still
determines the native child allowance.

| Archive | Layout | Spots | Reserved before | Reserved after | Sampled peak after | Reserved / peak |
|---|---|---:|---:|---:|---:|---:|
| SRR10664993 | Paired | 430 | 1,153.0 MiB | 641.0 MiB | 210.1 MiB | 3.05× |
| SRR1574235 | Single | 672,164 | 1,153.0 MiB | 641.0 MiB | 149.2 MiB | 4.30× |

The test suite exercises fresh publication under 768 MiB and rejects a
608 MiB total before creating a generation. Metadata contention fixtures add
catalog bytes on lease acquisition and observe the resulting admission wait.
All 54 focused tests passed, along with formatting and strict Clippy.
[Raw reservations, process measurements, and digests](../../bench/baselines/2026-11-21-sra-extract-memory-calibration.json)

Adding `--extract-retained` seeds 1, 32, or 384 sealed historical generations
for the same run. The calibration measures a fresh extraction and a second
invocation that must reuse its result without starting a decoder.
The paired comparison matched both pinned FASTQ digests and preserved the
historical files, registries, and seals.

Owned extraction now sizes metadata from the selected extraction and matching
requests. It retains the allowance for download ancestry and count-backed
pruning evidence. With 384 retained generations, the fresh reservation fell
from 812.0 to 641.6 MiB. Reuse fell from 236.6 to 65.8 MiB, or from 13.68× to
3.86× peak RSS. All six revised measurements fit at 3.04–4.39× peak RSS.
[Retained extraction measurements](../../bench/baselines/2026-11-23-retained-extraction-memory.json)

The retained probe also captures the selected source, verifies its FASTQ
outputs, and rechecks the source in a catalog transaction. The source claim
includes the selected extraction, its download ancestry, and the metadata
needed to recognize authorized pruning. The three revised source reservations
were 74.0 MiB at 4.33–4.87× peak RSS. At 384 retained generations the
reservation fell from 244.8 to 74.0 MiB, with a 17.1 MiB peak after the change.
All three cases matched the pinned FASTQ digests and preserved the sealed history.
[Extraction-source measurements](../../bench/baselines/2026-11-23-retained-extraction-source-memory.json)

The expanded probe passed all 18 runs across the paired archive and the
28 MiB single-end archive. At 384 retained generations the single-end case
reserved 641.5 MiB for fresh extraction, 65.7 MiB for reuse, and 73.8 MiB for
source validation. Those claims were 4.23×, 3.81×, and 4.34× the respective
peak RSS. Both layouts reproduced the pinned FASTQ digests and preserved
the historical payloads and seals at all three depths.
[Retained extraction measurements for both layouts](../../bench/baselines/2026-11-23-retained-extraction-layouts-memory.json)

### Measure extraction and source checks by phase

The extraction probe now checks RSS against active claims for input
verification, inspection, reuse, decode, publication, and extraction-source
validation. It samples the process tree during decode and takes release
readings for short, exclusive claims. The original whole-command
measurements are still recorded.

The paired archive exposed one sample where the initial publication claim had
already shrunk to its retained metadata while the CPU claim was still active.
Publication and extraction-source capture now return CPU before shrinking
the memory claim to their retained metadata.

All 20 macOS ARM64 debug runs passed, including 74 phase checks at
2.72–4.81× measured RSS. Every sampled phase fit its live claim. Both
layouts matched the pinned FASTQ digests and preserved their seals and
payloads through 384 retained generations. Formatting, strict Clippy on
the affected crates, and 141 focused Rust tests passed.
[Extraction phase measurements](../../bench/baselines/2026-11-26-extract-phase-memory.json)

## Project reports

`bench/calibrate.py --report debug` measures the largest reservation across
report inspection and rendering with a private resource pool. It records peak
RSS for the report process. The probe covers an empty project, the native
`micro-ci` counts fixture, and synthetic cohorts with sealed DE and top-k
correlation outputs.

| Project | Reserved before | Reserved after | Peak after | Reserved / peak |
|---|---:|---:|---:|---:|
| Empty | 192.6 MiB | 64.5 MiB | 22.0 MiB | 2.94× |
| `micro-ci` | 209.4 MiB | 144.4 MiB | 34.8 MiB | 4.15× |
| 12 samples, 8,000 transcripts | 212.2 MiB | 148.1 MiB | 31.5 MiB | 4.70× |
| 48 samples, 8,000 transcripts | 227.3 MiB | 163.2 MiB | 33.3 MiB | 4.90× |
| 12 samples, 48,000 transcripts | 254.5 MiB | 190.4 MiB | 39.9 MiB | 4.77× |

All five reports meet the memory bound, and their Markdown digests match
after normalizing generated run and generation identifiers. The empty project
previously reserved 8.86× its peak. All 27 focused storage and CLI tests passed,
along with formatting and strict Clippy for the affected crates.
[Raw reservations, process peaks, and digests](../../bench/baselines/2026-11-23-report-memory-calibration.json)

### Stream differential expression in reports

Project reports read differential expression values directly from the
sealed HDF5 row stream. Export reports reuse the CSV parser's row buffer.
Both update the significant, tested, up and down counts as they read and
retain at most twice the requested `--top` per table before trimming.
Ranks still use adjusted p-value, then gene ID, with stable input order for
exact ties. The render reservation charges separately for ranking and for
gene labels and Markdown. The disk allowance and source verification stay
the same.

Paired debug builds on macOS ARM64 read the same sealed project and TSV and
CSV exports for each 12-sample synthetic cohort. Each case ran three times,
with `--alpha 0.9999` to exercise ranking across most genes. Project cases
used both `--top 10` and `--top 5000`.

| Transcripts | Project peak RSS, `--top 10` | Project reservation, `--top 10` | TSV peak RSS | CSV peak RSS |
| ---: | ---: | ---: | ---: | ---: |
| 8,000 | 34.1 → 33.1 MiB | 146.2 → 140.2 MiB | 19.5 → 17.8 MiB | 19.5 → 17.9 MiB |
| 48,000 | 39.5 → 33.1 MiB | 188.5 → 152.9 MiB | 24.7 → 17.8 MiB | 24.8 → 17.8 MiB |
| 192,000 | 58.3 → 33.1 MiB | 340.9 → 198.6 MiB | 43.2 → 17.8 MiB | 43.3 → 17.9 MiB |

The largest cohort reported 47,958 tested and 47,863 significant genes.
With `--top 5000`, its median project peak fell from 58.3 to 33.9 MiB and
its reservation from 340.9 to 199.8 MiB. All 36 pairs produced byte-identical
Markdown. In all 18 updated project runs, each phase reserved more than the
whole-process RSS peak. The maximum reservation was 4.24–6.00 times peak
RSS. The sampler caught rendering in every run. The inspection reservation
was verified against the whole-process peak because inspection finished
between samples.
[Raw measurements and Markdown digests](../../bench/baselines/2026-11-25-streaming-report-memory.json)

Formatting, strict workspace Clippy, and 20 focused tests passed, including
the public yeast pipeline and exact output identity. The portable report
fixture covers filtered values and a ranking tie that crosses a trim of the
retained rows. The change added 74 Rust lines.

## Retained shared views

`bench/calibrate.py --retained debug` measures preview, migration, and
verification for 1, 32, and 384 sealed correlation generations. The probe
records both inspection and execution claims and checks the digest of each
project payload and its shared copy. All nine before-and-after cases matched
their payload digests.

The migration reads typed seals and registries one generation at a time.
Its working allowance uses eight times the padded JSON size plus the existing
fixed and view-buffer costs. The planner and the shared-store guard use the
same formula, and document byte limits still govern decoding. The plan
fingerprint, report size measurement, and CLI output no longer allocate full
encoded JSON buffers.

| 384-generation operation | Reserved before | Reserved after | Peak after | Reserved / peak |
|---|---:|---:|---:|---:|
| Preview | 446.3 MiB | 160.0 MiB | 29.2 MiB | 5.49× |
| Apply | 446.3 MiB | 160.0 MiB | 29.8 MiB | 5.36× |
| Verify existing views | 520.0 MiB | 178.4 MiB | 30.7 MiB | 5.81× |

All nine cases meet the 8× bound. The 35 focused tests cover metadata limits,
admission cancellation, sealed history, shared ownership, and exact pipeline
output identity. [Before measurements](../../bench/baselines/2026-11-23-retained-memory-before.json),
[after measurements](../../bench/baselines/2026-11-23-retained-memory-after.json).

### Keep resident memory covered while writing the migration report

A probe of 32 generations found 97 RSS samples above the reservation after
migration released its CPU slot. Preview held 0.59 MiB while the process
reached 24.75 MiB. The report allowance now includes the fixed process cost
and its size-dependent JSON allowance.

`--retained debug` now checks inspection, active execution, and report
writing separately. It uses the reservation's CPU count to distinguish
execution from report writing and captures brief phases at release through
the explicit storage log. All 27 phase and nine whole-process checks passed
across 1, 32, and 384 generations. The 32-generation preview report held
64.66 MiB against 30.41 MiB peak RSS. Report reservations covered 2.05–2.51×
measured peak RSS, and all nine payload-set digests matched the previous
baseline. Strict Clippy, 22 focused Rust tests and two benchmark tests
passed after the change. The opt-in archive lookup probe also passed all
seven cases.
[Integrated and retained-view verification](../../bench/baselines/2026-11-26-integrated-retained-validation.json)

## Correlation edge annotation

`bench/calibrate.py --annotations debug` measures the annotation planner and
native writer over prepared sparse edges in an isolated process. It compares
the larger of the inspection and execution allowances to peak RSS. The
probe includes 2,000 to 96,000 annotation rows and 50,000 to 400,000 edges.
The widest symbols are outside the edge set so the largest case exercises
the resident annotation map without increasing the size of the sidecar.

The estimate now charges three times the decoded annotation size for
retained strings and their allocation slack. It keeps separate allowances
for hash table growth, record buffers, and the HDF5 writer. The decoder and
writer reuse their current CSV row buffers.

| Genes | Edges | Wide symbol bytes | Reserved before | Reserved after | Peak after | Reserved / peak |
|---:|---:|---:|---:|---:|---:|---:|
| 2,000 | 50,000 | 16 | 73.8 MiB | 73.4 MiB | 15.7 MiB | 4.67× |
| 20,000 | 400,000 | 32 | 91.2 MiB | 85.7 MiB | 20.5 MiB | 4.17× |
| 96,000 | 400,000 | 160 | 255.6 MiB | 171.0 MiB | 50.9 MiB | 3.36× |
| 96,000 | 50,000 | 480 | 487.0 MiB | 257.2 MiB | 72.9 MiB | 3.53× |

Each pair of fixtures produced byte-identical HDF5 sidecars and the same
disk allowance. The contention fixture keeps the wide reference labels
separate from the correlation input matrix so it reaches annotation admission.
All 13 focused tests passed, including output identity, along with formatting
and strict Clippy. [Raw debug measurements](../../bench/baselines/2026-11-23-correlation-annotation-calibration.json)

### Gene selection

Build `rnaa-bench` and the `selection_scale` example, then run
`python3 bench/calibrate.py --selection debug`. The harness generates
sealed native matrices, measures inspection in its own process, and checks
the process peak of inspection plus writing against the execution estimate.
The six debug runs span 4,096 to 65,536 genes and 32 to 128 samples. Peak RSS
was 13.4–28.3 MiB, and reservations were 4.10–5.34 times peak RSS.

With native HDF5 sizing, the three output reservations went from 5.29 to
2.15 MiB, 333.69 to 10.46 MiB, and 1,333.75 to 37.50 MiB. Actual output sizes
were 0.14, 8.15, and 20.26 MiB. All three HDF5 output digests matched.
Forty-five focused tests passed, including exact pipeline output identity,
along with formatting and strict Clippy for the affected packages.
[Paired calibration runs](../../bench/baselines/2026-11-23-gene-selection-calibration.json)

### Residual adjustment

Build `rnaa-bench` and the `adjustment_scale` example, then run
`python3 bench/calibrate.py --adjustment debug`. The probe builds the nuisance
design in a separate process and measures inspection and execution against
that prepared design. Execution measures inspection plus projection and
writing. The CLI adds its own frozen-request reload allowance.

The 2,048-sample fixture with 128 coefficients exposed a 279.1 MiB claim
against a peak of 26.8 MiB, or 10.43 times the peak. The revised thin
decomposition allowance uses 177.1 MiB and the probe peaked at 26.4 MiB,
or 6.71 times. All six debug cases fit at 3.75–6.71 times peak RSS.
Every before-and-after matrix and model JSON digest matched.
Twenty-two focused tests passed, including exact scientific output identity,
along with formatting and strict Clippy. The concurrent unit run had one
adjustment wait timeout. That fixture passed in isolation and in the serial
unit batch.
[Paired calibration runs](../../bench/baselines/2026-11-23-correlation-adjustment-calibration.json)

### Correlation metadata and model preparation

`python3 bench/calibrate.py --corr-metadata debug` runs fresh CLI correlation
with 64 genes and 24–192 samples. The fixtures apply a 4–32 coefficient
batch model and retain non-model notes of up to 4,096 bytes per field.
The probe requires actual metadata, model planning, and model preparation
claims in the pool. It records them individually and compares the highest
simultaneous claim with the whole command's peak RSS.

Metadata preparation used four times the table estimate, which already
includes the simultaneous decoded tables, plus allowances for registered
identities, catalog data, and matrix inspection. Charging the table estimate
once reduced the largest reservation from 1,035.6 MiB to 443.2 MiB at a
67.8 MiB peak. Ratios fell from 4.78–15.27× to 4.03–6.54×, putting all four
fixtures within the 8× ceiling. The fitted design, adjusted matrix, edges,
and pooled metadata digests matched on every fixture.
All four focused tests passed, including exact macOS pipeline output identity.
[Paired calibration runs](../../bench/baselines/2026-11-23-correlation-metadata-calibration.json)

### Shared DE and correlation reuse

The shared-analysis probe records peak RSS and simultaneous claims in fresh
consumer projects. The reservations include source discovery, verification,
copy and final publication. Each run checks the producer generation recorded
by the consumer, the scientific request digest, and the native HDF5 digests.

The copy estimate charges the sealed documents it decodes. The output cap
still bounds the streamed writes. Final publication already budgets process
memory in its catalog allowance, so the frozen request contributes just its
decoded data. Inspection and disk limits stay as before.

| Samples | DE peak reservation before / after (MiB) | Correlation peak reservation before / after (MiB) |
| ---: | ---: | ---: |
| 12 | 265.8 / 208.1 | 299.3 / 190.7 |
| 48 | 343.2 / 294.7 | 339.2 / 248.4 |
| 96 | 446.1 / 410.0 | 392.2 / 298.9 |

The six revised APFS debug runs fit at 3.67–7.38× RSS. The largest DE case
previously reached 8.08×. All six requests and 26 native HDF5 payloads matched.
The revised paired runs selected the newer shared generation from the first
consumer, which adds retained source metadata to the comparison. Two quick
harness runs with fresh stores also passed and selected the original producer.
The final-publication fixtures hold the pool down to the inspection allowance
to exercise the actual wait. The annotation workflow checks dense publication
without assuming which phase has the larger estimate. All 134 focused tests,
formatting and strict Clippy passed.

The shared-analysis harness now also checks dense correlation and residualized
top-k correlation with module enrichment. Each consumer verifies the original
producer, scientific request, and HDF5 and module table digests. The harness
records discovery, inspection, copy, and publication reservations on fresh
12-, 48-, and 96-sample cohorts.

The first expanded calibration found a reservation of 382.1 MiB for shared
DE publication at 96 samples, 8.32× peak RSS. DE finalizes its manifest during
fitting or shared copy. Final publication authenticates that file with the
rest of the payload inventory and charges for the documents it decodes and
writes. The maximum reservation fell to 280.1 MiB, or 6.14× peak RSS. At 12 and
48 samples it fell from 198.4 to 179.4 MiB and from 277.1 to 222.6 MiB.

All 12 revised macOS ARM64 debug cases passed at 3.67–6.16× peak RSS. All 12
requests and 71 scientific payload digests matched across both runs. Strict
CLI Clippy and 17 targeted publication and workflow tests passed after the
estimate change, including exact scientific output replay.
[Expanded calibration and DE comparison](../../bench/baselines/2026-11-24-shared-network-reuse-calibration.json)
[Shared analysis measurements](../../bench/baselines/2026-11-24-shared-analysis-memory-calibration.json)

### Measure the shared-result copy and release handoff

The shared quantification and analysis probes now sample source inspection,
validation, copying and publication separately. Each sample uses the combined
claims active at that instant. Source inspection samples cover its active CPU
phase. The source allowance also covers the process while validation, copying,
or publication owns its own working reservation.

Quantification and DE released the source while their completed copy claims
were still live. Those claims did not include the fixed process allowance.
Quantification, DE and correlation now release the copy claim before they
suspend the source for publication. Source verification and teardown retain
their existing allowance.

Across the three quantification histories, the old copy phase had 96
samples where RSS exceeded the live claim. The revised copies had zero.
All 18 scientific requests, abundance digests, and run summaries with
their start times removed matched across builds. Each consumer also
matched its producer's complete run summary byte for byte.

The 12-, 48-, and 96-sample DE copies had 5, 6, and 5 samples above their
live claims before the change and zero afterward. All 60 analysis phase
checks, 24 analysis process checks, and 12 quantification phase checks
passed. The analysis trials reproduced all 12 scientific requests and 71
scientific file digests. Formatting, strict CLI Clippy, 22 focused Rust
tests including exact pipeline replay, and two benchmark driver tests passed.
[Shared reuse phase measurements](../../bench/baselines/2026-11-26-shared-reuse-phase-calibration.json)

### Charge the process once during shared analysis validation

The source reservation stays live throughout shared DE and correlation
validation and covers the fixed 64 MiB process allowance. Validation requests
one CPU and the size-dependent HDF5 reader allowance in the same admission
transaction.

`bench/calibrate.py --shared-analysis debug` measured the 12-, 48-, and
96-sample cohorts on macOS ARM64. After accounting for the source claim, the
working allowance fell by exactly 64 MiB in each of the 12 DE, top-k, dense,
and module cases. Three source claims also differed by 128 bytes between
runs. The combined inspection claims were 1.53–2.84× measured peak RSS, with
zero observations above the live reservations. At 96 samples, shared DE
inspection went from 182.1 to 118.1 MiB against a 41.7 MiB peak.

All 60 phase and 24 whole-process checks passed. The fresh and shared runs
matched all 12 previous scientific requests and 71 scientific file digests.
Formatting, strict Clippy for both affected crates, and 17 focused tests
passed, including exact pipeline replay and shared-result failure recovery.
[Shared inspection measurements](../../bench/baselines/2026-11-26-shared-inspection-allowance.json)

### Read the external quantification index once per cohort

Benchmark setup and the shared analysis test fixture now prepare the reference
transcript map once per cohort. Each external declaration still checks its
abundance table and verifies the reference witness before writing the manifest.
The single-sample entry point uses the same declaration code. A same-size
index change between samples rejects the next declaration and leaves the
earlier manifest intact.

One paired macOS ARM64 debug run of `rnaa-bench setup` used `matrix-48`, a
four-thread pool, 8,192 MiB of memory and 64 MiB of disk headroom. Total setup
fell from 39.40 to 31.89 seconds. Summed declaration time fell from 10.37 to
3.65 seconds. All 48 canonical declaration requests and input checksums
matched. The revised fixture also reproduced the earlier DE and top-k
correlation requests and all nine scientific file digests.
Formatting, strict Clippy for the three affected crates, and 22 focused
tests passed, including the index-change regression and exact pipeline replay.
[Cohort setup measurements](../../bench/baselines/2026-11-26-external-quantification-cohort-setup.json)

### Verify shared requests with fewer allocations

Shared reuse reads the descriptor fields needed for verification and compares
input witnesses one at a time. The descriptor and manifest share one
canonical request check when their request JSON matches. Different input
orderings still go through canonical digest verification. Request hashing
streams the canonical JSON into SHA-256 through a bounded buffer.

Three alternating pairs for each synthetic design produced identical hashes.
On Apple M5, median peak process RSS fell from 42.2 to 30.1 MiB for
4,096 samples and from 76.7 to 54.5 MiB for 8,192 samples, both with 128
coefficients. Median wall time was 0.260 to 0.257 s and 0.516 to 0.509 s,
respectively. The probe includes the original design and input identities
in its process peak. All 36 focused tests, formatting and strict workspace
Clippy passed.

All 12 paired shared-analysis checks passed at 1.59–3.76× peak RSS.
All 12 request digests and 69 scientific output digests matched. Whole
workflow RSS varied across the small fixtures.
[Paired request and shared-analysis measurements](../../bench/baselines/2026-11-25-shared-request-hashing.json)

### Measure publication separately from analysis execution

The shared-analysis probe now samples RSS during both fresh and reused
publication. It checks the observed peak against the simultaneous claims
recorded in the pool. This covers DE, dense and top-k correlation, and
residualized correlation with module enrichment at 12, 48, and 96 samples.

Fresh correlation and cross-project copies carry the SHA-256 digests of the
network, module tables, and both producer manifests into publication. The
inventory checks those digests. Final publication decodes the main manifest
to bind the current request, and verifies the finalized module manifest as
bytes. It no longer reserves memory to decode the module manifest.

Twelve paired macOS debug runs covered private, fresh shared, and reused
publication. The builds matched all 12 scientific requests and 117 native
matrix, network, and module table digests. The module cases reduced the
publication allowance by 0.74–0.98 MiB. All revised correlation publication
claims fit at 1.52–4.73 times sampled RSS. The network-only claims were
effectively unchanged.

The expanded probe initially passed 35 of 36 cases. Fresh 96-sample DE
publication reached 266.9 MiB against a 162.2 MiB claim after fitting. Fresh
DE now observes the process RSS before releasing the fitting allowance. Both
publication claims include the excess above the fixed 64 MiB process allowance.
The shared-copy path continues to use the existing allowance for the copy.

The first corrected fresh DE fit admitted 345.8 MiB for publication and
reproduced the request and all five HDF5 digests. A fresh fit repeated with
one retained generation measured 262.1 MiB against 393.1 MiB and reproduced
the same digests. The pool recorded a 261.0 MiB inspection claim on the repeat.
The RSS sampler missed that short inspection. All 12 cases in the quick
shared-analysis probe passed on the corrected build.

Formatting, strict workspace Clippy, correlation and module tests,
publication tests, and the exact macOS pipeline replay passed.
[Paired measurements and corrected DE fit](../../bench/baselines/2026-11-25-analysis-publication-receipts.json)

### Account for retained memory after dense correlation

`--corr-publication` measures final publication separately from network
computation. It runs four external native matrices against the `matrix-ci`
project reference, verifies both registered HDF5 digests, and reports the
command's HDF5 hashing counter along with the publication reservation.

At 1,536 genes and 8,192 samples, the allocator held 146.8 MiB during
publication against an 80.4 MiB claim. Fresh correlation now uses the same
resident-memory calculation as DE and reference preparation. The existing
inspection and publication requests include process RSS above their fixed
process allowance. The revised publication measurements on macOS ARM64 were

| Genes × samples | Prior claim / peak (MiB) | Revised claim / peak (MiB) |
| --- | ---: | ---: |
| 128 × 128 | 80.4 / 47.5 | 80.2 / 48.0 |
| 256 × 2,048 | 80.4 / 52.4 | 80.2 / 53.1 |
| 768 × 4,096 | 80.4 / 69.6 | 85.6 / 70.1 |
| 1,536 × 8,192 | 80.4 / 146.8 | 162.0 / 147.2 |

Unadjusted correlation request preparation reuses the qualified matrix
digest from input capture. Each APFS comparison saved one full input hash
pass, including 100,928,150 bytes in the largest case. All four scientific
requests and eight matrix digests matched. The new claims were 1.10–1.67
times peak publication RSS.

Formatting, strict workspace Clippy, and 133 focused tests passed, including
the exact pipeline replay and rejection of same-size source changes.
[Paired publication and hashing measurements](../../bench/baselines/2026-11-25-correlation-publication-rss.json)

### Shared source catalog sizing

Complete source admission measures the requested generation's inventory,
artifact registry, request and JSON outputs. It includes the current selection
and all direct dependency records, plus the largest producer seal read during
dependency verification. Discovery and resumption repeat the same bounded
measurement. Archive and FASTQ generations can still consult pruning receipts.

The shared-quantification probe used six paired `micro-ci` libraries and
0, 192, or 384 unrelated synthetic producer requests, each with a 16 KiB
note. Peak simultaneous reservations were 169.8, 563.2, and 956.5 MiB before
the change and 151.6 MiB at all three sizes after it. The revised runs peaked
at 45.0–45.3 MiB and met the 8× ceiling at 3.35–3.37×. Each of the six
requests and abundance files matched across builds at every size. Run-info
files copied their own producer's bytes in each run. The paired replay
matched all six decoded run-info documents after omitting the start time.

All six DE and correlation cases at 12, 48, and 96 samples also met the
memory bound at 3.34–6.83× peak RSS. The 96-sample claims were 382.2 MiB for
DE and 295.9 MiB for correlation. The six requests and 26 HDF5 payloads
matched the preceding calibration.

The correlation contention test now exercises a 256 MiB pool directly.
A storage regression inserts a large unrelated request while a proof is
suspended and verifies that the existing reservation can resume it. All
48 focused tests passed, including exact scientific identity, pruning and
shared-publication recovery. Formatting and strict Clippy passed.
[Shared source sizing measurements](../../bench/baselines/2026-11-24-shared-source-catalog-sizing.json)

### Catalog sizing for publication

Publication plans read known catalog column lengths directly. The seven
publication tables retain the same field lists, row overhead, and run
filters. A schema test checks that the declared lists cover every column.
Cohort and publication sizing borrow one catalog connection. Publication,
retained-view migration, and shared-result sizing use the same cached scalar
query builder. Owned publication keeps its job checks between table scans.

Three isolated before/after pairs on APFS used `micro-ci` quantification
and `matrix-ci` DE. Median statement starts fell from 2,396 to 2,270 for
quantification and from 883 to 868 for DE. Median prepares fell from 1,641
to 1,390 and from 595 to 571, respectively. Median wall times were 2.164 and
2.165 seconds for quantification and 1.010 and 0.964 seconds for DE. All
scientific requests, six abundance files and five DE files matched. DE
publication reservations matched exactly. Quantification reservations
differed by at most 384 memory bytes and 192 disk bytes.
[Publication sizing measurements](../../bench/baselines/2026-11-24-publication-catalog-sizing.json)

The batch adds 81 Rust lines, including the explicit column lists and
their schema check. All 133 selected tests passed, including exact scientific
output identity, and formatting and strict Clippy passed.

### Batch publication catalog size queries

One SQLite statement reads the seven publication table totals. A second
reads the eligibility decision and shared-view document totals. The
run-specific filters and per-column sizes carry through both queries.
Publication checks ownership between those reads and before each producer
history scan. The history statements use the connection's statement cache.

Three interleaved debug pairs per workflow on Apple M5 and APFS produced the
same scientific request digests, twelve trimmed FASTQs, six abundance HDF5
files, and five DE HDF5 files. DE's publication allowance matched exactly.
Preprocessing and quantification allowances differed by at most 903,424
bytes of memory and 451,712 bytes of disk in the paired trials.

| Workflow | Median SQLite starts before → after | Median prepares before → after | Median wall time before → after |
| --- | ---: | ---: | ---: |
| `micro-ci` strict preprocessing and quantification | 4,443 → 4,210 | 2,021 → 1,867 | 7.790 → 7.745 s |
| `matrix-ci` differential expression | 580 → 556 | 304 → 290 | 0.653 → 0.647 s |

All 161 focused storage tests and 32 CLI integration tests passed, including
exact replay of all 45 scientific tables. Formatting and strict Clippy passed.
[Paired catalog measurements](../../bench/baselines/2026-12-01-publication-catalog-batching-macos-arm64.json)

### Preprocessing publication with inactive runs

Native preprocessing uses the same run-scoped metadata plan as count
publication. The plan sizes the selected run, its QC and registrations,
and the catalog evidence needed across runs. The change adds two production
Rust lines.

The `--preprocess-publication` probe runs strict fasterp and quantification
on one paired library with 4,000 fragments. It records simultaneous pool
claims, whole-command peak RSS, QC, and the request and output digests. Each
inactive run has a 32 KiB metadata field.

| Inactive runs | Preprocessing publication before / after (MiB) | Revised overall reservation / peak RSS |
| ---: | ---: | ---: |
| 0 | 155.1 / 155.2 | 1.72× |
| 64 | 419.1 / 155.2 | 1.69× |
| 256 | 1,211.0 / 155.3 | 1.59× |

At 256 inactive runs the full command previously reserved 9.59× its peak
RSS. The revised command also completed in a 512 MiB pool, reserving
200.8 MiB overall. Both request digests, both trimmed mates, the abundance
file, and QC results matched across all seven measured runs.
[Calibration measurements](../../bench/baselines/2026-11-24-preprocessing-publication-calibration.json)

All 67 selected tests passed, covering source revalidation, publication waits,
retained inputs, shared views, and exact macOS scientific output. Formatting
and strict Clippy passed.

### Size preprocessing publication from the actual source

Registered FASTQs use the run-scoped publication allowance for source
verification. Archive-derived inputs contribute the working bytes requested
by their already-admitted extraction witness. Extraction and downstream
readers share one metadata planner for selected sources and exact reuse
candidates. The change removed 18 Rust lines.

| Input | Preprocessing publication, before → after |
| --- | ---: |
| Registered local FASTQ, 0–256 inactive runs | 155.3 → 82.3–82.4 MiB |
| Shared, downloaded paired FASTQ, one lane | 157.1 → 83.3 MiB |
| Shared, downloaded paired FASTQ, eight lanes | 172.6 → 94.9 MiB |

All six paired macOS debug cases reproduced their requests, QC results,
trimmed FASTQs, and abundance files. The two managed cases verified the
shared payloads against their local catalog digests. Their updated sampled
publication peaks were 44.0 and 51.8 MiB, respectively. The maximum
whole-command reservations were 1.48–1.61 times peak RSS across the six
cases. Quantification determined the maximum reservation at the default
cache size.

With a 144 MiB resource pool and a 1 MiB match cache, the original build
refused preprocessing publication. The updated build completed both stages
with a maximum combined claim of 117.0 MiB and a peak RSS of 59.0 MiB. It
reproduced the scientific requests and payload digests from the unrestricted
fixture. The publication sampler observed 43.7 MiB peak RSS under an
82.4 MiB claim.
[Raw measurements and digests](../../bench/baselines/2026-11-25-preprocessing-source-publication.json)

Formatting, strict workspace Clippy, and 198 focused tests passed, including
SRA extraction and reuse, pooled publication waits, retention, and exact
scientific output identity.

### Publish counts using the producer's input witnesses

The quantification producer passes forward the input witnesses it wrote into
its manifest. Publication authenticates all three output digests and builds
the seal's lineage from those witnesses and the selected index. Historical
reconciliation also retains only the parsed witnesses it needs. The memory
plan uses the manifest length to cover retained input and request data, and
charges view memory for shared publication.

Paired macOS debug runs used 120 fragments per lane, one thread and a 1 MiB
match cache. All five pairs reproduced the scientific request, abundance
digest, lineage and run statistics after removing the start time. The
`lineage --verify` check authenticated the selected generation in each case.

| Publication case | Combined reservation, before → after | Updated publication peak RSS |
| --- | ---: | ---: |
| One local lane | 178.1 → 173.9 MiB | 55.2 MiB |
| 16 local lanes | 190.2 → 178.1 MiB | 57.4 MiB |
| 64 local lanes | 228.9 → 191.5 MiB | 59.3 MiB |
| 64 lanes into shared storage | 229.1 → 191.8 MiB | 59.3 MiB |
| Cross-project reuse of 64 lanes | 237.9 → 186.0 MiB | 41.1 MiB |

The updated publication reservations were 3.10–4.52 times sampled peak RSS.
In a 128 MiB pool the original build refused final publication for 64 local
lanes. The updated build published and verified the same result as the
unrestricted run. The maximum combined reservation was 117.3 MiB, and
publication used a 94.8 MiB reservation against 58.7 MiB sampled peak RSS.
[Raw measurements and digests](../../bench/baselines/2026-11-25-quantification-publication-witnesses.json)

Formatting, strict workspace Clippy, and 114 focused tests passed. They
include manifest replacement before and after producer verification,
historical reuse, shared copies, input retention and exact scientific output.

### Strict export of external matrices

Strict correlation export reserves header inspection before opening an
external matrix. The write reservation covers the admitted sample labels,
samplesheet shape, filtered metadata, and bounded model expansion. It
includes the native HDF5 parser when needed. The preview and write plans
compare external matrix and samplesheet witnesses across the admission wait.
The external matrix body is authenticated by a streaming read.

Three interleaved debug comparisons per format and size on APFS used
12-sample cohorts, residual adjustment, and 100 selected correlation genes.
The fixtures varied the external matrix size while keeping the output small.

| External input | Old reservation | Revised reservation | Revised peak RSS |
| --- | ---: | ---: | ---: |
| TSV, 12,000 rows | 324.0 MiB | 203.1 MiB | 46.5 MiB |
| TSV, 60,000 rows | 830.3 MiB | 203.1 MiB | 46.5 MiB |
| HDF5, 60,000 rows | 479.9 MiB | 203.5 MiB | 46.4 MiB |

All three revised cases met the limit at 4.37–4.39× peak RSS. The largest
TSV's median command time fell from 1.097 to 0.823 seconds. All exported
file digests and current-request proofs matched their paired controls.
The `--survey` calibration now exercises strict external TSV and HDF5
exports alongside the existing combined export and survey cases.

All 98 focused tests passed, including scientific output identity and a
256 MiB CLI regression that detects a same-size change in the matrix body.
Formatting and strict Clippy passed for the affected packages. The batch
added 175 Rust lines, including the CLI regression.
[External export measurements](../../bench/baselines/2026-11-24-external-export-calibration.json)

### Long-read preprocessing memory

The native fasterp report records summary counts. Preprocessing now sizes
the report and manifest from fixed metadata and input witnesses. It keeps the
separate allocation bound for the per-position quality arrays retained by the
engine and its batch merger.

The `--preprocess-long debug` calibration measured isolated preprocessing of
paired gzip reads. Each scaled fixture reproduced both trimmed file digests,
the request digest, and the QC report outside its execution observations.
Every run opened one decoder per mate.

| Bases per mate | Threads | Reservation before / after | Revised peak RSS |
| ---: | ---: | ---: | ---: |
| 32,768 | 1 | 1,172.0 / 148.0 MiB | 35.0 MiB |
| 32,768 | 2 | 1,222.3 / 198.3 MiB | 58.1 MiB |
| 131,072 | 1 | 4,373.0 / 277.0 MiB | 69.5 MiB |
| 131,072 | 2 | 4,561.5 / 465.5 MiB | 196.0 MiB |
| 262,144 | 2 | 8,980.8 / 788.8 MiB | 360.2 MiB |

All five revised reservations were between 2.19 and 4.22 times peak RSS.
The paired 131,072-base and 262,144-base cases also completed under 512 MiB
and 1 GiB limits, respectively. The baseline refused both limits. All four
ordinary `micro-ci` quantification and preprocessing controls still met the
memory bound. Formatting, strict workspace Clippy, and 36 focused tests
passed, including exact scientific output identity.
[Memory claims and output digests](../../bench/baselines/2026-11-24-long-read-preprocessing-calibration.json)

### Active-size inspection before download

WalkDir's eight-handle cap collected unread directory entries into memory
as it descended. The inspection retains directory iterators up to the
existing depth limit, with at most 66 open directory handles. The reservation
is now 64 MiB, including the process baseline and bounded traversal buffers.

`bench/calibrate.py --download-storage debug` creates inventories of
32, 6,144 and 61,440 file paths and sets the active-size limit below their
logical usage. It checks the exact logical count, typed refusal, and
absence of transfer admission. Before and after measurements on APFS
recorded identical usage by category.

| File paths | macOS peak before | macOS peak after | Ubuntu ARM64 peak after |
| ---: | ---: | ---: | ---: |
| 32 | 32.1 MiB | 31.9 MiB | 40.1 MiB |
| 6,144 | 34.4 MiB | 32.2 MiB | 40.5 MiB |
| 61,440 | 53.8 MiB | 32.3 MiB | 41.5 MiB |

The previous 16 MiB claim fell below peak RSS on all three macOS cases.
All six revised APFS and ext4 measurements met the memory criterion at
1.54–2.01 times peak RSS. Four loopback download controls also passed with
verified payloads. Formatting, strict workspace Clippy, two Python runner
tests, and 15 focused macOS tests passed, including scientific output
identity. Six active-size integration tests passed on Ubuntu ARM64.
[Active-size calibration](../../bench/baselines/2026-11-24-download-active-storage-calibration.json)

### Archive descriptor lookup

Archive discovery dispatches to a typed parser for versioned responses or
bare error arrays. The parser skips unknown JSON fields and requires exactly
one run. It evaluates each location as it reads the array and retains the
lexically first eligible public URL. Size, digest, status and eligibility
checks still apply.

`bench/calibrate.py --archive-lookup` runs the admitted lookup against
seven synthetic loopback responses up to 1,032,221 bytes. It records the
largest claim in the disposable resource pool and checks the exact source
descriptor and release of the claim. Three alternating debug trials per
build confirmed the ordinary response and the two largest responses.

| Response | Median macOS peak before | Median macOS peak after | Median wall before / after |
| --- | ---: | ---: | ---: |
| One location | 19.9 MiB | 19.5 MiB | 0.119 / 0.131 s |
| 500,000 ignored numbers | 39.0 MiB | 21.9 MiB | 0.133 / 0.123 s |
| 86,001 locations | 56.3 MiB | 21.5 MiB | 0.282 / 0.116 s |

All seven revised fixtures met the 8× bound against the 64.1 MiB claim on
macOS and local Ubuntu ARM64. Ubuntu measured 27.2–34.8 MiB peaks for the
isolated resolver process. Formatting, strict workspace Clippy, 27 resolver
tests on each platform, and both macOS scientific identity tests passed.
The change added 59 Rust lines, including the calibration entry point.
[Lookup measurements](../../bench/baselines/2026-11-24-archive-lookup-calibration.json)

### Charge the fixed process cost once during index loading

The loader and mapper use the same fixed process allowance at different
times. Cold loading adds the retained FASTQ inventory to the loader's
estimate and reserves the larger of that estimate or the resident index and
mapping estimate. The variable graph, loader scratch, and thread allowances
remain in the calculation. The execution manifest includes the inventory
in `index_loading_bytes`.

The probe prepared references at 2 GiB and lowered the pool before launching
a fresh quantification process. SQLite recorded the initial index and run
bundle and changes to the working reservations. All revised successful
commands met the 8× memory criterion against the whole command's peak RSS.

| Fixture with 1 MiB configured cache | Initial bundle before / after | Revised peak RSS |
| --- | ---: | ---: |
| `micro-ci`, one thread | 178.0 / 131.2 MiB | 65.0 MiB |
| `micro-ci`, four threads, automatic strand | 209.9 / 209.9 MiB | 100.6 MiB |
| One `micro` library and its full reference, one thread | 239.6 / 186.7 MiB | 68.6 MiB |

With the default configured cache, the six-library `micro-ci` fixture
completed at 144, 160, 176 and 192 MiB on macOS. The earlier build only
completed at 192 MiB among those limits. Both refused 128 MiB before opening
a FASTQ decoder. All successes decoded each FASTQ once, wrote zero decoded
scratch bytes, and matched the scientific request and independently hashed
abundance outputs for the same fixture and strand policy. Local Ubuntu ARM64
also completed the 144 MiB case. Its cold bundle was 139.2 MiB and peak RSS
was 78.8 MiB. All six requests and abundance digests matched macOS.

Formatting, strict workspace Clippy, and both exact scientific replay tests
passed on macOS. The 36 targeted quantification tests passed on macOS and
local Ubuntu ARM64. The batch added eight Rust lines.
[Cold index measurements](../../bench/baselines/2026-11-24-quant-cold-index-admission.json)

### Size preprocessing for native summary metadata

Native fasterp emits summary counts. The fixed metadata allowance for its
report and the RNAA manifest fell from 8 MiB to 1 MiB. The allowance still
scales with the serialized input witnesses, and both writes enforce the
shared byte cap. With equivalent batch settings, five matched controls
reserved 28 MiB less memory and 7 MiB less disk for metadata.

The revised build processed 16 short pairs at 81 MiB and 3,000 pairs with a
late 65,536-base first mate at 85 MiB. The earlier build refused both limits.
Each successful comparison opened each FASTQ once and matched its roomy
control's scientific request, QC report, and compressed and decoded
trimmed-read digests. The report and manifest together occupied at most
5,881 bytes in the measured fixtures.

The standard calibration records the largest live pool reservation, including
changes during streaming, and checks the measured metadata against its cap.
All five long-read cases passed at 3.16–3.97 times peak RSS. Formatting,
strict workspace Clippy, and 40 focused tests passed, including exact
scientific replay. The Rust line count stayed at 143,742.
[Preprocessing summary measurements](../../bench/baselines/2026-11-24-preprocessing-summary-admission.json)

### Bound mapping memory by reference annotations

Index inspection counts annotation blocks with at least 128 targets. The
engine's annotation-pair cache needs two distinct eligible blocks. The
reservation uses the number of possible pairs, the per-result size, and
the number of mapper workers, with room for the engine's slot tables and
entries being replaced.

The unstranded counting path combines annotations by intersection and
applies a fixed on-list filter. With few annotation blocks, the number of
nonempty combinations bounds the number of retained equivalence classes.
Positional, shade, and D-list indexes keep the transcript-subset bound.

The paired fixtures each processed 6,000 fragments on macOS ARM64. For one
annotation shared by 200 targets, peak admitted memory fell from 378.9 to
117.9 MiB. For eight annotations across 320 targets, including four blocks
eligible for the pair cache, it fell from 342.3 to 132.4 MiB with one
thread and from 402.0 to 192.4 MiB with four threads. The revised
single-thread runs completed in 120 and 136 MiB pools, respectively. The
earlier build refused both limits before decoding.

Each successful trial decoded each FASTQ once and matched its roomy
control's scientific request, reference index, abundance and run
statistics after removing the execution timestamp. All four standard
`micro-ci` memory calibration cases passed. Formatting, strict workspace
Clippy, and 65 focused tests passed, including exact scientific replay.
This batch added 77 Rust lines including tests.
[Annotation admission measurements](../../bench/baselines/2026-11-24-quant-annotation-admission.json)

### Count observed fragments when reclaiming preprocessing memory

The streaming preprocessing reservation tracks the number of fragments
whose records have been admitted. If a speculative growth request cannot
fit, the estimate uses the actual prefix count to bound the record tables.
Normalized input bytes still bound the live batch payload, and the wire
envelope still bounds each partial record before it reaches the engine.

A five-fragment fixture with a 1,000,000-byte description on both mates of
the second fragment completed at 101 MiB with two decoder opens, down from
six in the earlier build. Two independent trials reproduced the result.
Across six matched pairs at 101–256 MiB, the QC and both compressed and
decoded trimmed-read digests matched. Both builds wrote zero decoded scratch
bytes. The five standard long-read calibration cases passed at 3.18–3.96
times peak RSS.

### Share calibration command setup

The calibration runner shares profile arguments and binary path selection
across its 24 modes. It uses the same mode precedence when several flags
are supplied. A before-and-after comparison exercised 120 simulated
invocations, including passing and failing bounds, help text, invalid
arguments, and the default probes. Selected commands, reports, and exit
statuses matched.

Six real debug probes passed the memory bounds on macOS ARM64. The
`micro-ci` quantification and preprocessing probes reserved 1.61 to 3.91
times peak RSS. Gene-selection inspection and execution on 4,096 genes
and 32 samples reserved 4.75 and 4.18 times peak RSS, respectively. The
runner lost 61 Python lines.

### Concurrent quantification and preprocessing

The scheduler calibration measures process peak RSS against the sum of
simultaneous resource claims. It counts mapping and preprocessing claims
at each pool mutation, so even short overlaps appear in the report.

The macOS ARM64 debug sweep used six paired libraries at each scale,
fixed one thread per run, and reserved a 1 GiB pool. All eight cases fit
the calibration bounds.

| Fragments per library | Workflow | One-worker claim / peak (MiB) | Four-worker claim / peak (MiB) |
| ---: | --- | ---: | ---: |
| 20,000 | Quantification | 187.2 / 115.9 | 614.2 / 312.5 |
| 20,000 | Preprocessing and quantification | 187.2 / 120.2 | 496.6 / 279.3 |
| 200,000 | Quantification | 242.7 / 128.0 | 687.4 / 326.7 |
| 200,000 | Preprocessing and quantification | 242.7 / 134.7 | 552.1 / 355.7 |

Quantification reached four concurrent mapping claims. The combined
workflow reached three claims for each engine at separate peaks and
recorded periods with both engines admitted. Each comparison reproduced
the scientific request and abundance digests. The two preprocessing
comparisons also matched the SHA-256 of both trimmed mates and the QC
report for all six libraries. Each FASTQ decoded once per stage, and
decoded scratch bytes stayed at zero.
[Measurements](../../bench/baselines/2026-11-24-concurrent-ingest-memory.json)

Strict workspace Clippy and 69 focused tests passed on macOS ARM64,
including the sparse paired regression and exact scientific replay. The
batch added 75 Rust lines including tests. The production function audit
found none over 120 lines.
[Observed fragment admission measurements](../../bench/baselines/2026-11-24-preprocess-observed-fragments.json)

### Bound preprocessing batches by each mate's observed bytes

The preprocessing estimate caps each mate's batch allocation by its observed
normalized bytes when reclaiming speculative memory. The group allowance
still limits total decoded volume, and startup chooses its batch geometry
from the group allowance. This reduces the charge for the mate with short
records when a late series of long descriptions drives memory growth.

At 92 MiB, 8- and 32-pair fixtures with 950,000-byte late R1 descriptions
opened two decoders instead of six. The 32-pair fixture with 775,000-byte
late R1 descriptions completed at 88 MiB, where the earlier build refused.
Each improvement reproduced in a second trial. Across 36 paired capacity
checks, the revised build completed at every limit that had succeeded in
the earlier build. Successful runs matched the 128 MiB control's request,
QC report, and compressed and decoded FASTQ digests.

All five standard long-read calibration cases passed at 3.16–3.98 times
peak RSS. Formatting, strict workspace Clippy, and 62 focused tests passed,
including exact scientific replay. The batch added 62 Rust lines including
the regression fixture extensions.
[Per-mate volume measurements](../../bench/baselines/2026-11-24-preprocessing-mate-volume.json)

### Cap preprocessing record storage across all batches

Preprocessing bounds the initial fragment count by the smaller mate's
decoded-byte limit. The live record allowance covers each observed or
possible fragment once per mate across all batches. The check for an
impossible prefix includes the records already passed to the engine.

On macOS ARM64, 114 paired debug trials compared 5, 8, 32, 64, and 300
fragments with late R1 descriptions of 970,000, 950,000, 775,000, 256,000,
and 14,000 bytes respectively. R1 was gzip and R2 used either gzip or
plain FASTQ. The tested budgets spanned 81–100 MiB. Both builds succeeded
on the same 96 cases with two decoder opens and matched the QC and
compressed FASTQ digests. Seventeen successful cases reserved less memory,
76 reserved the same, and three reserved more after choosing a different
streaming envelope. The largest reduction was 3.76 MiB and the largest
increase was 3.78 MiB.

Formatting, strict workspace Clippy, and 86 focused tests passed, including
exact pipeline output identity. The record-bookkeeping regression passed
on a focused rerun. The 131,072-base paired calibration passed at 3.93
times peak RSS.

### Size normalization request preparation by live allocations

Cold normalization and DE requests charge the live metadata tables, model
construction, input witnesses, and contrast allocations. The private request
file retains its separate encoding limit. The stage checks for local history
once. On a first run, it can skip the historical lookup and its separate
request hash. Projects with local history retain the earlier preparation
allowance for decoding manifests and descriptors.

`bench/calibrate.py --de-request debug` measures the preparation phase on APFS
with synthetic 384-transcript cohorts. Sample sheets include unused notes of
up to 8 KiB per sample. Each RSS sample is taken while the same reservation
is held before and after the read.

| Samples × coefficients | Before | After | Measured peak RSS | After / peak |
| ---: | ---: | ---: | ---: | ---: |
| 48 × 9 | 103.1 MiB | 69.7 MiB | 40.0 MiB | 1.74 |
| 256 × 33 | 298.2 MiB | 123.3 MiB | 45.3 MiB | 2.72 |
| 512 × 25 | 529.7 MiB | 242.7 MiB | 54.7 MiB | 4.44 |
| 1,024 × 25 | 971.2 MiB | 419.7 MiB | 69.4 MiB | 6.05 |

All four scientific requests and 16 independently hashed matrix files matched
across both builds. Two exploratory 512-sample fits with 49 and 65
coefficients failed later in the rsdeseq2 0.6.1 Cox–Reid determinant check.
The rsdeseq2 0.6.2 refresh reproduced both failures, and a full-rank diagonal
test isolated raw determinant overflow and underflow in the engine.
See [the Cox–Reid reproducer](../../docs/adr/0002-upstream-requests.md#rsdeseq2).
The successful comparisons qualify the preparation phase at the sizes shown.
The 38 targeted Rust tests, two benchmark driver tests, formatting, and
strict workspace Clippy passed.
[Paired request preparation measurements](../../bench/baselines/2026-11-25-normalization-request-memory.json)

### Size streamed analysis publication separately

Normalization, DE, and correlation publication reserve the decoded frozen
request once. The descriptor is written through a bounded stream. Its
additional allowance covers encoded catalog buffers under the existing
document and disk limits. Catalog encoding builds one canonical request
tree and reuses its parameters for the persisted document. The catalog
compares the stored request directly from its row.

`bench/calibrate.py --de-publication debug` samples resident memory while
the publication claim is held on the four scaled normalization fixtures.
It also checks the numerical outputs against their artifact registrations
and records the scientific request, policy, and exact catalog JSON hashes.

| Samples × coefficients | Before | After | Measured peak RSS | After / peak |
| ---: | ---: | ---: | ---: | ---: |
| 48 × 9 | 112.9 MiB | 91.5 MiB | 53.7 MiB | 1.70 |
| 256 × 33 | 281.9 MiB | 162.7 MiB | 57.9 MiB | 2.81 |
| 512 × 25 | 477.8 MiB | 246.3 MiB | 71.0 MiB | 3.47 |
| 1,024 × 25 | 894.0 MiB | 433.6 MiB | 99.0 MiB | 4.38 |

All four request and policy hashes, exact catalog encodings, and 16
independently verified output digests matched across the paired builds.
All 12 quick shared-analysis checks passed. The 768-gene, 4,096-sample dense
correlation case reserved 83.7 MiB against 69.7 MiB peak RSS.
Formatting, strict workspace Clippy, 28 focused Rust tests and two Python
benchmark tests passed.
[Paired publication and catalog measurements](../../bench/baselines/2026-11-25-normalization-publication-memory.json)

On native Ubuntu ARM64 with rsdeseq2 0.6.2, all four publication reservations
fit at 1.67–4.53× peak RSS. All request and matrix digests matched macOS.
[Linux publication measurements](../../bench/baselines/2026-11-25-rsdeseq2-0.6.2-linux-arm64.json)

### Verify the current worktree on native Ubuntu ARM64

The 25 November worktree ran on Ubuntu 24.04.5 with Linux 6.8,
glibc 2.39, ext4 and Rust 1.100.0. The guest matched all 1,511
files in the host snapshot before and after verification.
Formatting and strict workspace Clippy passed.

The workspace suite passed 1,118 tests across 22 groups. These
included the 23 scientific reference tests and both exact output
identity tests. The suite skipped the opt-in SRA archive lookup
calibration. All 21 packaging tests passed.

At 224 MiB with two CPU and two mapper threads, the `micro-ci`
counter gate opened 12 decoders for 12 FASTQ inputs, hashed
8,479,566 FASTQ bytes, and recorded zero index digest bytes and
zero decoded scratch writes. All six abundance files matched the
macOS SHA-256 digests.
[Source snapshot and test results](../../bench/baselines/2026-11-25-linux-current-worktree.json)

The follow-up local Ubuntu ARM64 check verified 1,072 build and fixture
files against the updated worktree. All 101 focused tests passed, covering
shared-store ownership, copy and migration recovery, quantification and
preprocessing admission, and exact CLI output identity. Formatting and
strict storage Clippy passed. Hosted Linux CI remains unverified.
[Retained-view and admission checks](../../bench/baselines/2026-11-25-retained-view-owner-handoff.json)

The next local Ubuntu ARM64 check verified all 1,074 build and fixture
files before and after running the tests. Formatting and strict Clippy for
storage and ingest passed. The 87 selected tests covered binding receipt
verification, committed and unpublished cleanup recovery, extraction,
guarded subprocesses and exact scientific output identity.

### Calibrate correlation metadata and model preparation by phase

`bench/calibrate.py --corr-metadata-phase debug` samples resident memory while
each of three actual claims is held. The new synthetic cohorts contain 64
genes, 192 to 1,024 samples, and eight 4 KiB notes per sample. Each probe
verifies the fitted design, adjusted matrix, edge table, and pooled metadata
against the sealed digests.

Metadata preparation charges encoded values, replicated column names,
per-cell storage and numeric expansion separately. Matrix inspection carries
the fixed process allowance once. Model preparation carries the bounded
decoded inputs and native model expansion separately.

| Phase | 192 samples | 512 samples | 1,024 samples |
| --- | ---: | ---: | ---: |
| Metadata preparation | 449.8 → 165.7 MiB | 864.0 → 319.7 MiB | 1,526.6 → 566.1 MiB |
| Model planning | 164.0 → 103.9 MiB | 328.9 → 168.6 MiB | 592.8 → 272.2 MiB |
| Model preparation | 355.9 → 196.0 MiB | 728.4 → 303.5 MiB | 1,327.3 → 478.1 MiB |

Five of the nine original macOS ARM64 estimates exceeded eight times
measured RSS. All revised estimates met the bound at 2.24–7.19×, with
three identical scientific requests and 12 identical payload digests. The
1,024-sample case also completed under a 768 MiB pool and matched the
unrestricted result. The earlier build refused the same pool limit.

Normalization uses the same table allowance. Its four paired request probes
passed at 1.76–3.06× RSS. The 1,024-sample estimate fell from 419.7 to
210.6 MiB against 68.8 MiB of measured RSS. All four request, policy and
catalog encodings and 16 matrix digests matched.

Formatting, strict workspace Clippy, 17 focused Rust tests, and two Python
benchmark tests passed. The contention fixture uses a larger notes column to
force admitted metadata preparation and leaves enough room for the initial
scan before it exercises wait, cancellation and source-change checks. The
batch added seven Rust lines, including the fixture changes.
[Paired phase measurements](../../bench/baselines/2026-11-25-correlation-preparation-phases.json)

### Verify the preparation estimates on native Ubuntu ARM64

The native Ubuntu 24.04.5 ARM64 run on ext4 passed all nine correlation
measurements at 2.04–6.81× resident memory and all four normalization
measurements at 1.61–3.11×. The 1,024-sample claims were 566.2 MiB for
correlation metadata, 478.2 MiB for correlation model preparation, and
204.1 MiB for normalization request preparation. All seven scientific
requests and all 16 normalization matrices matched macOS.

The first workspace run found 36 failures in the shared CLI fixture. It
built references in the parallel test process, whose unrelated allocations
counted toward the publication RSS estimate. The fixture now builds through
`rnaa refs prepare` in its own process and reads the selected index from the
catalog. External abundance declarations take the index path they validate.
The benchmark setup also reads the index selected by its reference command.
This batch removed 22 Rust lines.

The revised snapshot passed formatting, strict workspace Clippy, and 1,118
workspace tests, including 23 scientific reference tests and both output
identity checks. One opt-in calibration test was skipped. All 1,535 source
files matched between the host and guest before and after verification.

The 512- and 1,024-sample edge file digests differ across macOS and Linux.
All 640 gene pairs and coefficients in each export match. Two raw p-values
per cohort differ by one floating-point step, with a maximum absolute
difference of 6.94 × 10⁻¹⁸. Four adjusted p-values at 512 samples also
vary by one step, at most 1.11 × 10⁻¹⁶. The subsequent portable probability
and residualization changes matched all six wider edge exports across
macOS ARM64, native Ubuntu ARM64 and Rosetta-translated Ubuntu x64.
[Portable residualization replay](WP0.md#use-portable-residualization-in-correlation)
[Linux calibration and output evidence](../../bench/baselines/2026-11-25-analysis-preparation-linux-arm64.json)

### Verify the accumulated worktree on macOS and Ubuntu

Formatting and strict workspace Clippy passed on macOS ARM64 and Ubuntu
24.04.5 ARM64. The all-feature workspace suites passed 1,121 tests on macOS
and 1,119 on Ubuntu. Both runs include all 23 scientific reference tests,
both exact output identity tests, and the public yeast read workflow. One
opt-in calibration was skipped per platform. All 21 packaging tests passed
with Ubuntu's Python 3.12. The system Python on macOS was 3.9 and lacked
`tomllib`.

The same 1,922 source and fixture hashes matched on the host and guest
before and after qualification. Rebuilding the Ubuntu tests refreshed
fixture paths that Cargo had cached from an earlier source directory. Two
extraction cases now use the isolated test runner so unrelated test forks
cannot delay their lock release. The publication capacity test gives its
event-driven release more time under load and the separate test still
exercises the two-second shared wait budget.

The `micro-ci` quantification and DE counter gates passed on both systems.
Quantification decoded each input once, hashed 8,479,566 FASTQ bytes, and
wrote zero bytes of decoded scratch. DE made zero private HDF5 copies and
stayed within the time-based ownership polling budget. All six abundance
digests matched across both systems and the earlier baseline. The locked
versions are `rsdeseq2 0.6.2` and `fasterp 0.4.0` with the RNAA patch.
[Workspace verification](../../bench/baselines/2026-11-25-workspace-qualification.json)

### Calibrate concurrent ingest under tighter pool limits

Thirty-two paired-build macOS ARM64 debug trials ran all six `micro-ci`
libraries with preprocessing and quantification. Each mate decoded once
per stage, for 24 opens per run and zero bytes of decoded
scratch. Requests, abundance files, trimmed FASTQs and QC reports matched
across the before-and-after builds and the pool limits at each thread
count. The highest simultaneous reservation covered measured peak RSS in
all trials, at 1.30–2.74 times peak.

| Pool | Four workers × one thread | Two workers × two threads |
| ---: | --- | --- |
| 1,024 MiB | Both stages overlapped in 4/4 trials | Both stages overlapped in 4/4 trials |
| 384 MiB | Both stages overlapped in 4/4 trials | Both stages overlapped in 4/4 trials |
| 320 MiB | Both stages overlapped in 2/4 trials | The stages ran separately |
| 256 MiB | The stages ran separately | The stages ran separately |

`bench/calibrate.py --quant-concurrent debug --quant-concurrent-mb 320 --quick`
runs the reusable pool check at a selected capacity. It records the
overlap the scheduler achieved and checks the exact outputs, decoder counts
and memory bounds.
[Paired-build measurements](../../bench/baselines/2026-11-25-tight-ingest-cohorts.json)

### Account for resident memory during download resume scans

The download worker now includes 32 MiB of resident process overhead in
the existing 16 MiB prefix-scan allowance. Fixed-size buffers authenticate
saved prefixes of every length.

On macOS ARM64 with APFS, two debug builds each resumed three opaque
archives from a verified halfway checkpoint in a new command. The probe
observed the exact HTTP range and validator, a failed attempt followed by
a successful one, the published archive digest, and cleanup of the saved
transfer.

| Archive | Saved prefix | Peak scan RSS before → after | Scan allowance before → after |
| ---: | ---: | ---: | ---: |
| 16 MiB | 8 MiB | 31.23 → 31.11 MiB | 16 → 48 MiB |
| 48 MiB | 24 MiB | 31.20 → 31.11 MiB | 16 → 48 MiB |
| 128 MiB | 64 MiB | 31.20 → 31.16 MiB | 16 → 48 MiB |

The revised reservation was 1.54× peak RSS in all three cases. Prefix
and published archive digests matched across builds. Each resumed command
hashed about one archive's worth of bytes. Four fresh download controls
also met the process-wide memory bound. Formatting, strict workspace
Clippy, and 53 focused tests passed, including process-kill and range
recovery and exact scientific output replay.
[Resume scan measurements](../../bench/baselines/2026-11-25-resume-prefix-memory.json)

### Account for resident memory during download verification

The worker computes the encoded receipt limit once for verification and
receipt writing. Verification includes a 32 MiB allowance for the process
and retained HTTP allocations, plus the existing workspace bound derived
from the receipt limit. This raises the measured claims from about 32 to
48 MiB.

The new probe samples the verification phase during fresh paired FASTQ
downloads and during offline reuse of complete archive caches. It creates
those caches by refusing publication in a 64 MiB pool, closes the origin,
then raises the pool capacity and checks that publication reuses the
verified bytes and cleans up the cache.

| APFS fixture | Peak verification RSS before → after | Revised allowance / peak |
| --- | ---: | ---: |
| 8 paired lanes | 36.52 → 36.64 MiB | 1.31× |
| 16 paired lanes | 36.56 → 36.78 MiB | 1.31× |
| 32 paired lanes | 36.77 → 36.91 MiB | 1.30× |
| 16 MiB cached archive | 30.94 → 30.97 MiB | 1.55× |
| 48 MiB cached archive | 31.17 → 30.88 MiB | 1.56× |
| 128 MiB cached archive | 30.95 → 30.88 MiB | 1.56× |

All six debug cases met the revised bound. All 115 payload digests matched
across builds. Publisher MD5 covered each payload once, and each FASTQ
decoded once. The resume control and four fresh download controls also
met their memory bounds. Formatting, strict workspace Clippy, and 53
focused tests passed, including exact scientific output replay.
[Verification measurements](../../bench/baselines/2026-11-25-download-verification-memory.json)

### Size publication for wide downloads

Transfer receipts use the typed HTTP reservation record during cache
validation and manifest creation. The fixed JSON structure reduces the
pretty-print expansion allowance while preserving the recorded transfer
fields. Final download publication decodes its inventory and catalog
records. It checks the completed manifest by streaming its digest, so
the plan prices that document separately and keeps the full JSON and disk
limits.

| APFS fixture | Original allowance | Typed receipts | Revised allowance | Revised peak RSS |
| --- | ---: | ---: | ---: | ---: |
| 32 paired lanes, shared store | 227.5 MiB | 209.0 MiB | 94.3 MiB | 36.1 MiB |
| 128 paired lanes, project-local | 717.1 MiB | 596.5 MiB | 146.6 MiB | 40.7 MiB |
| 256 paired lanes, project-local | 1,369.9 MiB | 1,117.5 MiB | 228.9 MiB | 45.6 MiB |

All three revised reservations fit at 2.61–5.02× sampled peak RSS on the
macOS ARM64 debug build. The three builds matched all 832 payload digests.
The shared case committed every owner and kept independent read-only files.
Each command decoded every FASTQ once.

The project-local 256-lane case also completed in a 256 MiB pool. It
reserved 228.8 MiB, reached 45.4 MiB sampled RSS, and matched all 512 file
digests from the unrestricted run. Both verification calibration controls
passed, including offline publication from the archive cache.

Formatting, strict workspace Clippy and 65 focused tests passed. The
capacity-refusal test compacted a valid completed receipt before retrying.
The retry reused the cached FASTQ without another GET and reproduced the
receipted transfer data in the final manifest.
[Wide download measurements](../../bench/baselines/2026-11-25-wide-download-publication.json)

### Scope download publication to the current run

The final download reservation sizes the target run, its metadata and
project settings, plus the current download and extraction registrations
that the commit may retire. It also covers the directly registered raw
paths that a first download can replace. The new generation's inventory
and request have their existing publication allowances. Unrelated
requests and unselected history are outside these reads.

Replacing a published archive reserved 73.8 MiB against 38.9 MiB sampled
RSS at each tested history size. The previous build reserved 74.8 MiB
with no extra request, 202.7 MiB with a 1 MiB request, and 586.7 MiB
with a 4 MiB request. The revised CLI used 310 SQLite statements in each
case, down from 367–368. The 4 MiB case also published in a 128 MiB pool
at 38.7 MiB peak RSS. All trials verified the prior and current archive
digests, the selected artifact, and the exact unrelated request.

The shared 32-lane paired FASTQ run reserved 94.3 MiB against 38.7 MiB
peak RSS and verified all 64 file digests. Seventy-five focused storage,
ingest, and CLI tests passed, including registry replacement when direct
FASTQ downloads supersede extraction.
[Download publication history measurements](../../bench/baselines/2026-11-25-download-publication-history.json)

### Check memory during each download phase

The loopback probe now samples prefix scanning, transfer, verification, and
publication against their active reservations. Release readings cover brief
checks for saved prefixes. Publication sampling follows CPU ownership so the
retained metadata claim between work phases is outside that interval. The
active-size probe now samples the scan itself. Each probe fails if any
reading exceeds the combined live claim.

All 72 macOS ARM64 debug checks passed. The 62 phase checks fit at
1.27–4.35× peak RSS, including 128 MiB resumed and cached archives,
256 paired lanes, and a 61,440-path storage scan. The fixtures verified
payload digests, shared ownership, resumed HTTP ranges and retained history.
[Download phase measurements](../../bench/baselines/2026-11-26-download-phase-calibration.json)

### Size project reports from the run table they print

Project reports read run identity, sample accession, state, and the
displayed QC values in one bounded catalog query. The estimate uses
those same fields and accounts for the escaped Markdown buffer.
Selected analysis and quantification evidence retains its existing
inspection allowance.

Three alternating debug pairs per project on macOS ARM64 produced
byte-identical Markdown. The wide fixtures stored 24 and 32 MiB of
run notes and included missing QC, passing QC, and long escaped gate
reasons. The analysis control included sealed DE and correlation results.

| Project | Reserved before | Reserved after | Peak RSS after |
|---|---:|---:|---:|
| Empty | 64.5 MiB | 64.1 MiB | 21.6 MiB |
| Native DE and correlation | 141.3 MiB | 140.1 MiB | 33.1 MiB |
| 384 wide runs | 3,166.0 MiB | 65.6 MiB | 23.3 MiB |
| 1,024 wide runs | 4,303.0 MiB | 74.0 MiB | 24.6 MiB |

In all 12 comparisons both revised claims covered the whole-process
peak. The renderer reserved 2.83–4.25 times sampled RSS. Inspection
finished between samples, so its coverage uses the whole-process peak.
The 1,024-run report completed in a 128 MiB pool with the same Markdown.
The repeatable `bench/calibrate.py --report debug` probe passed all seven
cases, including both wide catalogs in 128 MiB pools. Its reservations
were 2.83–4.66 times process peak RSS.
Formatting, strict workspace Clippy, and 25 focused tests passed,
including the exact scientific output replay. The batch added 70 Rust
lines.
[Report row measurements](../../bench/baselines/2026-11-25-report-run-row-memory.json)

### Measure project report inspection and rendering separately

`bench/calibrate.py --report debug` samples RSS while each reservation is
active and records RSS at its release. The release reading captures the
inspection even when the catalog sampler misses it. Project reports honor an
explicit `--log-file` and create only its parent directory for logging.

On macOS ARM64, all 14 phase and seven whole-process checks passed. The
seven reports matched their previous normalized Markdown digests. Inspection
claims were 2.33–2.73× sampled RSS and rendering claims were 2.25–3.97×.
The 48-sample report reserved 79.0 MiB for inspection against a 28.9 MiB
peak, and 153.6 MiB for rendering against a 38.8 MiB peak. Each phase
reported one release observation, and no sample exceeded a live claim.

The shared reference probe uses the same release parser. It passed all 24
phase and four whole-process checks for the 20,000- and 80,000-transcript
cases, with matching local and shared requests and payload digests. Strict
Clippy, eight focused Rust tests including exact pipeline replay, and two
benchmark driver tests passed.
[Report phase evidence](../../bench/baselines/2026-11-26-report-phases.json)

### Charge the process once in project report rendering

The report metadata plan already covers the running process. Rendering adds
the per-file allowances for native table reads, decoded manifests and Markdown.
The extra 64 MiB allowance for projects with sealed analysis heads has been
removed.

All seven debug fixtures rendered in a 128 MiB pool on macOS ARM64. The four
analysis cases previously reserved 140.9–153.6 MiB for rendering. They now
reserve 76.9–89.6 MiB against measured peaks of 38.3–38.7 MiB. The per-file
allowance also varied by 200 bytes for one fixture. All 14 phase checks and
seven whole-process checks passed, and all seven normalized Markdown digests
matched. The largest fixture completed on retry after an initial setup failure.

The CLI regression rendered sealed DE, correlation and module results
in the same 128 MiB pool and reproduced the unrestricted Markdown byte
for byte. Strict Clippy, 19 focused Rust tests including exact pipeline
replay, and two benchmark driver tests passed.
[Paired report measurements](../../bench/baselines/2026-11-26-report-render-admission.json)

### Measure export and survey reservations separately

The scaled matrix, sparse edge, and survey probes record RSS samples while
the exact inspection or write reservation is active. The sampler checks
the reservation on both sides of each reading. Each command also retains
its OS-reported process peak. The probe checks the two catalog claims
against the admission event, verifies every published file's size and
SHA-256, and requires the resource pool to be empty at exit.

In the initial macOS ARM64 run, 25 cases passed all 50 phase checks and all 25
whole-process checks. Reservations were 1.86–5.05 times their measured
peaks. The cases included TSV and CSV for up to one million sparse edges,
combined exports and surveys for 12, 48, and 96 samples, and strict export
of external TSV and HDF5 matrices. The 527 MiB AnnData source used a
65.7 MiB inspection claim at 35.3 MiB sampled RSS and a 2.27 GiB write
claim at 567.0 MiB sampled RSS.

The full matrix run followed after removing 104 stale Cargo incremental
directories, freeing 6.70 GiB. The large TSV writer held a 41.92 GiB disk
claim plus 1 GiB headroom for its primary and annotated outputs. The
calibration harness now removes each verified export before starting the
next format. A focused control verified that cleanup preserves the source
and refuses paths outside the calibration project.

All six matrix cases passed with the full `--export-large debug` command.
The large TSV and CSV write claims were both 138.1 MiB, with measured
peaks of 31.8 and 38.3 MiB. The large AnnData run reproduced the prior
source and output digests. The combined record now has 54 passing phase
checks and 27 passing whole-process checks. The existing whole-process
export path and all three correlation metadata-phase controls also passed.
[Export and survey phase measurements](../../bench/baselines/2026-11-25-export-phase-memory.json)

### Size sparse-edge export from the native chunk index

Sparse-edge inspection and streaming share the reader's file-size and
filter-width bounds on index entries. The reservation includes the bounded
metadata budget, cache and decode buffers, and space for the temporary index
vectors. Write admission also covers the longest decoded record.

All six TSV and CSV cases ran in a 128 MiB pool and reproduced their source
and output digests. The 50,000-row write claim fell from 129.8 to 97.9 MiB.
The one-million-row claim fell from 129.9 to 121.8 MiB, with a peak RSS of
37.2 MiB in TSV and 36.9 MiB in CSV. The previous binary refused both
one-million-row exports in the same pool and left no generation or resource
claim. All 12 phase checks and six process-level checks passed. Formatting,
strict workspace Clippy, and 50 focused tests passed, including the exact
scientific replay and the external-matrix change during write admission.
The five quick combined export, survey, and strict-export cases also passed
all phase and process checks and reproduced the scientific output digests.
[Sparse export admission measurements](../../bench/baselines/2026-11-25-sparse-export-admission.json)

### Measure mapping and publication reservations separately

`--quant-phase debug` exercises the one-worker quantification command at one
and eight mapping threads on `micro-ci`, `micro` and `reads-large`. It records
the combined claim while mapping, publication inspection, or publication
is active. The combined claim includes the index and captures its cold
loading budget when mapping holds a reservation. It checks every accepted
RSS sample against the claim held at that time. On macOS, the sampler reads
RSS directly. A control matched all 24 readings against `ps`.

All 18 phase checks and six process checks passed. The phase reservations
were 1.33–3.84 times sampled peak RSS. The 200,000-fragment `micro` case at
eight threads reserved 222.5 MiB during publication inspection at 167.4 MiB
peak RSS. Every command opened each mate once and wrote zero decoded scratch
bytes. Each abundance file matched its manifest. The earlier per-process
probe and the quick sparse-edge export probe also passed.

Scientific requests matched across thread counts for all three fixtures.
The abundance files matched for `micro-ci`. For `micro` and `reads-large`,
they differed between one and eight threads. An exact export comparison of
`micro` sample `SYN0001` reproduced the file digests and measured a maximum
difference of 0.010924 estimated counts across 1,063 changed transcripts.
Kallistors' parallel fragment sampling collected 30,000 observations in
that case, while serial sampling collected 10,000. The mapper processed
200,000 pairs and reported 199,999 pseudoaligned and 134,627 unique pairs
at both thread counts. The required ordered sampling API is recorded in
the [upstream requests](../../docs/adr/0002-upstream-requests.md#kallistors).
[Quantification phase measurements](../../bench/baselines/2026-11-25-quant-mapping-publication-phases.json)

### Check the cold index reservation before mapping starts

`--quant-phase` now checks the first index load separately from mapping.
The optional calibration trace reads RSS before the mapper allocates its
state and before the index claim shrinks to the resident allowance. It
records the combined index and run reservations held at that point.

The OS high-water mark through loading bounds the loader's peak from above
because it includes earlier startup. RSS at the end of loading bounds it
from below. The probe checks that the admission covers the high-water mark
and is at most eight times the lower bound. It requires exactly one cold
load in each one-worker run. `--quant-phase debug --quant-auto --quick`
exercises the positional index and automatic strand inference as well.

All eight cold loads passed on macOS ARM64. The conservative bounds put
the reservations at 3.98–7.34 times the measured peak. All 40 phase checks
and eight whole-command checks passed, with one decoder open per FASTQ and
zero decoded scratch writes. The six counting cases matched all 28
abundance digests from the November 25 phase report at the same settings.
Scientific request digests differed from that earlier worktree. Four
fresh controls with the trace disabled matched all 24 current scientific
requests and abundance files exactly. Formatting, strict Clippy, 22
focused Rust tests including exact pipeline replay, and two benchmark
driver tests passed.
[Cold index phase measurements](../../bench/baselines/2026-11-26-quant-cold-index-phase.json)

### Release equivalence classes once abundance fitting prepares its work

RNAA passes its equivalence-class lists and counts to kallistors by value.
Both public fitting entry points call the same implementation. The owned
entry point frees the input lists after producing the solver's working
arrays. RNAA uses the input once and publishes the fitted vectors directly.

The isolated macOS ARM64 probe used 32,768 transcripts and a fixed fragment
histogram. Every digest of counts, TPM and effective lengths matched between
the borrowing and owning entry points. An allocator counter measured peak
live requested heap. A separate run measured process RSS twice per mode.

| Classes | Threads | Peak heap before | Peak heap after | Median RSS before | Median RSS after |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 131,072 | 8 | 84.5 MiB | 73.0 MiB | 100.6 MiB | 97.3 MiB |
| 524,288 | 1 | 331.9 MiB | 285.9 MiB | 329.4 MiB | 317.6 MiB |
| 524,288 | 8 | 332.0 MiB | 286.0 MiB | 346.6 MiB | 358.7 MiB |

Process RSS varied across the large threaded trials. The heap result
measures the allocations held live by the fitter. RNAA retains the mapping
reservation because the mapper and fitting preparation can still use that
memory. The `micro-ci` phase checks passed at one and eight threads, and all
12 library runs matched the former build's request and abundance digests.
Formatting, strict workspace Clippy and 57 focused tests passed. The
external quantification declaration test reported a lost job lease in the
first batch and passed both in isolation and on the batch rerun.
[Fitting memory and output measurements](../../bench/baselines/2026-11-26-quant-owned-em-memory.json)

### Account for resident memory during FASTQ capture

Cold FASTQ capture includes the 64 MiB process allowance and a per-lane
inventory term. A warm quantification scan pins the resident index while
sharing its process allowance. When the index has no active mapper,
the scan also accounts for resident pages from preceding work. Capacity
waits release the index pin before trying idle eviction.

`--preprocess-phase debug` samples four active preprocessing phases on
32- and 64-lane fixtures with up to 256 inactive catalog runs. The sampler
checks each RSS reading against the combined reservation held at that
instant. Publication inspection uses its active CPU reservation as the
phase boundary. For adaptive quantification scans the result records the
highest sampled claim and the maximum claim recorded by the pool.

The earlier capture claims were 17.1–18.1 MiB. All sampled captures exceeded
the claim, peaking at 48.2 MiB. Revised capture claims were 65.1–66.1 MiB,
with sampled peaks of 37.8–48.4 MiB. All 16 preprocessing phase checks and
four process checks passed. The one- and eight-thread `micro-ci` controls
passed all eight quantification phase checks, including input scanning.
The eight-thread scan held up to 139.1 MiB at a sampled peak of 123.0 MiB.
Request, abundance and trimmed FASTQ digests and QC results matched across
each paired case. Every file opened one decoder per consuming stage, and
no decoded scratch was written.

Formatting, strict ingest and CLI Clippy, 28 focused Rust tests and two
benchmark driver tests passed. Coverage included warm index retention, cold
scan admission after eviction, and the exact scientific output replay.
[FASTQ capture and phase measurements](../../bench/baselines/2026-11-26-fastq-capture-memory.json)

After an automatic reference rebuild, the scheduler passes the process RSS
measured before worker dispatch into the index group. Cold scans cover the
resident excess over the 64 MiB startup allowance plus 16 MiB for scan
headroom. Warm scans still share the index reservation.

On the 4,000-gene, two-library fixture, the previous cold scan reached
115.9 MiB against a 64.0 MiB live claim. Revised cold scans each held
146.3 MiB against 116.1–116.5 MiB RSS at release. All 12 phase checks and
both command checks passed, with zero RSS readings above their live
claims. The pool confirmed two concurrent mapping workers in the parallel
case. Both variants matched the original requests and abundance files and
opened one decoder per mate. Strict Clippy and 16 focused Rust tests passed.
[Reference-to-quantification scan audit](../../bench/baselines/2026-11-26-reference-quantification-scan-audit.json)

### Carry reference-repair memory into preprocessing

When quantification first repairs a reference, its scheduler passes the
same retained process allowance to preprocessing and cold quantification.
Preprocessing includes it in capture, engine sizing and final publication.
The generation returns the publication CPU and work memory before releasing
the retained control allowance.

The paired two-library replay passed all ten active phase checks. Samples
above their live claims fell from 4,003 to zero. The preprocessing engine
reserved 150.0 MiB against 123.3 MiB RSS, compared with 85.9 MiB against
123.6 MiB before the fix. The four requests, four decoded trimmed FASTQs
and two abundance files matched. The allowance changes passed 37 focused
Rust tests. The final publication release order passed the replay and
strict Clippy.
[Preprocessing handoff measurements](../../bench/baselines/2026-11-26-reference-preprocessing-handoff.json)

### Size ingest catalog reads to the fields they use

Download, extraction and count recovery read the current run fields they
use. A state check reads one field. Scheduling still validates the active
cohort and its biological sample identities. Analysis can read the full
normalized metadata. Download publication and archive source inspection
budget the selected run row, project settings and payload witnesses.

On macOS ARM64, three paired idle-download trials over 512 runs with
32 MiB of annotations saved 1,030 SQLite statement starts (3,150 to
2,120). A one-run FASTQ download with a 1 MiB annotation succeeded in a
128 MiB pool in all three revised trials. The previous build refused it
at that capacity. Both builds completed at 1,024 MiB with the same FASTQ
and request digests. Scoped catalog tests also verify that a large field
the reader uses still increases its estimate and can exceed its old cap.

The publication calibration covers a 9 MiB archive with 0, 1, 4 and
16 MiB of annotations. Each case reserved 73.64 MiB against a sampled
38.78–39.75 MiB peak. All four preserved the same archive and request
digests and their original annotations.

Formatting, strict Clippy for the affected crates, 103 focused storage,
ingest and CLI tests, and 23 scientific reference tests passed. The CLI
reproduced the exact scientific output fixture. The short publication
calibration also passed on the final lockfile.
[Paired download and publication measurements](../../bench/baselines/2026-11-26-ingest-catalog-projection.json)

### Measure all normalization phases and charge process memory once

Abundance inspection and fitting use one 64 MiB process allowance apiece.
Fitting adds the variable decoder and frozen-request allocations without
counting their process allowances again. Analysis publication inspection
reserves another 16 MiB for the inventory and catalog queries on top of the
resident process allowance.

`bench/calibrate.py --de-phases debug` checks seven phases on the same
normalization run. The sampler reads the pool once per poll and accepts an
RSS observation only while the reservation set remains stable. On macOS
ARM64, all 28 revised measurements met the 8× bound, with ratios from
1.16× to 7.83×.

| Samples | Previous fit claim | Revised fit claim | Revised fit peak RSS |
| ---: | ---: | ---: | ---: |
| 48 | 207.1 MiB | 79.1 MiB | 52.8 MiB |
| 256 | 289.2 MiB | 161.2 MiB | 54.6 MiB |
| 512 | 423.2 MiB | 295.2 MiB | 68.1 MiB |
| 1,024 | 778.9 MiB | 650.9 MiB | 83.1 MiB |

The earlier build exceeded the publication inspection claim at 512 and
1,024 samples. The revised build reserved 84.0 and 95.2 MiB for those
inspections against peaks of 68.4 and 82.3 MiB. All four exact catalog
requests and 16 matrix digests matched. With prebuilt inputs, the
256-sample case published in a 192 MiB pool that the previous build
refused, preserving the unrestricted request and matrix digests.

The quick Wald, likelihood-ratio, ashr refit, and dense correlation
publication controls met their memory bounds. Formatting, strict CLI
Clippy, and all 56 focused tests passed, including the exact scientific
replay and all 23 R and native reference tests.
[Phase and control measurements](../../bench/baselines/2026-11-26-normalization-phase-calibration.json)

### Charge correlation process memory once in each phase

Model preparation combines the matrix inspection allowance with the
incremental catalog working set. Request verification combines the catalog
allowance with the decoded frozen request. Adjustment inspection and
residualization also add only the decoded request to their existing matrix
working sets. Each of these four phase claims drops by 64 MiB.

`bench/calibrate.py --corr-execution-phase debug` samples those four phases
along with network preparation and top-k execution. On macOS ARM64, all 18
revised measurements met the RSS bound at 1.07–4.19× peak, with zero samples
above the active reservation. The 512×128, 1,024×384 and 1,536×768 matrices
reproduced their exact requests and all 12 scientific file digests.

| Genes × samples | Previous residualization claim | Revised residualization claim | Revised peak RSS |
| ---: | ---: | ---: | ---: |
| 512 × 128 | 134.2 MiB | 70.2 MiB | 50.1 MiB |
| 1,024 × 384 | 147.9 MiB | 83.9 MiB | 53.9 MiB |
| 1,536 × 768 | 178.7 MiB | 114.7 MiB | 59.6 MiB |

After fixture setup, the 512×128 case published in a 128 MiB pool where the
previous build refused the request. It reproduced the unrestricted request,
model, adjusted matrix, edges and sample metadata. A separate wide-metadata
control passed all three preparation measurements at 512 samples.
Formatting, strict Clippy for the affected crates, and 62 focused tests
passed, including the exact pipeline replay, correlation recovery and
reuse, and the 23 scientific reference tests.
[Paired phase and tight-pool measurements](../../bench/baselines/2026-11-26-correlation-phase-calibration.json)

### Measure correlation selection and local cache reuse

`bench/calibrate.py --corr-cache debug` measures metadata and model-source
inspection, gene selection inspection and writing, and publication
inspection on fresh custom-matrix runs. It then measures inspection and
verification as each run reuses its own sealed result. The sample sheets
are large enough to exercise admitted cache validation.

All 21 phase checks and six whole-command checks passed on macOS ARM64
for 48-, 192-, and 384-sample cohorts on mincorr 0.4.0. Phase claims fit at 1.15–3.90×
peak RSS. The repeat runs selected the same generations and matched
all three scientific requests and 15 payload digests without starting
network computation or publication. All 15 digests also matched the
previous engine pin on the same fixtures.
[Correlation cache measurements](../../bench/baselines/2026-11-26-correlation-cache-phase-calibration.json)

### Reuse the native reader allowance across export and validation

Export inspection uses the native chunk-index bound when opening an external
HDF5 matrix. External TSV headers are scanned in fixed buffers. Write
admission covers the largest native reader used during validation or
projection, plus the catalog, model and output work. The phases each charge
the catalog's process allowance once.

On macOS ARM64, 13 paired debug cases covered TSV, CSV, AnnData, combined
export, survey, and strict external export. The two normalized matrix
fixtures had 16,384 × 128 and 65,536 × 192 cells. All 26 phase measurements
and 13 whole-process checks met the memory bound at 1.85–3.42× peak RSS.
Stable scientific file digests and strict scientific request proofs matched.
Run-specific provenance copies were verified against each command's source.

| Case | Previous write claim | Revised write claim | Revised write peak RSS |
| --- | ---: | ---: | ---: |
| Normalized TSV, 16,384 × 128 | 130.1 MiB | 121.8 MiB | 37.1 MiB |
| Normalized TSV, 65,536 × 192 | 131.3 MiB | 122.0 MiB | 35.7 MiB |
| Combined export with top-k | 202.8 MiB | 110.6 MiB | 44.7 MiB |
| Strict external TSV, 60,000 × 12 | 203.5 MiB | 102.2 MiB | 45.0 MiB |
| Strict external HDF5, 60,000 × 12 | 203.9 MiB | 131.5 MiB | 44.8 MiB |

The smaller normalized matrix exported in a 128 MiB pool, and strict export
against the 60,000-row native matrix completed in 136 MiB. Both pools had
previously refused their export. The constrained results matched the
unrestricted scientific files. The TSV mutation regression now reaches the
input-change check within its small pool. Formatting, strict Clippy for the
affected crates, and 49 focused tests passed, including exact pipeline replay.
[Paired export and tight-pool measurements](../../bench/baselines/2026-11-26-export-native-admission.json)

### Check current quantification and reference admission

The calibration runner shares project command construction, release tracing,
and live reservation sampling. Four before-and-after comparisons used the
same binaries and fixtures for shared quantification, shared analysis after
reference repair, retained views, and download publication. Forty checks
matched the probe labels, report fields, observed phases, and stable payload
digests. The download fixture assigns a new loopback origin for each run,
and quantification's run-info file records the current start time.

The paired quantification sweep checks all recorded request fields at one
and eight threads and requires the appropriate sampling count in both the
scientific request and execution manifest. Automatic and explicit strand
selection passed all 24 checks. The `micro-ci` libraries each used one decode
per mate, and all abundance digests matched across thread counts. The
reference-repair comparison passed 14 checks with one mapping thread per
worker, identical request and abundance digests, and one and two active
mapping workers respectively.

The local reference fixture covers the five reservations it actually uses.
The `refs.source_verify` reservation covers acquisition of remote inputs
and is measured by the separate cached source probe below. At 320,000
transcripts, the old
release order briefly left about 253 MiB resident under a 202 MiB publication
claim. Local and shared builds both reproduced the gap. Reference, download,
and extraction publication now release work before the retained control
claim, following the same lifetime order as preprocessing. The reference
probe checks the order directly from resource release records.

All 36 reference checks passed at 1.55–3.68 times peak RSS, with zero
uncovered samples. All three scales preserved the requests and five payload
digests across the old and revised builds in both storage layouts. The
320,000-transcript local and shared publication cases held 380.8 and
395.4 MiB against sampled peaks of 239.9 and 254.5 MiB, respectively.
The runner is 13 Python lines shorter after adding the two checks.

Formatting, strict ingest Clippy, and 53 focused Rust tests passed,
including exact replay of all 45 scientific tables. The extraction
authority test initially missed immediate lease reacquisition during a
parallel run. It now uses the existing subprocess isolation for tests
that require immediate release. The 23-test extraction group passed
with four test threads after the change.

### Calibrate cached remote reference verification

`bench/calibrate.py --refs-source` seeds the transfer cache with a synthetic
reference and verifies it through the production acquisition function. The
fixture is prepared outside the measured process. The probe checks the
publisher MD5 and recorded SHA-256 independently, counts exactly one pass
through each digest, and confirms that the result came from the cache.
The isolated process must admit and release exactly `refs.source_verify`.

| Cached fixture | Reservation | Peak phase RSS | Samples under the live claim |
| --- | ---: | ---: | ---: |
| 8 MiB | 64.0 MiB | 13.6 MiB | 128 |
| 32 MiB | 64.0 MiB | 13.6 MiB | 500 |
| 96 MiB | 64.0 MiB | 13.6 MiB | 1,507 |

All six macOS ARM64 debug phase and process checks passed, with zero
uncovered samples. The largest process peak was 13.8 MiB. The two
existing reference source tests, three archive lookup calibration
cases, formatting, and strict ingest Clippy passed. Both executable-path
probes produced valid JSON reports.

### Qualify the 16-library download-to-export workflow

The `reads-cohort` fixture contains 16 paired libraries of 500,000 fragments
each and 2,000 genes. The run verified the pinned fixture, registered one
paired run per sample with publisher MD5 values from a loopback origin, and
used the fixture sample sheet plus the registered `condition B vs A`
contrast. The project had eight CPUs, a 4 GiB pool, 64 MiB disk headroom,
and two threads each for preprocessing and mapping. Both DE and correlation
adjustment used `~ batch + condition`.

| Command | Wall time | Process peak RSS | Largest simultaneous memory claim |
| --- | ---: | ---: | ---: |
| `download --concurrency 4` | 13.869 s | 46.4 MiB | 276.6 MiB |
| `refs prepare` | 3.060 s | 184.5 MiB | 486.5 MiB |
| `quant --preprocess-strict` | 153.479 s | 459.9 MiB | 884.0 MiB |
| `deseq2` | 5.553 s | 55.7 MiB | 95.2 MiB |
| `corr` (Pearson, all genes, top 20) | 7.045 s | 63.8 MiB | 125.0 MiB |
| `export --format tsv --what all --require-current` | 5.689 s | 45.6 MiB | 141.6 MiB |

These are whole-command measurements from one macOS ARM64 debug run on
APFS. All six commands met the memory bound. Each downloaded file matched
its expected digest. Quantification processed all 8,000,000 fragments and
mapped 7,999,842. Download opened 32 FASTQ decoders and the combined
preprocessing and mapping command opened 64. There were zero decoded
FASTQ scratch bytes and zero private HDF5 copies.

The strict export matched both selected scientific requests and all 19
output digests. An independent calculation reproduced DE base means from
the normalized matrix within 5 × 10⁻¹⁶ relative error. All 400 planted genes
had the expected direction, with median log₂ fold changes of 1.995 and
−2.025 for the fourfold increase and decrease groups. Independently
subtracting the balanced condition and batch means reproduced adjustment
within 2.7 × 10⁻¹⁴. Recomputing Pearson from those residuals matched all
40,000 exported coefficients within 9.0 × 10⁻¹⁵ and recovered the full top
20 for each of 16 sampled genes. The full-statistic DE oracle remains the
separate pinned R suite.

DE, correlation, and strict export each hashed 1,145,178,270 FASTQ bytes,
the exact combined size of the raw and trimmed files. The catalog held
persistent digest entries for the download files and the reference bundle.
The follow-up below measures the effect of using those entries during QC
checks and storing the authenticated preprocessing outputs as well.
[Stage counters and verification](../../bench/baselines/2026-12-01-reads-cohort-workflow-macos-arm64.json)

### Reuse sealed FASTQ digests during downstream checks

QC verifies retained raw reads against the recorded preprocessing inputs.
The check can now restore a digest for a witness from the selected download
generation. Preprocessing publication saves authenticated output digests,
and subsequent verification fills missing entries for unchanged files.
The existing cache requires the recorded digest, file identity, read-only
permissions, and qualified timestamps. A missing or invalid entry uses
the normal byte check. This also covers raw reads registered outside the
download workflow and filesystems with coarse timestamps.

The first DE replay on the existing `reads-cohort` project read 569,361,048
trimmed FASTQ bytes to fill the missing cache entries. The nine measured
replays of the revised binary hashed zero FASTQ bytes. Three interleaved pairs
per command used the same project and debug profile on Apple M5 with APFS.

| Warm command | Median before | Median after | FASTQ bytes hashed before → after |
| --- | ---: | ---: | ---: |
| DE | 5.017 s | 0.135 s | 1,145,178,270 → 0 |
| Correlation | 5.071 s | 0.223 s | 1,145,178,270 → 0 |
| Strict export | 5.577 s | 0.701 s | 1,145,178,270 → 0 |

Every trial preserved the selected generation IDs. The strict exports
matched both scientific requests and all 19 output digests. The regression
rewrote a byte in each of the downloaded and trimmed files while preserving
length, reset the original permissions, and checked that QC refused the
changed evidence. Restoring the bytes let verification refill the cache.
Formatting, strict Clippy for storage and the CLI, and 49 focused tests
passed, including exact replay of all 45 scientific tables.
[Paired timings and digests](../../bench/baselines/2026-12-01-reads-cohort-fastq-digest-reuse.json)

### Reuse sealed SRA extraction digests during QC

SRA extraction now saves authenticated FASTQ digests after publication.
QC restores a digest from the selected download or extraction generation
that owns the recorded input path. It reads any file missing a usable
entry and fills the cache after verifying every source. Explicit lineage
verification reads the file contents.

The macOS ARM64 APFS run served the pinned public `SRR10664993` archive
over loopback and used xsra 0.2.29. The extracted reads matched all 430
ENA pairs. Native preprocessing and quantification completed on the
qualification reference. The first QC reevaluation in a fresh process
hashed zero FASTQ bytes. Removing the extraction cache entries made the
next reevaluation hash both mates once, or 444,926 bytes. The following
reevaluation hashed zero bytes. `lineage --group extract --verify` read
all 444,926 bytes. The four checks preserved all selected generations
and the single successful extraction attempt.

The paired CLI regression changed one raw mate without changing its size
and restored its original permissions. QC required preprocessing and
preserved the count and extraction heads. Restoring the original bytes
required one hash of that mate and restored eligibility. Formatting,
strict Clippy for storage, ingest and the CLI, and 64 focused tests passed,
including exact replay of all 45 scientific tables.
[Public archive digests and counters](../../bench/baselines/2026-12-01-sra-fastq-digest-reuse.json)

### Exercise the download-to-export workflow with 200 libraries

The synthetic cohort has 200 independently seeded paired libraries of
50,000 fragments and 2,000 genes. Each condition-by-batch cell has 50
samples. RNAA verified all 400 downloaded files against checksums from
the loopback origin. The run used eight CPUs, a 4 GiB pool, two threads
per mapping or preprocessing worker, and `~ batch + condition`.

| Command | Wall time | Process peak RSS | Largest simultaneous memory claim |
| --- | ---: | ---: | ---: |
| Download | 54.043 s | 48.1 MiB | 286.4 MiB |
| Prepare references | 3.110 s | 185.5 MiB | 486.5 MiB |
| Strict preprocessing and quantification | 181.192 s | 315.5 MiB | 604.7 MiB |
| DE | 5.156 s | 98.5 MiB | 321.3 MiB |
| Pearson top-20 correlation | 3.666 s | 72.7 MiB | 701.3 MiB |
| Strict TSV export | 3.483 s | 51.7 MiB | 315.2 MiB |

These are whole-command measurements from a macOS ARM64 debug build on
APFS. Quantification processed all 10 million fragments and mapped
9,999,798. Download validation opened 400 FASTQ decoders, and combined
preprocessing and mapping opened 800. The three downstream commands
hashed zero FASTQ bytes. All commands used zero private HDF5 copies.

An independent calculation reproduced all 40,000 Pearson coefficients
within 1.2 × 10⁻¹⁴ and all top-20 neighbors for 16 sampled genes. Median
log₂ fold changes were 1.925 and −2.063 for the two planted groups.
399 of 400 planted genes had the expected sign. `SYNG000235` had a
base mean of 0.0684 and an adjusted p-value of 0.921.

Five commands met the memory bound in the first workflow. The dominant
correlation claim charged the catalog working set a second time to cover
the two identity columns added to the filtered sheet. The revised estimate
uses the original table shape and the exact sample identity lengths. Cache
validation also shares one fixed process allowance with matrix inspection.

Three interleaved pairs of warm correlation commands and one fresh pair
used the same input project. The fresh pair requested 21 neighbors to
exercise publication from both builds. Both paths preserved the request
and three numerical payload digests across builds.

| Pair | Largest claim before → after | Revised claim / peak RSS |
| --- | ---: | ---: |
| Warm correlation | 702.0 → 388.4 MiB | 7.63–7.69× |
| Fresh correlation | 702.0 → 414.9 MiB | 5.74× |

The revised binary repeated strict export and matched both selected
requests and all 19 export digests. Formatting, strict Clippy for the
stages and CLI crates, and all 43 focused checks passed. The checks include
the 23 independent scientific references and exact replay of all 45 tables.
[Workflow and paired admission measurements](../../bench/baselines/2026-12-01-reads-cohort-200-workflow-macos-arm64.json)

### Replay the 200-library workflow on project catalog version 2

A fresh RNAP version 2 project downloaded and verified all 400 FASTQ files,
selected 603 generations, and completed strict TSV export. All six commands
met the memory criterion. Correlation peaked at 74.2 MiB against a 417.3 MiB
claim. Strict export peaked at 53.1 MiB against a 316.0 MiB claim. Download
and quantification used 400 and 800 FASTQ decode passes. The three
downstream stages hashed zero FASTQ bytes, and all stages used zero private
copy bytes.

Fourteen export files, including all numerical tables and both model
designs, matched the previous replay byte-for-byte. The sample metadata
changed only in project ID and read paths. The four remaining provenance
files changed with the new project. Independent calculations matched all
40,000 Pearson edges within 1.2 × 10⁻¹⁴. Quantification mapped 9,999,798
fragments, and 399 of 400 planted genes had the expected DE sign.

Quantification took 288.5 seconds, up from 181.2 seconds in the earlier run,
while SQLite statements fell from 126,065 to 111,138. Cumulative
preprocessing and mapping engine timings also increased. The single replay
qualifies correctness and memory and leaves the timing difference unresolved.
[Version 2 measurements](../../bench/baselines/2026-12-01-reads-cohort-200-rnap2-macos-arm64.json)

### Exercise the full public yeast libraries through strict export

The eight pinned `PRJNA675088` libraries ran through the same command
sequence and eight-CPU pool. The source verifier checked all FASTQs and
the reference against the published benchmark pins. Quantification
processed 1,266,554 preprocessed reads and mapped 596,275. Both selected
scientific requests and all 19 exported files matched their recorded
digests. DE, correlation, and export hashed zero FASTQ bytes. All commands
used zero private HDF5 copies.

This run exposed two remaining issues. The quantification claim reached
3,443.1 MiB against a 355.6 MiB process peak, or 9.68×. The VST matrix
contained 4,185 exactly constant rows. Projection introduced tiny
nonconstant residuals for some of those rows and the Pearson graph
included 87,602 edges involving them. An independent calculation
reproduced the 44,638 well-conditioned coefficients within 2.7 × 10⁻¹⁴.
[Public workflow, counters and scientific checks](../../bench/baselines/2026-12-01-public-yeast-workflow-macos-arm64.json)

### Test exact-zero residuals for constant yeast expression rows

An isolated candidate emits exact zero for an exactly constant expression
row when the design spans the constant vector. It uses the same rank
criterion for the design and the design augmented with the constant. An
explicit constant column qualifies directly. A slope-only design without
an intercept continues to produce its algebraic nonconstant residual for a
constant input. Four isolated residualization tests passed, including
explicit intercept, full indicator coding, and slope-only controls.

Both correlation builds used the VST from the same eight pinned public yeast
libraries and passed strict export. The prior Pearson edge TSV matched the
earlier public-workflow digest. The fixture registered the reads locally. The
candidate set all 4,185 constant rows to exact zero. All 2,427 nonconstant
adjusted rows matched bit-for-bit, and all ten DE TSVs matched byte-for-byte.

| Pearson top-20 result | Count |
| --- | ---: |
| Directed edges before | 132,240 |
| Directed edges after | 48,540 |
| Prior edges involving exactly constant VST rows | 87,602 |
| Candidate edges involving exactly constant VST rows | 0 |
| Retained edge identities with identical coefficients and raw p-values | 44,638 |
| Replacement edge identities among nonconstant rows | 3,902 |
| Retained edges whose BH-adjusted p-value changed | 21,338 |

An independent NumPy least-squares fit, Pearson normalization, closed-form
p-values for the t statistic at four degrees of freedom, and BH adjustment
over all 2,943,951 defined unordered pairs reproduced the candidate. Maximum absolute
errors were 8.9 × 10⁻¹⁵ for residuals, 2.7 × 10⁻¹⁴ for coefficients,
8.6 × 10⁻¹⁵ for p-values, and 1.7 × 10⁻¹³ for adjusted p-values. The
maximum difference below the independent top-20 boundary was 2.3 × 10⁻¹⁶.
[Raw candidate evidence](../../bench/baselines/2026-12-01-public-yeast-constant-residual-candidate.json)

### Replay the revision 14 constant-row correction

The production implementation checks explicit constant columns and
projects the unit constant vector using the existing basis and scratch
for implicit intercepts. The calibrated yeast replay reproduced the
candidate's adjusted-matrix and Pearson edge digests exactly. Strict
export rejected the revision 11 correlation when run with revision 14,
then passed with revision 14 in both the request and stage manifest. The
eight exported DE tables matched byte-for-byte, and a warm correlation
reused its output without running the tiles phase.

The replay evaluated 2,943,951 unordered pairs, down from 21,855,966.
The single before/after pair took 12.87 and 5.57 seconds respectively on
the same Apple M5. Formatting, strict Clippy for analysis, stages and
CLI, and 248 distinct focused tests passed. Correlation descriptors now
record their fields explicitly. The obsolete test-only catalog policy
and quantification path helpers were removed. The workspace has 142,788
Rust lines across 599 files, nine lines fewer than before this change.

### Bound quantification memory from index intersections

The public yeast run's largest quantification claim assumed that each
fragment could occupy its own equivalence class with up to 37 transcripts.
Ordinary Kallistors counting forms intersections of index blocks and
applies a common on-list mask, which can only merge or shrink classes.
RNAA now counts distinct non-singleton intersections in the existing
index inspection. The scan limits each block to 64 recorded IDs, stores
at most 8,192 classes and 65,536 IDs, and caps comparison work. Larger
and more complex indexes use the conservative subset estimate. Positional,
shade and D-list paths also use that estimate. Reference annotation
visits only transcript names and its existing layout checks.

The yeast index has 6,612 transcripts and 11,489 blocks. The completed
scan bounded the multi-transcript classes at 3,210, with 19,119 members
counted across those classes. Adding at most one singleton per transcript
bounded the total at 9,822 classes and 25,731 members. The resulting
per-library mapping claim was 125.0 MiB across all eight libraries.

| macOS ARM64 debug command | Wall time | Process peak RSS | Largest simultaneous memory claim |
| --- | ---: | ---: | ---: |
| Fresh strict preprocess and quant, before → after | 41.386 → 39.226 s | 355.6 → 432.6 MiB | 3,443.1 → 747.2 MiB |
| Remap preprocessed reads, 4 GiB, before → after | 20.489 → 13.972 s | 317.0 → 392.9 MiB | 3,982.7 → 747.2 MiB |
| Remap with revised build, 1 GiB | 14.159 s | 390.0 MiB | 747.2 MiB |

All six commands in the revised fresh workflow met the memory bound.
The two fresh runs processed the same 1,266,554 reads, mapped 596,275,
and matched all eight native abundance digests. Both selected scientific
requests and 14 exported files matched exactly. The sample metadata
differences were the project ID and input path. Separate projects also
record different paths and identities in provenance documents.

The retained-input trials changed the single-end fragment length to 201
in one disposable project to exercise fresh mapping. The final build
matched all eight request and abundance digests at both capacities. The
run information differed only in `start_time`. Each trial decoded every
FASTQ once and wrote zero decoded scratch bytes. Formatting, strict
Clippy for ingest and the CLI, and 32 focused tests passed, including the
public yeast scientific reference and the exact 45-table replay.
[Fresh workflow and matched remap measurements](../../bench/baselines/2026-12-01-public-yeast-quant-admission.json)

### Replay the public yeast workflow on project catalog version 2

A fresh catalog downloaded the eight pinned yeast FASTQs, published 27
selected generations, and passed strict TSV export. All six commands met
the memory criterion. Quantification peaked at 431.7 MiB against a 747.2 MiB
claim. It processed 1,266,554 reads, mapped 596,275, and matched every native
abundance digest and ten DE export digests from the earlier download workflow.

Residualization produced exact zeros for all 4,185 constant VST rows.
The Pearson edge table matched the previously qualified revision 14 digest.
An independent calculation checked all 48,540 coefficients within
2.7 × 10⁻¹⁴. Strict export reconstructed both selected scientific requests.
The three downstream commands hashed zero FASTQ bytes, and all six commands
used zero private copy bytes.

Quantification took 70.2 seconds compared with 39.2 seconds in the prior
download workflow, while SQL statements fell from 6,893 to 6,656. Cumulative
time across workers rose from 94.6 to 173.2 seconds inside preprocessing
and from 38.0 to 61.8 seconds inside mapping. The runs used different builds
at different times. The original executable is no longer available for a
matched comparison, so the cause of the timing difference remains open.
[Version 2 measurements](../../bench/baselines/2026-12-01-public-yeast-rnap2-macos-arm64.json)

### Compare both download-to-export workflows in release builds

The archived macOS build of `753b9da` and the current worktree used Rust
1.99.0, Thin LTO, and one codegen unit. Each cohort ran twice per build in
tagged, current, current, tagged order on the same Apple M5 and APFS volume.
Each trial started from a fresh catalog, pool, and transfer cache. A local
HTTP server used the pinned reads. Both builds used eight CPU slots, a 4 GiB
pool, four download workers, two threads per preprocessing and mapping job,
and the same batch-adjusted model and Pearson top-20 settings.

The six commands were `download --concurrency 4`, `refs prepare`,
`quant --preprocess-strict`, `deseq2`, `corr`, and
`export --format tsv --what all --require-current`. The sums exclude setup
and independent checksum verification. The JSON records the individual
trials, process CPU time, machine load, peak RSS, simultaneous memory
claims, input and binary digests, and exact scientific export digests.

| Cohort | Median six-command sum | Median preprocessing and quantification |
| --- | ---: | ---: |
| 200 paired libraries | 96.78 → 91.14 s | 40.73 → 44.02 s |
| Eight public yeast libraries | 11.14 → 9.25 s | 6.11 → 5.47 s |

The current build finished the six commands sooner in both pairs for each
cohort. The 200-library quantification timings overlapped, with a higher
current median and a small decrease in combined process CPU time from
80.50 to 78.63 seconds. Ambient load varied across the trials. This
comparison left the 200-library quantification wall-time target open. It uses the
archived release and leaves the cause of the earlier debug timing difference
unresolved.

Both builds passed strict export in all eight trials. Every downloaded FASTQ
matched its pinned payload, and all 208 abundance files matched across builds.
The 200-library workflow preserved all 14 scientific export digests. Yeast
preserved 11 and matched the approved revision 14 digests for the three
correlation tables affected by the constant-row correction. All current
scientific export digests matched the previous version 2 qualification.
DE, correlation, and strict export each hashed zero FASTQ bytes in the
current builds. Each command hashed 1.43 GB of FASTQs on the archived
200-library build and 389 MB on the archived yeast build. Every stage used
zero private HDF5 copies.

Optimized builds exposed several limits above the eight-fold RSS ceiling.
Current download claims were 9.31–9.56 times process peak RSS across the
two cohorts. On the 200-library fixture, current correlation was 8.05–8.09
times and strict export 10.01–10.03 times. All six commands still reserved
more memory than their measured peak. Yeast quantification fell from
11.80–14.42 times peak on the tagged build to 1.80–1.81 times.
[Paired release-build measurements](../../bench/baselines/2026-12-01-controlled-workflows-macos-arm64.json)

### Size download memory for four active workers

HTTP transfer and checkpoint scanning now use the same 48 MiB allowance.
Download staging uses that base or the decoded-line bound, whichever is
larger, and still budgets receipt metadata separately. The final catalog
publication uses the lower download base with the same inventory, JSON,
and shared-view allowances.

Two pairs per cohort ran against one loopback origin on the Apple M5, in
before, after, after, before order. Every trial started a fresh version 2
project and pool. The eight CPU slots, 4 GiB capacity, and four HTTP workers
match the original release workflow. Every selected request and all 408
published FASTQ digests matched across the builds. MD5 and SHA-256 covered
the same input bytes, and each FASTQ decoded once.

| Cohort | Peak claim before | Peak claim after | Claim / peak RSS before → after | Median download wall time |
| --- | ---: | ---: | ---: | ---: |
| 200 paired libraries | 285.68–286.58 MiB | 231.56 MiB | 9.49× → 7.29–7.40× | 47.56 → 37.68 s |
| Eight public yeast libraries | 275.85–276.44 MiB | 212.44 MiB | 9.39–9.54× → 7.21–7.24× | 1.99 → 2.06 s |

Both 200-library downloads finished sooner with the revised build. The
yeast wall-time ranges overlap. The 200-library correlation and strict
export claims remain open.

All 66 release calibration checks passed. They cover complete and resumed
transfers, offline verified caches, shared publication, a 12 MiB asymmetric
FASTQ header, 256 paired lanes, and up to 16 MiB of sample annotations.
Sampled RSS fit the active reservation in each measured phase. Formatting,
strict Clippy for the affected crates, and 84 focused Rust tests passed,
including the exact scientific output replay.
[Paired download measurements](../../bench/baselines/2026-12-01-download-cohort-memory-macos-arm64.json)

### Size analysis catalog memory on the pinned cohorts

Analysis publication and export now budget 16 bytes of catalog workspace per
admitted JSON byte. The planner still expands the compact observation fourfold
for pretty-encoded witnesses and enforces the same JSON, row, and tree limits.
It budgets configuration files, publication payloads, native readers, and
model workspaces separately.

Four release-profile pairs used the same sealed 200-library DE project.
Between trials, the fixture restored the pre-correlation catalog and removed
the new outputs. The original verified input inodes stayed available to the
digest cache. Each trial computed a fresh correlation network and rebuilt the
selected scientific requests through strict TSV export.

| Stage | Peak claim before → after | Current claim / peak RSS | Median wall time before → after |
| --- | ---: | ---: | ---: |
| Correlation | 409.59 → 250.58 MiB | 4.76–4.78× | 1.051 → 1.054 s |
| Strict export | 317.18 → 224.57 MiB | 6.87–6.98× | 1.284 → 1.281 s |

All 14 scientific export digests, the native correlation files, and both
request identities matched across the eight trials. Each command hashed zero
FASTQ bytes and made zero private HDF5 copies. One current correlation took
1.50 seconds. Median correlation CPU time differed by about 2 milliseconds.

All 34 standalone calibration checks passed. They include up to 1,024 samples
for correlation metadata and normalization publication, external-matrix
validation, and dense and sparse surveys. Formatting, strict Clippy for storage
and the CLI, and 102 focused Rust tests passed, including exact scientific
output replay.

A fresh replay on each cohort used the same optimized binary for all six
commands. Each command reserved at least its peak process RSS and at most
eight times that peak.

| Stage | 200 paired libraries | Eight public yeast libraries |
| --- | ---: | ---: |
| Download | 7.37× | 7.34× |
| Reference preparation | 2.85× | 2.12× |
| Preprocessing and quantification | 1.94× | 1.82× |
| DE | 2.95× | 2.81× |
| Correlation | 4.86× | 2.02× |
| Strict export | 7.00× | 5.17× |

Both fresh projects passed strict export and matched their 14 previously
qualified scientific outputs. The independent checks authenticated all 408
downloads and all 208 abundance files against their registered digests.
The 200-library run processed 10,000,000 fragments and mapped 9,999,798.
The yeast run processed 1,266,554 reads and mapped 596,275. These single
fresh replays establish memory and scientific-output evidence.
[Paired, standalone, and fresh workflow measurements](../../bench/baselines/2026-12-01-analysis-cohort-memory-macos-arm64.json)

### Qualify buffered workflows on both pinned cohorts

The same archived 0.4.0 executable and the current build with buffered
preprocessing output and Kallistors 0.6.4 ran in archived, current,
current, archived order on the Apple M5. Each 200-library trial used a
fresh catalog, pool, and transfer cache, with the same loopback inputs
and resource settings as the previous paired workflow. Timings use the
CLI's reported command intervals throughout. The first archived trial
retained those intervals and counters. The other trials also recorded
process RSS and CPU time.

| Median across two trials per build | Archived 0.4.0 | Current |
| --- | ---: | ---: |
| Preprocessing and quantification | 44.23 s | 40.00 s |
| Six-command sum | 97.47 s | 93.12 s |

Preprocessing and quantification finished sooner in both pairs, from
46.90 to 41.49 seconds and from 41.55 to 38.51 seconds. The six-command
sum fell from 104.05 to 95.27 seconds in one pair and moved from 90.88
to 90.97 seconds in the other. The 200-library quantification timing
target is met on the pinned fixture.

All four trials authenticated 400 FASTQ payloads, reproduced the same
200 abundance digests and per-run read counts, and passed strict export
with all 14 qualified scientific outputs. The two current runs each
loaded one index. DE, correlation, and strict export hashed zero FASTQ
bytes. A fresh public yeast workflow with the same current binary
matched eight abundance files and all 14 qualified revision 14 outputs.
It also loaded one index and passed strict export.

All 18 commands across the three current workflows reserved between
one and eight times their measured peak RSS. The maximum ratios were
7.41× on the 200-library cohort and 7.07× on yeast.
[Paired and fresh workflow measurements](../../bench/baselines/2026-12-01-buffered-workflow-200-macos-arm64.json)

### Qualify shared collection with 520 blobs

The collector reuses one SQLite connection under each exclusive blob lock.
Ownership checks use the blob size from the same catalog read. A committed
owner whose generation already matches requires no update.

Two native projects each downloaded 512 distinct single-end FASTQs from a
loopback server into one shared store. An injected project registration failure
left eight additional prepared owners without committed generations. A
shared reader lock on one owned blob and one orphan, plus an external hard
link to a third blob, exercised collection under contention.

| macOS ARM64 APFS, debug builds | Wall time | SQLite connections | SQLite statements |
| --- | ---: | ---: | ---: |
| Preview, median of three interleaved pairs | 1.337 → 0.816 s | 3,615 → 1,550 | 28,369 → 19,080 |
| Apply, one pair from the same starting catalog | 1.638 → 0.922 s | 4,169 → 1,568 | 32,186 → 19,731 |

Preview left the logical catalog rows and payload bytes unchanged. Both
applied reports held 511 owned blobs, two locked blobs, and one externally
linked blob. Both moved the other six orphans to trash. A live generation
reader caused project generation collection to return a busy report. After
releasing the holds, the revised build restored one trashed blob and then
purged all eight orphans over two explicit collection passes. The 512 owned
payloads, 1,024 project views, and an unindexed canary passed independent byte
checks. The timing trials measure tiny payloads on one host. Physical
power-loss recovery remains open.

Formatting, strict Clippy for storage and the CLI, and 54 focused tests
passed. The tests cover shared storage, process interruption, input and
generation cleanup, and exact tiny-pipeline output identity.

[Raw measurements and final catalog](../../bench/baselines/2026-12-01-shared-collection-scale-macos-arm64.json)

### Reuse lineage statements during generation collection

The collector validates indexed files, dependency receipts, and producer
seals while reading the committed inventory on one SQLite connection.
Individual generation verification uses the same queries and keeps its
inspection limits and typed capacity errors. The revision adds 33 Rust
lines.

The existing 200-library project had 603 committed generations, 2,025
indexed generation files, and 2,204 dependencies. Four interleaved pairs
on macOS ARM64 and APFS used debug builds and one warmup per binary. SQL
preparations fell from 1,226 to 22 in every pair. Both builds executed
1,631 statements and opened two connections per preview. Median elapsed
time was 0.2544 versus 0.2537 seconds.

Every preview reported the same 603 reachable generations. Six catalog
tables and all 40 files from two strict exports matched their pre-preview
digests throughout. Formatting, strict Clippy for storage and the CLI,
and 112 focused tests passed. The test batch covered corrupt producer
indexes, bounded lineage, retirement and restore, process interruption,
and the exact pipeline outputs.

[Raw measurements and catalog counts](../../bench/baselines/2026-12-01-generation-lineage-collection-macos-arm64.json)

### Recover shared storage after abrupt Ubuntu guest shutdown

The current storage crate ran on a disposable Ubuntu 24.04.5 ARM64 guest
with Linux 6.8 and ext4. The host force-stopped it twice while the workers
were parked. Each restart changed the kernel boot ID, and the ext4 log
reported journal recovery. The guest used a local virtual disk with no host
directory mounts.

The first shutdown interrupted eight existing copy handoffs. Seven copies
resumed with the exact source SHA-256 and retained the recorded inode when
one was available. RNAA held the staging path created before its file
identity had been recorded. Applied collection protected the incomplete
copies before they were retried.

The second shutdown covered six collection handoffs. A guest-only wrapper
parked normal trash, restore and purge workers immediately before or after
the selected rename or unlink, before directory sync and the final catalog
state change. Both trash cases recovered to `TRASHED`, both restore cases
to `LIVE`, and both purge cases to `DELETED`. In the restore case stopped
just after rename, journal replay kept the old trash name. RNAA restored
the surviving copy.

Across all 14 cases, each project and shared catalog passed SQLite integrity
and foreign-key checks after the reboot and retry. The tests independently
compared the producer bytes, existing committed blob, and unindexed file.
Physical storage power-loss qualification remains open.

[Raw guest bootstrap, journal, and recovery evidence](../../bench/baselines/2026-12-01-shared-storage-abrupt-guest-stop-linux-arm64.json)

### Replay shared storage after losing unflushed block writes

On a disposable Ubuntu ARM64 guest, `dm-log-writes` captured the writes to an
ext4 volume while eight copy workers and six collection workers waited at the
same handoffs as in the abrupt shutdown tests. The xfstests tool replayed two
marks from that log onto separate copies of the original volume. A 4 KiB block
written and read back immediately before the first mark reverted to zeros in
that replay. Both replays kept a block flushed during setup. The second replay
also kept the later block after the volume and device were flushed.
[Linux dm-log-writes documentation](https://docs.kernel.org/admin-guide/device-mapper/log-writes.html) ·
[xfstests replay tool](https://kernel.googlesource.com/pub/scm/linux/kernel/git/djwong/xfstests-dev/+/332dd8902b5a95ba14b740ee8cdf80967646318b/src/log-writes/)

Ext4 replayed its journal in both images. Seven copies resumed exactly at
each cut, and RNAA held the staging path that lacked a recorded file identity.
The first replay recovered a trash name that had been unlinked on the live
volume. RNAA retried the purge and finalized it as `DELETED`. All other
collection boundaries reached the expected terminal states on both images.
Across all 28 recoveries, RNAA preserved the producer bytes, committed blob,
and unindexed file. SQLite integrity and foreign-key checks passed, and both
unmounted images passed `e2fsck -fn`.

The replay models loss of unflushed writes on the guest volume. Qualification
on physical hardware remains open, including device-specific cache behavior.
[Block replay and per-handoff results](../../bench/baselines/2026-12-01-shared-storage-cache-loss-linux-arm64.json)

### Retry a shared copy after the device number changes

The native crash worker stopped with a 64 KiB prefix of a 256 KiB source
on disposable APFS and journaled HFS+ images. Each image was detached and
attached at the original path after a second image occupied the previous
device slot. The filesystem UUID, staging inode, prefix bytes, and source
SHA-256 all matched their original observations. The device number changed.

On both filesystems the retry refused the recorded directory identity and
preserved the partial copy and intent. The catalog passed integrity and
foreign-key checks. A second reattachment restored the original device
number. Both retries then reached installation at the original staging
inode and produced the exact source SHA-256. The existing eight-handoff
native crash test also passed on the HFS+ image.

This establishes a recovery gap when the operating system assigns a new
device number. Recovery needs an identity that survives reattachment and
still rejects substitutions before changing any recorded staging path.
[Device renumbering and paired controls](../../bench/baselines/2026-12-02-shared-copy-device-remount-macos-arm64.json)

### Resume recorded copies after device renumbering

New copy receipts bind the staging directory and file to their volume,
inode number, and creation time. Recovery verifies the volume on the
destination shard and binds its current device number for that attempt.
It retains the original receipt for conditional catalog updates. The
checks on link count, private permissions, prefix bytes, and the final
SHA-256 still apply. An unsupported volume or a receipt without both
creation times uses the original device number.
[Durable copy receipt](../../docs/adr/0065-bind-copy-receipts-to-the-volume.md)

All eight intermediate copy states were replayed after clean detach and
reattachment under a different device number, on each of APFS, journaled
HFS+, and Linux ext4. On each filesystem, seven copied payloads resumed
exactly, preserving the recorded inode when present. The eighth case
preserved the staging path created before its ownership was recorded.
Across all 24 cases, both catalogs passed SQLite integrity and foreign-key
checks. Producer bytes, committed blobs, and unindexed canaries were exact.
The unmounted ext4 image passed `e2fsck -fn`.

The focused copy and crash tests passed on all three filesystems. The new
regression rejected a foreign volume even when the device number matched,
and rejected a mismatched creation time after simulated renumbering.
Formatting and strict storage Clippy passed on macOS and Ubuntu ARM64.
These replays used clean image detachment after stopping the workers.
Physical power-loss qualification remains open.
[Remount results by filesystem and handoff](../../bench/baselines/2026-12-02-shared-copy-device-remount-fix.json)

### Recover shared storage after a crash and device renumbering

The host force-stopped a disposable Ubuntu ARM64 guest while 14 workers
were parked. After reboot, a placeholder image occupied the previous loop
device. The ext4 test image kept its UUID and filesystem ID and returned
at the same mountpoint with a new device number. Its superblock reported
`needs_recovery` before mounting, and the kernel reported successful
journal replay.

Seven copies resumed exactly, retaining the recorded inode wherever the
intent contained one. RNAA held the staging path whose ownership had yet
to be recorded. All six collection cases reached their expected terminal
states. Ext4 replay brought back the trash name that had been unlinked
before the guest stopped. RNAA retried the purge and finalized it as
`DELETED`.

All 14 cases preserved the exact producer bytes, committed blob, and
unindexed canary. Both catalogs passed SQLite integrity and foreign-key
checks in each case. The unmounted volume passed `e2fsck -fn`. This run
qualifies the combined guest-crash and device-renumbering path. The
physical device remained powered on.
[Combined replay results](../../bench/baselines/2026-12-02-shared-copy-abrupt-device-renumber-linux-arm64.json)

### Rehearse the reusable power-loss fixture

The repository now includes one runner for all eight copy and six collection
handoffs. It uses the existing copy crash worker, writes its evidence off the
test volume, and checks the volume UUID, boot ID, and fixture binary before
recovery. The disposable Ubuntu ARM64 rehearsal refused recovery on the same
boot without opening the test catalogs. After a forced guest stop and ext4
journal replay, the runner recovered all 14 cases from the original volume
under a new device number. SQLite and the unmounted ext4 checks passed.
Formatting and strict Clippy for the fixture passed. The runner is ready
for a physical trial on a dedicated Linux host.
[Fixture procedure](../../validation/shared-storage-durability/README.md) ·
[Rehearsal results](../../bench/baselines/2026-12-02-shared-storage-durability-harness-linux-arm64.json)

The arming controller now waits for any parked worker to exit. If a worker
exits or an orderly interruption reaches the controller, it writes a
durable `disarmed.json` before stopping the other workers. Recovery refuses
that evidence before starting the fixture. The arming timestamp remains
in the recovery report for comparison with the external cut record.

A controller test armed 14 real subprocesses per case with a stub mount
and recovery verifier. The second worker's exit, `SIGTERM`, `SIGHUP` and
interactive interruption each invalidated the trial. Recovery refused
all four even with a changed boot ID. The same-boot and malformed arming
records were refused, and valid evidence with a changed boot ID and no
disarm record reached the verifier. Physical qualification still needs
the actual host, storage device and power-cut record.
[Controller results](../../bench/baselines/2026-12-02-shared-storage-controller-disarm.json)
