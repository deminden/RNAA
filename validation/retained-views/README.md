# Retained numerical-view qualification

The schema-22 replay below describes an archived qualification and requires
the historical reader used for that run. Use the
[current input-view guide](input-views.md) to qualify retained inputs on the
current project catalog.

`probe.py` uses a preserved, checksummed schema-22 executable to create real private
native counts, DE and correlation history from the pinned public yeast FASTQ
cohort. A changed fragment-length request creates older/current quantification
generations; a new explicit contrast and dense network create retained analysis
generations. No numerical outputs or scientific descriptors are seeded. Publisher
read/reference hashes and native producer manifests are checked.

Production and migration are separate invocations:

```sh
python3 validation/retained-views/probe.py produce \
  /path/to/preserved-old-rnaa /path/to/fresh-project \
  /path/to/local-oracle.json /path/to/producer-provenance.json \
  /path/to/pinned-reference
python3 validation/retained-views/probe.py migrate \
  /path/to/qualified-historical-reader /path/to/fresh-project \
  /path/to/local-oracle.json /path/to/new-report.json
```

Use Python 3.11+, an unset `RNAA_SHARED_ROOT`, the publisher reference files named
`yeast.fa.gz`/`yeast.gtf.gz`, and an old-binary provenance record containing
`binary_sha256`, `bytes`, its source manifest hash and actual commit. The producer
must actually write schema 22 with private writable numerical files. Its debug or
release profile stays explicit in that provenance; do not relabel a debug producer
as a release build. Build and verify the intended new release executable from
frozen source before migrating.

The raw local oracle preserves original catalog/seal authority and strict numerical
exports. Before migration, the helper copies the complete idle project to a sibling
backup, using SQLite's backup API for the catalog and closing inspection readers
before the next command. Transient WAL/shared-memory sidecars are not raw-copied.
Preview, apply, repeated apply, exact exports and applied shared collection
then verify unchanged original science, complete read-only independent-inode views,
observed materialization methods, per-file committed owners and idempotence. The
new executable, old producer, compiler inputs and helper identities are independent
report fields. Runtime project paths are replaced in the shareable report. Raw
oracles, project files, backups and diagnostic logs stay local; existing paths and
reports are preserved instead of overwritten.

This small public workflow supplements the core resource, corruption, retirement
and process-death tests plus the independent scientific fixtures. It does not
qualify representation conversion, large histories, biological parity, every
filesystem, power loss or complete source-independent scientific cache authority.

[The current record](qualification.json) contains completed macOS/Linux ARM64
upgrades from actual preserved schema-22 debug producers to new release binaries.
Each migrates 24 numerical files across eight quantification, two DE and two
correlation generations. All 18 strict exports remain byte-identical within each
platform; every view has an independent read-only inode and a committed owner.
macOS observed 24 reflinks; the Linux filesystem used 24 verified copies. Repeated
apply kept inodes and receipts, and applied collection retained all owners. The
record preserves earlier failed qualification findings and states their limits.
The complete improvement plan and final source verification remain separate.

The separate [format-migration record](format-migration-qualification.json) is
historical: it covered the `storage migrate-formats` command, removed in 0.4,
on actual published-0.3.1 history.
Optimized macOS/Linux ARM64 builds convert 27 supported text files, preserve all
91 original payload files and scientific records, share with exact typed owners,
and retain 18 byte-identical baseline export files. Real partial HDF5 writes recover
on the same recorded operations and inodes, with private codec staging checked
before process death and after retry. The record also includes one matched warm
count-export comparison per implementation and platform, with identical outputs.
Compiler-input hashes bind the binaries independently of later documentation and
evidence changes. Raw projects, SQLite backups and logs stay local.

This conversion record does not close other scientific reader routing, unsupported
formats, durable abandoned-codec-staging cleanup, original pruning, complete
source-independent scientific cache authority, large-cohort/combined-memory,
power-loss or additional platform requirements.

The [historical scientific-input record](scientific-input-qualification.json)
qualifies the adjustment-only implementation committed as `1f15f15`.
On each ARM64 platform, a fresh project from the authentic published 0.3.1 binary
provides the original-reader baseline. Six new optimized correlations cover
original/local/shared inputs with and without residualization. Adjusted HDF5 and
model metadata match byte for byte; a repeated command reuses the result. All 91
original payload files retain their checksums, inodes and modes, and original
scientific rows remain unchanged without quantification or DE refitting.

Both binaries include catalog-key validation before indexed filtering and checks
for missing required tables. Their 686 compiler inputs have identical hashes;
later documentation and package-inventory edits receive separate final checks.
This record covers correlation adjustment only and does not qualify subsequent
compiler changes. The subsequent header/model preparation and gene-selection
qualification is recorded below, with separate final full-source platform checks. Other
scientific consumers and the broader requirements above remain open. Raw local
projects and logs are excluded from release packages.

The [historical preparation/selection record](correlation-input-qualification.json),
committed as `de837b3`, qualifies
subsequent converted header/model preparation and gene selection. Both optimized
builds use the same 692 compiler inputs. On each platform, a fresh authentic
published-0.3.1 project supplies four original-reader baselines: all-gene and
topvar:64 selection, with and without residualization. Eight new topvar:64 requests
cover plain/annotated local/shared inputs; four further all-gene requests cover
local/shared preparation and direct converted adjustment. Independent original TSV
parsing verifies equal axes, genes and f64 bits before comparison. Selected/adjusted HDF5 and model metadata
match their corresponding baseline byte for byte. Each selected-gene converted
command authenticates header/model/selection; each all-gene converted command
authenticates header/model and direct converted adjustment. All 91 original
payloads, scientific rows and upstream heads are preserved
without DE/quant refitting. Repeating the annotated shared command reuses its head
without fitting or selection, while header interpretation may still need admission.
This is a small-cohort feature qualification; the complete roadmap remains open.

The subsequent [abundance input record](abundance-input-qualification.json) binds
707 compiler inputs to optimized macOS/Linux ARM64 builds. On each platform,
three independently executed authentic published-0.3.1 projects provide original,
local and shared abundance inputs. Fifteen new native normalization/DE calculations
cover `no`, `scaledTPM`, `lengthScaledTPM`, a DE contrast and pooled fractional
native estimates. Matching cases have identical scientific request keys and
numerical HDF bytes. Original scientific rows, run records, quantification heads,
91 payloads and seals remain intact per project; repeat reuse and strict current
count export pass. The new read-compatible legacy data path preserves original
provenance while current quantifier cache reuse remains version/format sensitive.
Controlled CI legacy-storage fixtures are not substituted for this actual
published-executable execution. Full-source/platform checks remain separate.
Originals are required; this does not qualify pruning, source-independent cache
authority, production-scale combined memory, actual power loss or the full plan.

The [optimized input-view guide](input-views.md) records subsequent fresh native
FASTQ/SRA sharing and byte-preserving retained input migration on macOS/Linux
ARM64. It includes real `xsra` decoding with every sequence and quality compared
against pinned ENA, private/shared scientific parity, one-CPU native trimming/count
publication, actual download SIGKILL with real lease expiry, and exact owner
release after verified input cleanup. Historical raw/trimmed FASTQ projects come
from the authentic published 0.3.1 executable; retained real SRA originals come
from the current qualified executable and have separate provenance. The guide
includes the fixture preparer and both create-only probes. These small controlled
workflows do not close the broader requirements above.
