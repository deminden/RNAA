# Public CLI workflow qualification

[The earlier qualification record](qualification.json) identifies the compiler inputs,
release binaries, helpers, pinned datasets and completed checks on macOS ARM64
and Ubuntu ARM64. It describes local source after 0.3.1, not a published release.
Compiler inputs were frozen before both release builds; the Linux source mirror
was checked byte for byte. The same binaries ran both workflows on each platform.
Raw logs, downloaded datasets and diagnostic projects stay outside the source
archive; their hashes are retained in the record.

- [SRA CLI probe](../sra-adapter/README.md#normal-cli-qualification): real xsra
  extraction, native counts/preprocessing, cache reuse, lawful read pruning,
  archive-alias selection, changed-request reconstruction and unsupported-quality
  refusal. Only resolved descriptors are seeded; results use normal commands.
- [Public yeast run](../../examples/public_yeast.md): fresh live ENA resolution
  and read downloads, pinned local reference, native counts and model fitting,
  correlation, an explicit DE contrast, strict export/survey and an unchanged
  rerun preserving all 11 selected generations. There are four biological samples,
  6,612 genes and 1,000 selected correlation genes.

Counts, normalized counts, VST and correlation edge tables were byte-identical
across platforms. The DE contrast table differed in 13 numeric cells; the largest
absolute difference was approximately 3.11e-15. This is an observation of this
dataset, not a new scientific tolerance or an independent DESeq2 parity claim.

The helpers require fresh project paths and preserve diagnostic projects on
failure. Keep compiler inputs and helper files unchanged during execution and
verify the source used by a separately built binary before using its report.
`workflow.py` provides shared configuration, command and read-only catalog helpers.
The report's input map is separate from the report itself to avoid a self-hash.

[The SRA cohort follow-up](sra-cohort-qualification.json) now verifies a fresh,
normal four-sample SRA `run` on both platforms: live ENA/NCBI discovery, public
full-quality archive downloads, real xsra extraction, native counts and analysis,
explicit contrast, strict export/survey, doctor and an unchanged rerun preserving
all 15 selected heads. Six authenticated producer manifests per platform and fresh
private shared stores establish native computation. No descriptors or scientific
outputs are seeded. All reads, publisher archive witnesses and extracted read
checksums match across platforms; every sample has nonzero native mapping.
Counts, normalized counts, VST and edge exports are byte-identical. The DE table
has 13 differing numeric cells, with maximum absolute difference 3.1e-15. This is
a descriptive observation, not a new tolerance or independent parity claim.

The shared helper inventories nonignored compiler sources, including new source
files and compiler configuration. Ignored generated vendor FASTQ/reports cannot
change source identity; legitimate tracked fixtures still do. An unpacked tree can
supply an explicit frozen inventory through the helper API. Run the normal probes
from a checkout, with fresh project directories:

```sh
python3 validation/real-data-smoke/run_probe.py target/release/rnaa \
  /path/to/pinned-reference /path/to/fresh-project \
  --source sra --extractor /path/to/xsra
```

Omit the final options for the original FASTQ workflow. The separately installed
extractor and pinned reference requirements remain explicit. Larger archives/
histories, combined scale/resource contention, migration and power-loss
qualification remain open in the [roadmap](../../docs/improvement-roadmap.md). These small public probes supplement
the independent scientific fixtures and controlled failure/restart tests.


## Published dependency upgrade, with owned preprocessing

[The 2026-11-13 upgrade record](stable-dependencies-qualification.json) qualifies
release-profile binaries with `rsdeseq2 0.5.0`, the published `fasterp 0.3.0` plus
RNAA's bounded adapter (`0.3.0+rnaa.1`), and the stable dependency update. A fresh
four-sample public SRA run passes live discovery/download, real extraction,
preprocessing, native HDF5 counts/DE/correlation, explicit contrast, strict
export/survey, doctor and unchanged reuse of all 19 selected heads on macOS/Linux
ARM64. Ten initial numerical/preprocessing producer manifests are authenticated;
private empty stores prevent inherited result reuse from satisfying the run.
Preprocessing accounts for every original read, and quantification consumes exactly
the passing reads. Read-only count views use actual macOS reflinks and Linux copy
fallback on independent inodes.

The reports share one set of 585 compiler-input hashes. Input archives, extracted
and preprocessed reads, count/normalized/VST exports and the 10,000-edge network
are byte-identical between these two runs. DE differs in 70 numeric cells, with
maximum absolute difference `8.881784197001252e-16`; the record preserves this
observation without adding or widening a tolerance. This is one small single-end
cohort; large/combined/history, retained migration, other platforms and general
scientific parity still require separate evidence.

The reusable helper supports this path with `--source sra --extractor PATH
--preprocess`; the default keeps preprocessing disabled for the earlier workflow.
Historical records retain their original engine/source/helper identities.

## Count and analysis view publication

[The analysis-view qualification](analysis-views-qualification.json) follows the
unreleased count/DE/correlation view implementation through fresh release builds
on macOS/Linux ARM64. A public four-sample SRA workflow includes native preprocessing,
counts, normalization/DE, top-k correlation, an explicit contrast, strict export/
survey, doctor, unchanged reuse of all 19 selected heads and applied shared GC.
Ten initial native producer manifests are authenticated on each platform. Empty
private stores rule out inherited numerical result reuse.

Each project has 17 verified numerical views over 13 distinct global blobs: four
count views, nine current/retained DE payloads and four correlation payloads,
including the selected matrix. Every file has a verified checksum, read-only
independent inode, actual recorded clone/copy method and committed generation
owner. Collection retains all 13 blobs with their 17 file owners. Actual methods
are macOS reflinks and Linux verified copies. The first Linux attempt exhausted
its unchanged working-disk allowance; a fresh retry used the same release binary
after unused debug build products were cleared. The record preserves that history.

Scientific export hashes on each platform match the earlier qualified `rsdeseq2
0.5.0` run. Cross-platform counts/normalization/VST/network exports are byte-identical;
DE has 70 differing numeric cells, maximum absolute difference
`8.881784197001252e-16`. These are observations, not new acceptance tolerances.
This is one small single-end top-k workflow. Release-profile coverage of other modes,
larger combined/cohort/history allocations, retained migration, remaining input/
reference payload views, source-independent authority and power-loss behavior stay
open. Controlled tests cover dense/threshold/modules, cross-project use, older
private-selection compatibility, corruption, cancellation and failed publication.
