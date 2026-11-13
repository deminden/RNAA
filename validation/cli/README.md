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
