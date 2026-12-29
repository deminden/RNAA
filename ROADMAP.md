# RNAA roadmap

## Next

- Keep the project catalog on a local disk and the large files on shared storage, for clusters. Results are published with hard
  links and locks that expect one filesystem, so this needs another way to publish. The queue covers counting already.
- Isoform switches from whole bootstrap samples: the change of each share in every draw of a contrast, from the kept classes.

## RNAA 0.14.0

- Draw bootstraps when an analysis needs them, from small files that every run keeps. [Genes and isoforms](docs/guide.md#genes-and-isoforms)
- Count alike on any number of threads, and keep a queue at work when nodes or single runs fail. [Queue](docs/queue.md)
- Look up many runs in seconds, and share one reference between projects without copies. [References](docs/shared-references.md)

## RNAA 0.13.0

- Count with many batch jobs from one list. [Queue](docs/queue.md)
- Test transcripts and their usage beside genes, with the uncertainty from bootstraps. [Genes and isoforms](docs/guide.md#genes-and-isoforms)
- Simpler tuning: `--connections` and `--cpu-threads`, with connections found by measuring.
- Say which assays and contrasts need care. [Assays](docs/non-standard-assays.md)

## RNAA 0.12.0

- Keep long unattended runs going: leave out accessions that cannot be used, take the other source if one refuses, and repair a damaged
  catalog. [Counts of many runs](docs/operations.md#counts-of-many-runs)
- Say early what cannot succeed: `--dry-run`, designs that cannot be fitted, and what a command waits for.
  [Designs with many groups](docs/model-designs.md#designs-with-many-groups)

## RNAA 0.11.0

- Make it easy to download and count at the same time, on many runs and a limited disk, and show idle time.
  [Counts of many runs](docs/operations.md#counts-of-many-runs)
- Report filters without effect, remove inputs that were added by mistake, and check metadata tables when they are added.
  [Filters](docs/metadata-refresh.md#filters)

## RNAA 0.10.0

- Read SRA archives without another program, on several threads, and use Rust libraries in place of C
  ones. SQLite stays. [Archives](docs/sra-extraction.md)
- Correct library layouts that disagree with the reads, if a setting allows it.
  [Layout conflicts](docs/sra-extraction.md#layout-conflicts)

## RNAA 0.9.0

- Run many projects on a cluster: failure classes and exit codes for scripts, one
  reference for all projects, results under fixed names, and short logs.
  [Shared references](docs/shared-references.md)
- Need less disk space and time: trim archive reads while they are decoded, and use idle
  connections for large files. [Disk space](docs/sra-extraction.md#disk-space)
- Use more data: archives of aligned reads, archives with incomplete spots, and FASTQ files
  that are already on disk.

## RNAA 0.8.1

- Quantify runs whose two mates are stored one after the other in one stream,
  with a check that they pair up.
  [Joined mates](docs/sra-extraction.md#joined-mates)

## RNAA 0.8.0

- Count the fragments that belong to a single gene, by library orientation, in
  the same mapping pass.
  [Unique counts](docs/operations.md#unique-counts-by-orientation)

## RNAA 0.7.1

- Test pathways of co-expression modules with fgsea's multilevel method, which
  resolves small p-values.
  [Module enrichment](docs/module-enrichment.md#which-enrichment-to-read)

## RNAA 0.7.0

- Process large public cohorts on a cluster without workarounds: several
  connections per file, faster archive extraction, realistic memory estimates
  and no fixed size limits.
- Quantify with the faster engine of kallistors 0.8.
  [New engine](docs/adr/0073-use-the-reusing-quantification-engine.md)
- Keep only annotated transcripts in the GENCODE presets.
  [Preset references](docs/adr/0071-preset-references-follow-their-annotation.md)

## RNAA 0.6.3

- Warn when statistics can be wrong and say what to do.
  [Reading the warnings](docs/model-designs.md#warnings-about-a-fit)

## RNAA 0.6.2

- Keep trimmed reads, references and counts across releases that leave their
  engines alone. [Count identity](docs/adr/0068-keep-counts-across-releases.md)
- Describe every command and option in `--help`, and say what to do next when a
  command cannot run.

## RNAA 0.6.1

- Fit wide designs. The 101-coefficient model passes with rsdeseq2 0.11.0.
  [Wide-fit results](bench/baselines/2026-12-23-rsdeseq2-0.11.0-wide-de-macos-arm64.json)

## RNAA 0.6.0

- Take every dependency from crates.io and prepare the workspace crates for
  publication. [Release guide](docs/releasing.md#cratesio)
- Trim with the fasterp library, including adapters in single-end reads.
  [Preprocessing engine](docs/adr/0067-use-the-fasterp-library-api.md)
- Quantify cohorts of small runs at least four times faster on macOS.
  [Digests and write order](docs/adr/0066-keep-file-digests-and-order-writes.md)

## RNAA 0.5.0

- Keep the 200-library preprocessing and quantification workflow within
  its admitted memory. The paired replay reduced median stage time from
  44.23 to 40.00 seconds. The six-command median fell from 97.47 to 93.12
  seconds. [Workflow qualification](review/reports/WP6.md#qualify-buffered-workflows-on-both-pinned-cohorts)
- Keep fresh archive downloads to one SHA-256 pass on APFS and supported
  journaled HFS+ paths. The installed-file digest verifies resumed archives
  and inconclusive write proofs. [Archive verification](review/reports/WP1.md#qualify-journaled-hfs-archive-verification-in-the-download-cli)
- Qualify each release against independent R references and reproduce all 45
  tiny-workflow table digests. [Scientific validation](validation/scientific/README.md)
- Share one Kallistors index across compatible worker waves. The pinned
  200-library replay completed with one load and preserved all 600 numerical
  and trimmed-read payload digests. [Index retention](review/reports/WP1.md#replay-index-retention-on-the-pinned-200-library-cohort)

## Follow-up

- Report the reads of each gene that belong to it alone, split by orientation.
- Physical power-loss qualification is deferred. The ext4 replay exercised
  all 14 copy and collection handoffs. [Block replay](review/reports/WP6.md#replay-shared-storage-after-losing-unflushed-block-writes)
  · [Power-loss fixture](validation/shared-storage-durability/README.md)

[Benchmark guide](bench/README.md) · [Work-package evidence](review/reports/SUMMARY.md)
· [Release gates](docs/releasing.md)
