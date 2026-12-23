# RNAA roadmap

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

- Qualify wider DE models when the Cox–Reid numerical fix ships. The 16-batch
  Wald replay passes with rsdeseq2 0.8.0. The 101-coefficient model reaches the
  determinant range limit. [Wide-fit results](bench/baselines/2026-12-02-rsdeseq2-0.8.0-wide-de-macos-arm64.json)
- Physical power-loss qualification is deferred. The ext4 replay exercised
  all 14 copy and collection handoffs. [Block replay](review/reports/WP6.md#replay-shared-storage-after-losing-unflushed-block-writes)
  · [Power-loss fixture](validation/shared-storage-durability/README.md)

[Benchmark guide](bench/README.md) · [Work-package evidence](review/reports/SUMMARY.md)
· [Release gates](docs/releasing.md)
