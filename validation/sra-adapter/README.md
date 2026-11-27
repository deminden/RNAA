# xsra adapter qualification

The historical [standalone qualification record](qualification.json) covers
qualified xsra 0.2.29 binaries on macOS and Linux ARM64. It records source
digests, publisher FASTQ checksums, normalized read digests, sampled RSS,
and process ownership during abrupt shutdown. Its paired and single-end
cases compare every sequence and quality against ENA. It also records the
refusal of an archive whose output contains unsupported quality bytes.

The standalone extraction command was retired in RNAA 0.4. The current
qualification example publishes through the project catalog. The archived
standalone crash probe requires the binary identified in the historical
record. The current restart probe is documented below.

## Owned library workflow

The [owned qualification record](owned-qualification.json) identifies the source
and binaries for the project-backed producer. To reproduce the positive and
negative cases and second-attempt reuse with the pinned public datasets:

```sh
cargo build --release --locked -p rnaa-bench
python3 validation/sra-adapter/owned_probe.py \
  ./target/release/rnaa-bench /path/to/xsra \
  /path/to/checked-public-data /new/private/owned-prefix
```

The data directory contains `ACCESSION.sra` archives and `ena-ACCESSION.fastq.gz`
or paired `ena-ACCESSION_1.fastq.gz` / `_2.fastq.gz` files listed above. Archive
SHA-256 and ENA publisher MD5 are checked before accepting comparisons. The helper
checks separate archive/read producers, sealed lineage, completed state and reuse
without creating another extraction generation. Projects and raw logs stay local.
The probe seeds a synthetic download generation before running extraction.
For actual process death and the unchanged 45-second lease:

```sh
python3 validation/sra-adapter/owned_restart_probe.py \
  ./target/release/rnaa-bench /path/to/xsra \
  /path/to/SRR1574235.sra /new/private/owned-restart-project
```

That probe kills the parent after decoded FASTQ output, checks guardian/native
shutdown and released writer/maintenance exclusion, refuses a premature restart,
then observes interrupted/abandoned work and a fresh committed result after the
real lease expires. It never shortens the lease or changes the clock. Catalog
inspection runs before the controlled pause or after owner death. The final
persisted heartbeat determines expiry, so a late renewal is also honored; a paused
writer cannot strand the probe on its WAL lock. Failed diagnostic projects are
retained separately.

This qualifies the library publication/cache/restart boundary, not normal CLI
SRA routing, count recovery, whole-command recovery, retention or larger archives.

## Normal CLI qualification

[The public CLI record](../cli/README.md) contains passing release-profile checks
on macOS ARM64 and Ubuntu ARM64 with exact source/binary/helper identities.

The normal CLI probe creates fresh projects and seeds only resolved remote-file
descriptors. Download, extraction, preprocessing and count generations are created
by the actual commands; no result or producer generation is seeded. Run it with a
release-built CLI and the same pinned public data directory described above:

```sh
cargo build --release --locked --all-features -p rnaa
python3 validation/sra-adapter/cli_probe.py \
  ./target/release/rnaa /path/to/xsra /path/to/checked-public-data /new/private/cli-prefix
```

The single case uses raw counts; the paired case enables native preprocessing.
Both compare every extracted record with ENA before pruning reads. They then
select a byte-identical archive alias at a one-CPU/one-byte execution budget,
verify unchanged count/read heads without decoding and check current lineage.
The single case also refuses a changed count request under those caps, then
restores capacity and reconstructs physical reads/counts. The negative case
requires the specific unsupported-quality error and preserves the verified archive.

The JSON report records compiler-related file hashes, tool/binary/helper identities,
checks and log digests without local paths. Compiler inputs and helpers must stay
unchanged while it runs. The reference is constructed from a small set of ENA
reads to exercise native execution; these counts have no biological interpretation.
This probe does not resolve accessions, run cohort analysis, test large archives
or replace the separate process-death and independent scientific reference gates.
