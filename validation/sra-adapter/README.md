# xsra adapter qualification

The [qualification record](qualification.json) covers the standalone admitted
adapter and qualified `xsra 0.2.29` binaries on macOS/Linux ARM64. It does not close
[workflow integration](../../docs/sra-extraction.md), owned stage restart/recovery,
other archive layouts or large-archive memory qualification.

Public archive sources and digests, ENA gzip checksums, decoded hashes, tool/binary
identities and observed child RSS are recorded. Source archives, downloaded FASTQ,
local build tools and generated output are not repository/release contents.

The positive cases compare every sequence and quality, with exact record counts,
mate order and normalized IDs: SRR1574235 (672,164 single reads) and SRR10664993
(430 pairs). The adapter refuses SRR5150787 under the qualified tool because its
output contains unsupported quality bytes; it does not repair those bytes.

Build/install the separately qualified tool using its upstream instructions, then
build the adapter example from the complete RNAA source:

```sh
cargo build --release --locked --all-features -p rnaa-stages --example extract_archive
./target/release/examples/extract_archive /path/to/xsra /path/to/verified.sra /new/private/output-root single
```

Use `paired` for a paired archive. The output root must exist or be newly created;
its per-run extraction directory must be fresh. This developer example creates
private adapter outputs, not a project catalog or published analysis.

Download the matching ENA gzip file(s) using the record's URLs and verify its
publisher MD5 while comparing all records:

```sh
python3 validation/sra-adapter/compare.py \
  --normalized /new/private/output-root/extract/RUN1/RUN1.fastq \
  --ena /path/to/SRR1574235.fastq.gz \
  --md5 d6e9d8b8f32ceffb0782950a10201aee --reads 672164
```

For pairs, pass both normalized paths, both ENA gzip paths and both MD5s in mate
order; use `--reads 430` for SRR10664993. The helper fails on any sequence, quality,
count, normalized-ID or input-checksum discrepancy. Its JSON output contains no
local directory paths. Changes to decoding or tool identity require fresh evidence;
old records must not be relabeled as measurements of new code.

The guarded adapter also qualifies actual parent SIGKILL and inherited ownership
with the same single-read archive on both platforms:

```sh
python3 validation/sra-adapter/crash_probe.py \
  ./target/release/examples/extract_archive /path/to/xsra \
  /path/to/SRR1574235.sra /new/private/crash-prefix
```

Each case creates a fresh output root. The probe waits for decoded output, then freezes the process tree from
its owned root downward before sending signals, keeping ancestor PIDs unreaped
while discovering/stopping descendants. It checks no success manifest is produced.
Its deliberate second case kills both supervisors, proves the stopped native tool
alone retains the owner lock, then explicitly terminates it and checks the lock
becomes recoverable. This is ownership retention under double supervisor loss,
not automatic recovery after both supervisors have died. Private diagnostic
directories, including frozen copies from abrupt death, remain for inspection.

Offline tests additionally cover cleanup pins, delayed startup/shutdown, a
concurrent pre-exec lifeline copy, cancellation, output backpressure, memory and
deadline refusal, and repeated short-process RSS/exit races. The record documents
an earlier macOS inspection-race refusal and fresh results after its bounded fix.

Core process/fork checks and external-tool adapter cases run in dedicated
integration test executables, separate from catalog/pin unit tests. Adapter
failure cases wait a bounded interval for actual native ownership to drain,
while corrupt/missing ownership proof remains an immediate error. A controlled inherited-blob-pin handoff reproduces
the legitimate busy-restore interval before child exec; existing immediate GC
assertions remain unchanged in their intended test context.
