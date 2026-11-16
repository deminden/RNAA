# Optimized input-view qualification

[The machine-readable record](input-views-qualification.json) binds the same 740
compiler inputs to independently preserved optimized macOS and Linux ARM64
executables. It qualifies fresh input publication and explicit retained migration
after the preceding full-platform checks. Later evidence, helper and packaging
inventory changes preserve those compiler inputs and have separate final checks.

Each platform uses twelve fresh projects: single/paired deterministic FASTQ and
single/paired public SRA, each with a private baseline and two projects sharing a
new store. Twelve current native quantifications and six shared count attachments
cover untrimmed and trimmed inputs. Every corresponding scientific request and
read/HDF5 payload matches within the platform. All eighteen quantification
generations, including the earlier untrimmed SRA results, were independently
inventoried. Native trimming runs in every fresh project. The second shared
project explicitly adopts matching counts rather than claiming another native fit.

Real `xsra 0.2.29` extracts public single-end `SRR12999707` and paired-end
`SRR10664993`. Every extracted sequence and quality agrees with publisher-verified
ENA FASTQ: 89,234 single-end records and 430 records per paired mate, in each of
the three routes. References are synthetic, built from the first 32 ENA reads;
resolved descriptors are seeded. This is separate from the
[live-service public SRA cohort](../cli/sra-cohort-qualification.json) and does not
establish biological accuracy or production scale.

The workflows also verify:

- Independent read-only one-link local/global inodes, complete typed groups and
  private manifests/QC reports.
- One-CPU native preprocessing and count publication after real SRA decoding.
- Healthy repeats preserving heads, seals and inodes without HTTP requests.
- A download blocked on an actual blob lock, stopped at an observed zero-CPU
  control frame under 4 MiB of claimed memory, then terminated with `SIGKILL`.
  No shared incoming bytes or owners existed before all locks were acquired.
  Retrying after the real lease expired completed the native workflow. Neither
  the clock nor lease catalog was edited.
- Trash/restore preserving owners; verified purge releasing exactly fourteen
  input owners across the four shared cases while peer files and cached counts
  remain usable. Every project finishes with zero live resource reservations.
- Two fresh projects from each platform's authentic published 0.3.1 binary,
  producing native single/paired raw and trimmed FASTQ. Explicit migration of six
  files preserves all original scientific rows, requests, registries, heads,
  payload checksums and seals. Repeated apply, global collection and verified
  lineage pass without claiming equivalence to the current numerical engines.
- Separate migration of eight current-producer real-SRA archive, extracted and
  trimmed files. Original science and seals remain intact; count reuse with the
  fixture HTTP server stopped creates no new attempts. This does not claim SRA
  extraction support in the historical published release.

The first macOS fixture attempt incorrectly marked both paired downloads as
generic FASTQ. RNAA refused the incomplete group before download. Its inputs,
acceptance record and raw logs were preserved; explicit mate roles were corrected
in a new fixture manifest and the entire workflow rerun. No product code or
acceptance assertion was changed.

## Reproduce

Use Python 3.11+, a verified optimized all-feature locked current executable, the
preserved published 0.3.1 executable for the same platform, and the exact qualified
`xsra 0.2.29` binary. The primary probe checks its platform-specific executable
hash; rebuilding that tool with a different compiler is separate qualification.
Keep projects, local receipts and downloaded data outside the source checkout.
Use fresh output prefixes: both probes preserve existing outputs, including failed
attempts. They create and migrate their own disposable projects; never substitute
an operator's production project.

Download and retain the following publisher data. Preserve the shown SRA filenames.
The fixture preparer verifies pinned bytes/hashes before creating its directory.

| Input | Publisher location |
| --- | --- |
| `SRR12999707.sra` | [NCBI archive](https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR12999707/SRR12999707) |
| `SRR12999707.fastq.gz` | [ENA single-end reads](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR129/007/SRR12999707/SRR12999707.fastq.gz) |
| `SRR10664993.sra` | [NCBI archive](https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR10664993/SRR10664993) |
| `SRR10664993_1.fastq.gz` | [ENA mate 1](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR106/093/SRR10664993/SRR10664993_1.fastq.gz) |
| `SRR10664993_2.fastq.gz` | [ENA mate 2](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR106/093/SRR10664993/SRR10664993_2.fastq.gz) |

```sh
python3 validation/retained-views/input_fixtures.py \
  --sra-single /work/data/SRR12999707.sra \
  --ena-single /work/data/SRR12999707.fastq.gz \
  --sra-paired /work/data/SRR10664993.sra \
  --ena-paired-1 /work/data/SRR10664993_1.fastq.gz \
  --ena-paired-2 /work/data/SRR10664993_2.fastq.gz \
  --output /work/input-fixtures
python3 validation/retained-views/input_probe.py \
  --repo . --binary /work/current-rnaa \
  --build-receipt /work/current-build.json \
  --producer-oracle /work/published-producer-oracle.json \
  --tool /work/xsra --fixtures /work/input-fixtures/manifest.json \
  --prefix /work/input-probe
python3 validation/retained-views/input_migration_probe.py \
  --repo . --qualification-prefix /work/input-probe \
  --build-receipt /work/current-build.json --prefix /work/input-retained
```

The current build receipt records `binary`, `binary_sha256`, `source_unchanged`
and `source_manifest_sha256` from an actually verified frozen-source build. The
producer oracle's `producer` object identifies the authentic published binary
with `published_binary`, `binary_sha256`, `producer_type` (exactly
`authentic published 0.3.1 release binary`), original tag commit, original engines,
source archive hash and lockfile hash. Keep complete build/source provenance with
both receipts. The shareable record includes approved identity fields; raw local
paths, databases, logs and original snapshots remain private.

Resource estimates remain cooperative, not hard allocator/RSS or filesystem
quotas. Large histories, combined workloads, throughput, complete source-independent
cache authority, original pruning, unsupported representations, remaining
initial/global admission, long-native cancellation, optional VDB, other platforms
and actual physical power loss remain open. A passing small workflow cannot close
the full improvement plan.
