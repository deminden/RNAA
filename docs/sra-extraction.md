# SRA extraction implementation status

The `rnaa-stages` library now implements the `Extractor` trait through an admitted
`xsra` adapter. The normal `rnaa quant` / `rnaa run` workflow does **not yet route
SRA-only runs through it**. The library's `extract_owned` now publishes distinct
extraction generations with archive lineage, fenced job completion and verified
cache selection. Scheduler/source integration, count recovery, retention and
`doctor` integration remain required before that fallback is enabled. The native VDB skeleton remains deferred until the
wrapper is stable, as specified in the development plan.

Default FASTQ workflows retain their linked-library requirements. The adapter
requires an explicitly installed `xsra 0.2.29` executable; RNAA does not install or
bundle it. Building that tool can require its own C/C++/CMake prerequisites.

## Adapter contract

The caller supplies one SHA-256/size-witnessed local SRA **file**, a declared
single/paired layout, fresh private extraction paths, an `ExecutionResources` context
and an ownership/cancellation callback. There is no accession lookup, archive
path discovery or adoption of files by name. Existing attempt output directories
are refused. Outputs are private artifacts until the caller seals and commits a
complete scientific generation; an adapter success manifest alone is not publication.

Embedding programs dispatch the internal guardian before normal startup; the RNAA
binary and qualification example already do this. A library caller can supply an
explicit `GuardianLaunch`. Direct adapter callers must pass owning generation
pins through `with_keepalive`. `extract_owned` automatically passes both the job's
writer exclusion and generation-store pin to the guardian/native tool. Their
inherited locks protect the run and maintenance boundary after parent death.

The executable and archive are copied through verified readers into temporary
private files before execution. VDB settings disable remote/site/user repositories;
the command receives an existing local archive, not an accession. This is tool
configuration, not an operating-system network isolation boundary. Frozen input and
executable digests are recorded, and their original sources are checked again before
success. Temporary archive/tool/settings copies are removed on normal completion.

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

`extract_owned` consumes an `extract` job lease on the same `run:ID` resource used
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

Per-run metadata is sized with scalar catalog queries before decoding. Its admitted
allowance is held across preparation, extraction, sealing and commit; active phases
have separate CPU claims. Growing metadata/tree reads are refused under the admitted
limits. These cooperative estimates still need large-history qualification.

Cache lookup requires the currently installed executable's exact SHA-256, even
when decoding can be skipped. Missing tools are an error; a changed executable
cannot reuse a previous executable's request. Exact archive-byte aliases can reuse
the original immutable result through a verified use-time binding to the current
archive producer. Execution caps, line limits and timeouts are operational settings:
they do not invalidate completed identical output or cap a cache hit. Pruned or
missing output cannot satisfy this extraction API's physical FASTQ requirement.

Run states are stored as text, so the new extraction states need no schema rewrite.
Existing projects reopen without data migration. Older binaries that do not know
these labels cannot safely manage projects containing them; do not downgrade an
active extraction project. `lineage --group extract` can inspect its provenance.

The developer example's `--owned` mode seeds a witnessed archive into a synthetic
download generation and exercises this library workflow. It is separate from
normal CLI scheduling and is not evidence of whole-command SRA recovery.

## Execution and capacity

Defaults are a 24-hour whole-adapter deadline, 1 MiB line limit, 64 GiB output cap
and a 512 MiB child-memory allowance. Freeze/probe/stream phases use separate
claims. Probing/streaming reserve three nominal CPUs (extractor, guardian and
parent), child memory plus a separate 32 MiB guardian allowance. Probing adds
1 MiB for control parsing; streaming adds `16 × line_limit + 16 MiB` for parent
parsing and a 16 MiB output
window plus 4 MiB of metadata writes. The output cap is not reserved up front.
Promised bytes shrink only after visible writes; growth must be admitted before
writing the next window. A refused growth stops the child and leaves no success
manifest. The frozen archive/executable copies have their own exact disk promise.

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
qualified for the recorded xsra binaries on both platforms. **Actual CLI workflow
restart, count recovery and automatic SRA routing remain unfinished.** Abrupt parent
death can also leave frozen copies in its private attempt for later owned cleanup.
Archive types needing unavailable auxiliary data, irregular biological layouts,
missing qualities and other xsra limitations are not silently approximated.

## Evidence

[Adapter qualification](../validation/sra-adapter/README.md) records real single-end
and paired archives compared record for record against publisher-checked ENA FASTQ.
Offline tests additionally exercise malformed/incomplete records, source mutation,
output/capacity refusal, cancellation after child startup, diagnostic flooding and
inherited pipe writers. These are adapter gates, not evidence that the unfinished
CLI fallback or all SRA layouts are ready.
