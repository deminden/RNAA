# SRA extraction implementation status

The `rnaa-stages` library now implements the `Extractor` trait through an admitted
`xsra` adapter. The normal `rnaa quant` / `rnaa run` workflow does **not yet route
SRA-only runs through it**. Owned extraction generations, archive-to-FASTQ lineage,
recovery/retention, cache selection and `doctor` integration remain required before
that fallback is enabled. The native VDB skeleton remains deferred until the
wrapper is stable, as specified in the development plan.

Default FASTQ workflows retain their linked-library requirements. The adapter
requires an explicitly installed `xsra 0.2.29` executable; RNAA does not install or
bundle it. Building that tool can require its own C/C++/CMake prerequisites.

## Adapter contract

The caller supplies one SHA-256/size-witnessed local SRA **file**, a declared
single/paired layout, a fresh private attempt root, an `ExecutionResources` context
and an ownership/cancellation callback. There is no accession lookup, archive
path discovery or adoption of files by name. Existing attempt output directories
are refused. Outputs are private artifacts until the caller seals and commits a
complete scientific generation; an adapter success manifest alone is not publication.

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

## Execution and capacity

Defaults are a 24-hour whole-adapter deadline, 1 MiB line limit, 64 GiB output cap
and a 512 MiB child-memory allowance. Freeze/probe/stream phases use separate
claims. Streaming reserves two nominal CPUs (extractor and supervisor), child
memory plus `16 × line_limit + 16 MiB` for parent parsing, and a 16 MiB output
window plus 4 MiB of metadata writes. The output cap is not reserved up front.
Promised bytes shrink only after visible writes; growth must be admitted before
writing the next window. A refused growth stops the child and leaves no success
manifest. The frozen archive/executable copies have their own exact disk promise.

Linux/macOS supervision uses nonblocking bounded pipes, a 64 KiB diagnostic/control
capture cap, sampled child RSS, cancellation and the deadline. Sampled RSS refusal
is not an operating-system hard memory ceiling. The child process group is stopped
and the child joined on cooperative failure; an exited PID stays reserved until
group shutdown to avoid signaling a reused identifier.

**Abrupt death of the RNAA parent is not yet a qualified subprocess-lifetime or
restart guarantee.** The workflow integration must resolve ownership/reservation
lifetimes across that boundary on both platforms before enabling SRA fallback.
Archive types needing unavailable auxiliary data, irregular biological layouts,
missing qualities and other xsra limitations are not silently approximated.

## Evidence

[Adapter qualification](../validation/sra-adapter/README.md) records real single-end
and paired archives compared record for record against publisher-checked ENA FASTQ.
Offline tests additionally exercise malformed/incomplete records, source mutation,
output/capacity refusal, cancellation after child startup, diagnostic flooding and
inherited pipe writers. These are adapter gates, not evidence that the unfinished
CLI fallback or all SRA layouts are ready.
