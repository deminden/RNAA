# FASTQ preparation and native preprocessing bounds

Download validation, preprocessing and quantification share FASTQ layout and
record validation. They require regular files, complete lane groups and matching
mate identifiers and counts. Duplicate paths and mixed raw and trimmed inputs
are rejected. Validation covers every gzip member and its footer. Source
witnesses bind the inputs before processing and are checked before publication.

Fresh preprocessing writes trimmed reads directly as `.fastq.gz`. RNAA
continues to read plain trimmed FASTQ recorded by earlier generations. FASTQ
retention applies after quantification, including when preprocessing wrote a
compressed file for temporary use.

## Decoded limits and streaming

All size settings below are MiB in `[quant]`:

| Setting | Default | Contract |
| --- | --- | --- |
| `fastq_max_line_mb` | 1 | Positive limit for each decoded line, including its terminator. |
| `fastq_max_decoded_mb` | 0 | Total decoded wire bytes across all mates/lanes; 0 disables this cap. |
| `preprocess_max_input_mb` | 1024 | Additional aggregate decoded cap for preprocessing; 0 disables this component. |

`--preprocess-max-mb` sets the last value. Its aggregate decoded meaning replaces
the previous per-file encoded-size check. If both aggregate caps are configured,
preprocessing applies their minimum. Checked conversions reject overflow. Line
reading is bounded before allocation; a huge unterminated line cannot bypass the cap.

Quantification normally validates FASTQ during mapping. It forwards complete
LF records from the decoder buffer and normalizes CRLF or incomplete lines
in bounded memory. The decoder reads each lane through its captured SHA-256
witness and checks the consumed bytes at EOF before accepting lane totals.
Paired lanes must also match in record count and ordered read identifiers
before results can publish. The execution summary distinguishes decoded wire
bytes from normalized LF bytes.

Quantification starts with an allowance based on mapper batch limits. If
the reservation cannot grow while the decoder stays open, quantification
can release its claim and retry once. The retry reserves the observed
read prefix before reopening the inputs. A later record can grow the
reservation before it reaches the mapper. Both attempts enforce the
configured line and aggregate byte limits.

Preprocessing streams verified lanes into fasterp, including mixed codecs,
CRLF and a missing final newline. It grows its streaming allowance before
passing larger records or more decoded bytes to the engine. If the
streaming reservation cannot grow, preprocessing can reserve the observed
prefix and retry with a single compact batch. Each attempt writes compressed
outputs into an unpublished directory. Completed inputs are authenticated
before the outputs are moved into place.
Quantification and preprocessing both normalize decoded input in memory.
Extraction validates that its own output uses plain, LF-terminated FASTQ.

Healthy cache reuse precedes heavy preparation, so lowering a resource limit does
not invalidate an existing scientific result. Execution bounds and counters
are reported alongside the scientific inputs and settings.

## Native work window

RNAA uses `fasterp::process_readers_to_gzip_with_window`. Parallel preprocessing
uses 256 KiB batches in its standard window and 64 KiB batches in its compact
window. At most `threads + 1` batches are in flight. An input
batch obtains a credit before allocation and holds it through queueing, worker
execution and ordered-result merging. An early slow batch therefore cannot allow
the pending-results map to grow beyond the same window. Payloads drop before
their credit is returned. One paired fragment is read together, so unequal mate
lengths do not accumulate independent decoder carryover.

Each batch buffer can exceed its target by one admitted complete record.
The reader enforces decoded byte, record count and record size bounds. The
checked lane reader can forward several complete records in one buffer.
Options are validated before output creation. Scoped producer, worker and
merger threads join on exit. Errors and panics cancel blocked credit
acquisition. Execution reports expose options and peak and active credits.
Successful completion has zero active credits.

The window bounds payload lifetime, not all engine allocations or process RSS.
Filter state, output/compression buffers, index allocations and other producers
need their own measured phase estimates. CLI preprocessing reserves capture
and each engine attempt from the shared pool. See
[resource reservation integration](resource-reservations.md).

## Verification

FASTQ unit tests cover exact wire and normalized counts, aggregate compressed lanes,
line limits, source mutation and changes beyond the admitted shape, cancellation and
corrupt gzip footers. Native tests compare serial and parallel
single/paired output and QC, exercise CRLF/multiple gzip members, hold a reordered
result's credit, and bound producer/writer failure shutdown in child processes.
CLI tests reject aggregate groups, allow them after raising limits, and preserve
healthy cached heads/attempts after limits are lowered again.
