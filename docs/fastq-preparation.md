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
streaming reservation cannot grow, preprocessing releases it, reserves the
observed shape and reads the input once more. Each attempt writes compressed
outputs into an unpublished directory. Completed inputs are authenticated
before the outputs are moved into place.
Quantification and preprocessing both normalize decoded input in memory.
Extraction validates that its own output uses plain, LF-terminated FASTQ.

Healthy cache reuse precedes heavy preparation, so lowering a resource limit does
not invalidate an existing scientific result. Execution bounds and counters
are reported alongside the scientific inputs and settings.

## Trimming engine

RNAA uses `fasterp::Run`, which applies fastp 1.4.0's trimming and filtering.
RNAA's options are quality trimming from the 3' end (`--cut_tail`, mean
quality 20 in windows of 4) and polyG trimming, and otherwise fastp's defaults.
Adapters in single-end reads are detected from the first 262,144 reads or 39.6
million bases. This needs at least 10,000 reads. Paired adapters are found from
the overlap of the mates. Duplication is evaluated only when the QC gate sets
`max_duplication_rate`.

One thread per mate decodes and checks records and passes them to fasterp in
blocks of whole records. fasterp processes one batch of 2 MiB at a time on its
worker threads, and the calling thread hands trimmed records to the gzip
writers. All queues are bounded, so memory does not grow with the library. It
grows with the longest record, with the read length through per-cycle
statistics (about 2 KiB per base), and for single-end input with the reads held
for adapter detection, at most about 100 MiB for typical reads. An error on
either side ends the other, and all threads join before preprocessing returns.

The stored report keeps fasterp's summary, filtering counts, adapter counts and
insert sizes. All counts are reads, so a pair counts twice. The per-cycle curves
are left out because they grow with the read length.
