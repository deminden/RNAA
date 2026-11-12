# Correlation gene selection

Fresh filtered correlation uses separate `corr.selection-inspect` and `corr.select`
claims. Healthy scientific reuse is checked first. An empty gene set or `all`
passes the matrix path through without opening a selection claim; adjustment
performs its later validation.

Use `--geneset biotype:protein_coding` to select one exact, case-sensitive gene
biotype. Other supported forms are `all`, `topvar:N`, `mean_gt:X`, `genes:PATH`
and `regex:PATTERN`. Surrounding specification/value whitespace is trimmed;
an empty biotype is an error. Biotype selection preserves source row order,
original identifiers, sample order and numerical values. Missing/blank biotypes
do not match. As with other filtered correlation requests, fewer than two selected
genes is an error for a matrix with at least two rows; the CLI requires at least
two genes for correlation. A single-row library input may pass through only
when its biotype matches; an unmatched row is an error.

The CLI uses the selected reference's witnessed annotation table for native and
external matrices. It takes precedence over embedded HDF5 annotations. The table
must have exactly one `gene_id` and one `gene_biotype` column; `gene_name` is not
required for selection. Annotation lookup follows correlation's existing policy:
trim identifiers, ignore the suffix starting at `|`, remove numeric version
suffixes while preserving `_PAR_Y`, and keep the first row for each normalized
identifier. Matching never rewrites the output identifiers. Direct library callers
may supply a witnessed table with `preflight_gene_selection_annotated_checked`;
without one, native HDF5 matrices must contain embedded per-row biotypes. Text
matrices require an explicit annotation table for this selector.

Inspection reserves one CPU, a 64 MiB baseline plus native index memory, and a
complete temporary copy for HDF5 inputs larger than 16 MiB. It scans matrix dimensions, decoded header,
record and identifier sizes with fixed buffers, without retaining a CSV row or
gene set. Gene-list inspection counts potential lines while verifying the source.
Biotype inspection authenticates and measures the annotation table with fixed
buffers, or reads embedded string-offset bounds without decoding the fields.
The plan retains scalar sizes and file witnesses, including the exact source
selection specification; it retains no decoded identifiers or compiled regex.

After releasing inspection, execution reserves one CPU, estimated working memory
and the future selected-table bytes together. Waits keep no earlier CPU or memory
claim. The `correlation-selection-v1` event records the allowance. Estimates cover
identifier uniqueness tracking, retained row positions/digests, parser/formatting
buffers, gene-list storage and regex compilation/cache space. Regex compilation
uses explicit 10 MiB compiled-size and 2 MiB DFA-cache limits. These are cooperative
estimates rather than OS allocation ceilings; larger cohorts and patterns still
need RSS/throughput qualification.
External biotype selection additionally reserves for the decoded annotation
records and normalized first-row lookup. Embedded selection reads one biotype at
a time and reserves for its measured maximum field size. Neither lookup retains
annotation symbols. Both annotation and matrix witnesses belong to the frozen
request and are checked after admission waits and before publication. Changed
reference annotations invalidate current results, including strict exports;
unchanged requests retain normal scientific reuse.

An allocating CSV parser receives bytes only after the admitted decoded record,
identifier and dimension bounds are checked. The complete consumed matrix must
match its SHA-256 witness. Decoded selected rows have their own length-delimited
field digests; bounded seek reads must reproduce those verified fields before
formatting output. Gene-list bytes are verified before decoding the set, and all
sources are rechecked before replacing the selected file. These checks detect
ordinary changes; inputs are expected to remain immutable during execution.

Top-variance selection retains at most the requested number of positions and
preserves stable descending variance order, including ties. Mean, gene-list and
regex selections preserve source order. Unselected rows are still validated.
Native selected values retain their exact finite-f64 bits. The CLI writes HDF5;
text remains available through export.
Selecting every row returns the original matrix path.

The selected HDF5 matrix has a planned future-growth/output-byte allowance and is written to a
temporary sibling before atomic replacement. Cancellation, changed sources,
invalid data and limit failures before replacement remove staging and preserve the
previous file. The CLI also preserves its previously committed correlation
generation. Reads, hashing, row batches and writes check the job fence; individual
regex compilation, string comparisons and heap sorting have coarser cancellation
boundaries.

Filtered scientific requests now record **selection algorithm revision 1**. It
preserves a U+FEFF/BOM character belonging to a data-row gene identifier when
rereading selected rows. Gene-list source capture also trims the same surrounding
specification/path whitespace as execution, ensuring its bytes enter the request.
Earlier filtered results require recomputation under the
new identity; retained generations remain available for frozen exports. Original
matrices and gene lists may need to remain available for that recomputation.
Selection revision itself keeps `all` identities unchanged. The separate
input-contract revision 1 requires one correlation recomputation for earlier
unproven requests. Operational resource changes preserve
healthy reuse within each scientific revision. No numerical correlation or DE
engine is changed.

Direct library callers can use `preflight_gene_selection_checked` and
`select_genes_with_plan_checked`; those APIs enforce their plan but do not open a
shared pool. Callers own admission and complete-result publication.
[CLI adjustment](correlation-adjustment.md) now reserves inspection and execution,
including model-design output. Earlier request/design construction still needs
its remaining memory/disk coverage; see
[resource reservations](resource-reservations.md#correlation-resource-coordination).
