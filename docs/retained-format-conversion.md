# Retained format conversion development

The library now has authenticated text-to-HDF5 conversion primitives. They create
private staging files and a separate conversion receipt; they do **not** publish
project representations, rewrite generations, change scientific heads, or expose
a migration command. Durable publication, shared ownership, reader selection,
retirement/recovery and actual historical-producer qualification remain unfinished.
The existing `storage migrate-views` command preserves identical bytes and formats;
it cannot authorize a converted file under an original TSV checksum.

## Conversion contract

`rnaa-retained-text-to-hdf5-v1` identifies the parsing and value contract. A receipt
records the converter version, dependency-lock hash, original artifact witness,
derived artifact witness, kind, dimensions, annotation flag and semantic digest.
Original producer/engine provenance must be authenticated separately by the project
maintenance layer. Conversion is a representation operation, not a new scientific
fit or evidence that old results were produced by a newer engine.

Supported roles are transcript abundance (`ABUNDANCE_TSV`), raw counts, normalized/
transformed/adjusted/selected expression matrices, dense correlation, DE results and
size factors. Sparse reports and RDS have no conversion contract here. Input is
UTF-8 TSV, or CSV for size factors, with the existing CSV parser's quoting, BOM,
CRLF and final-record behavior. Numerical fields use Rust's `f64` parser without
trimming. Canonical numerical column names are required for abundance and tables.
Matrix sample/gene axes retain their original names and order.

Annotation layout is an explicit caller choice that must come from authenticated
producer evidence. It is never inferred from `gene_symbol`/`gene_biotype` header
names: those can also be valid sample IDs in a plain matrix. Annotated sources
require the original `gene_id`, `gene_symbol`, `gene_biotype` prefix. A plain
matrix can have a numerical column called `gene_id`; only its numerical axis
names must be unique. Row IDs must be nonempty and unique at conversion.

The semantic digest uses length-framed UTF-8 labels, ordered rows/columns, kind,
annotation presence, explicit validity and the exact parsed f64 bits. It binds
the parsed text values, not unknown pre-serialization engine bits. Independent
canonical readers check the HDF5 values without a decimal export/parse round trip.

- Counts must fit u32 exactly. Fractional/negative/overflow values and negative
  zero are refused rather than rounded or silently normalized.
- Expression values must be finite. Dense correlation permits IEEE undefined
  values and requires square dimensions with identical ordered gene axes.
- DE preserves present nonfinite values and signed zero. Only optional result
  fields treat empty text or `NA` as missing; `baseMean` is required. A present
  `NaN` remains distinct from a missing value.
- Size factors must be positive and finite.
- Abundance requires all five original columns, in any order, including positive
  integral physical lengths that fit u32. It preserves fractional counts, TPM
  and effective lengths. Missing physical lengths and TPM are never synthesized
  from another file or reconstructed from other values. Existing legacy import
  support for abundance without physical length remains separate.

Original TSV lexical bytes remain authoritative and untouched. Different valid
decimal spellings can map to the same parsed value, and canonical text export may
spell them differently. The receipt does not promise byte-identical text export.

## Admission and failure behavior

Every phase takes an actual project resource reservation. Initial inspection
authenticates a complete anonymous source copy and measures decoded record/field
bounds with fixed buffers. A compact extent survives the next admission wait.
Planning reauthenticates the source and streams values to determine dimensions,
label storage and semantic digest. No decoded matrix or label collection survives
the execution wait. Conversion reauthenticates again, streams matrix cells through
the bounded chunk writer, then reads a separately authenticated private copy of
the output to compare the semantic witness. Narrow quant/DE table writers buffer
their binary columns under an explicit working-memory estimate.

CPU, record/field parsing, labels, writer/index/reader memory, complete private
source/output copies and staged output are included. Private source decoding ends
before the independent output copy begins, so temporary space covers their larger
extent while staged output has its own allowance. Checks require each destination
and their combined eligible promises; one ancestor allowance cannot be spent twice.
The verified staging owner borrows the reservation for its entire lifetime.

Cancellation and errors remove only owned private staging. A successful return
rechecks both original and staged byte witnesses. These are cooperative bounds,
not operating-system memory quotas. Focused tests cover value contracts, chunk
boundaries, long quoted Unicode, ambiguous headers, corruption, changed sources,
cancellation and incomplete allowances. They do not qualify larger cohorts,
process-death publication, power loss, old-producer upgrades or the full roadmap.
