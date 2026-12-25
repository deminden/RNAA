# ADR 0071 Preset references follow their annotation

GENCODE's transcript FASTA includes transcripts on patches and alternate
haplotypes. The main annotation does not. For release 50 this left 26,378 of
670,670 indexed transcripts without a gene. They are near-copies of primary
transcripts and took reads from them.

Presets now index only transcripts that their annotation contains. The manifest
records how many were removed, with examples and the digest of the complete
FASTA. `refs.include_alt = true` uses GENCODE's annotation of patches and
haplotypes instead, and keeps every transcript. Custom references are used as
they are supplied.

The selection is part of the reference ID and request, so presets made by
earlier releases are built again and their runs are counted again. Custom
references and their counts do not change.

Commands other than `refs prepare` no longer ask the provider about a preset
that is already prepared and intact. `refs prepare` still does, and still
refuses when `latest` has moved on (see the pin in `rnaa.lock.toml`).
