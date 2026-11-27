# ADR 0032 — Classify registered export formats once

Export selection, resource planning, and writing use the same mapping from
registered artifact kind and suffix to table format. Rust callers use
`analysis_tables::TableFormat::for_artifact` to determine supported projections.
For DE tables and size factors, call `table_export_memory` after matching
`TableFormat::Table`.

Survey and strict export require the canonical DE output `vst.h5`. The format
epoch already requires old generations to be regenerated. TSV remains
available for exported tables, metadata, and explicit external inputs.
