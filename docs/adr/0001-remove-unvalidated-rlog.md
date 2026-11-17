# ADR 0001: Remove the unvalidated rlog transform

Status: accepted (owner decision 6: "keep rlog only if it validates against R").

## What breaks

`deseq2.transform = "rlog"` is rejected when the configuration loads, with a
message pointing here. Only `"vst"` is accepted. Existing generations that were
computed with rlog stay readable and exportable; recomputing them requires
switching to VST.

## Why

The scientific validation suite (`validation/scientific`) has R-generated
references for VST but none for rlog, and its README lists rlog as not
established. The output was also misleadingly written to `vst.h5`. No R
installation was available to generate an rlog reference during the 0.4
hardening, so under the owner's rule the option is removed rather than shipped
unvalidated.

## Migration

Use `transform = "vst"`. To restore rlog: add an R-generated rlog fixture under
`validation/scientific` (DESeq2 `rlog(blind = FALSE)` on the existing workflow
families), make `scientific_reference` compare it within declared tolerances,
write the transformed matrix as `rlog.h5` (or record the transform in the
file's attributes), and re-enable the value in `Deseq2Config::validate`.
