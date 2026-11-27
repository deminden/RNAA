# ADR 0001: Remove the unvalidated rlog transform

Status: accepted (owner decision 6: "keep rlog only if it validates against R").

## What breaks

VST is the fixed transform in the current project format. The configuration
loader rejects the former `deseq2.transform` setting. Native DE requests and
manifests continue to record `"vst"`.

## Why

The scientific validation suite (`validation/scientific`) has R-generated
references for VST but none for rlog, and its README lists rlog as not
established. The output was also misleadingly written to `vst.h5`. No R
installation was available to generate an rlog reference during the 0.4
hardening, so under the owner's rule the option is removed rather than shipped
unvalidated.

## Migration

Remove `transform` from the `[deseq2]` section. Restoring rlog would require an
R-generated fixture under `validation/scientific` using DESeq2
`rlog(blind = FALSE)`, concordance tests within declared tolerances, and an
output that identifies its transform correctly.
