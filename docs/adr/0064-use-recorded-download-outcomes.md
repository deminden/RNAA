# ADR 0064 Use recorded download outcomes

Successful downloads and verified reuse publish their registrations and set
the run state in the same catalog transaction. The state records
`VERIFIED` for FASTQ or `EXTRACT_PENDING` for an archive. An interrupted or
failed attempt has its own recovery or failure outcome.

The retired status and quantification fallback inferred those states from
artifact registrations alone. This could clear a failed download and its
diagnostic while a prior input remained registered. Current projects report
the recorded outcome and keep the registered files available for normal
verified reuse. Run `rnaa download` to retry an unresolved or failed download.
Locally assembled benchmark fixtures register the files and set their input
state explicitly.
