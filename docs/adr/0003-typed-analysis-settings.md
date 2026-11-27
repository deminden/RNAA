# ADR 0003: Typed analysis settings and DE request revision 8

The project and CLI parsers now reject invalid enumerable values at load
time. Correlation method, gene-set and output specifications keep their
original string encoding in request records. Count modes accept the same
case-insensitive spellings and write the canonical `no`, `scaledTPM` or
`lengthScaledTPM` value. Requests created with other count-mode spellings
receive the canonical identity when recomputed.

DE revision 8 records the independent-filtering alpha in the request when
it differs from 0.10. The manifest records the effective value for every fit.
An explicitly configured Wald log2 fold-change threshold and its alternative
hypothesis or a likelihood-ratio test's reduced formula also form part of
the request.
The new workspace crate and CLI enum dependency also change the existing
whole-lockfile fingerprint. Both changes require recomputing a stage before
its previous results can be reused as current. Sealed outputs remain
available for a provenance-bound export. Application defaults produce the
same numerical results as before.

Export selection, lineage output groups, and metadata conflict policies use
the same enums at the CLI and in command handlers. The existing option names,
values, and defaults are accepted. Invalid `export --what` values now exit
with Clap's argument error status 2 before opening a project. Scripts can
handle this as an argument error alongside the other enumerated options.
