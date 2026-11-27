# Retire unguarded subprocess supervision

`rnaa-storage` removes `subprocess::supervise`. Extraction already uses
`supervise_guarded`, which carries ownership handles into the guardian and
the native tool and authenticates the native result. The older entry point
had only test callers. The observer now always reads the supplied output
descriptor.

Rust callers supply a `GuardedCommand`, `GuardianLaunch`, valid ownership
handles, and resource limits to `supervise_guarded`. Applications dispatch
guardian mode during startup. Existing RNAA commands and project files
carry forward without migration.
