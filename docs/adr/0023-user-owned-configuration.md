# ADR 0023 — User-owned project configuration

RNAA reads `rnaa.toml` at command entry and applies command-line overrides
for that invocation. Analysis commands use the catalog's
`projects.config_json` to record effective source and model settings.
Edit `rnaa.toml` to set defaults for
subsequent commands. Repeat one-off flags when retrying the same request.
Pipeline commands need the configuration file even when
the catalog contains a previous invocation's settings. `rnaa init` creates
the file when absent and adopts an existing project file as supplied.

Configure persistent reference choices in `[refs]`. Paired `--cdna` and
`--gtf` flags select custom sources for one preparation, and explicit
releases and custom inputs take precedence over automatic resolution. When
`latest` applies, the first resolved provider, organism and release are
recorded in `rnaa.lock.toml`. A later automatic resolution must agree with
that pin. The contrasts selected with `rnaa deseq2 --contrast` continue to
be registered in the catalog for subsequent DE and current export checks.

Analysis checks that the prior model settings in the catalog and the relevant
settings in the user file still match what the command read before fitting.
The transaction that publishes or reattaches a generation records its model
settings. Strict export checks reconstruct current results
using the project configuration. Frozen exports can select a result produced
with one-off settings.
