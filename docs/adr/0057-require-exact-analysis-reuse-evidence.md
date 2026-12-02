# ADR 0057 Require exact analysis reuse evidence

The analysis manifest and request descriptor are generated together. Local
history and shared reuse require the same request and ordered input witnesses
in both documents. The manifest must also describe every output required
by the current stage, with bytes matching the generation seal.

The shared reader no longer canonicalizes a differently ordered request to
recover a match. Missing or divergent input witnesses and incomplete output
lists cause RNAA to skip the candidate. Rerun the affected stage if older
results lack the current records. The existing generation stays on disk.
