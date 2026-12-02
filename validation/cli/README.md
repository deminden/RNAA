# CLI qualification

Run the workspace integration tests for the current checkout. The tests
exercise local FASTQ and archived read workflows, producer cancellation,
recovery, shared ownership and strict export.

```sh
cargo test --locked -p rnaa --test it
cargo test --locked -p rnaa --test it output_identity
```

The tiny workflow checks 45 exact table digests. Set
`RNAA_OUTPUT_IDENTITY_BINARY` to test a separately packaged executable.
The scientific references and public-read panel use independently produced
expected values. [Scientific validation](../scientific/README.md) ·
[Public yeast example](../../examples/public_yeast.md)

The recorded runs cover [CLI operation](qualification.json),
[SRA input](sra-cohort-qualification.json),
[preprocessing and native analysis](stable-dependencies-qualification.json),
and [shared analysis views](analysis-views-qualification.json). Each
record identifies its tested checkout and inputs.
