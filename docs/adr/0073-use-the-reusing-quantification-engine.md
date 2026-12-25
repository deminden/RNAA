# ADR 0073 Use the quantification engine that reuses repeated work

kallistors 0.8 has a second engine for bulk quantification. It maps identical
reads once, remembers which transcript lists it has intersected, and shares sums
between similar equivalence classes in the EM. Programs that use the library
have to ask for it. RNAA now does.

Two human libraries of 23 and 36 million pairs against all of GENCODE v50, with
16 GB and `--strand auto` on an Apple M5 with 10 cores:

| | kallistors 0.7.1 | kallistors 0.8.1 |
| --- | ---: | ---: |
| Wall time | 112.9 s | 43.5 s |
| Peak memory | 3.7 GB | 3.4 GB |

Processed, mapped and unique read counts are equal. No transcript differs by
more than 6e-9 reads, because the EM adds in another order. The quantification
algorithm version is 6, so older counts are not mixed with these.

The tables of repeated reads take up to 224 MiB for each run. Runs with less
than 64 MiB of FASTQ files do not use them. Two different reads are taken for
the same with a probability of 2^-63 per lookup.

kallistors can also store lookup tables beside an index to load it faster. RNAA
loads an index once for all runs of a command, so it does not write them.

mincorr 0.5 computes distance correlation with a matrix product for 160 samples
or fewer, if at least 32 rows are given at once. The last bits of a value then
depend on the tile. RNAA calls the pairwise engine directly, and its results
stay identical for every tile size.
