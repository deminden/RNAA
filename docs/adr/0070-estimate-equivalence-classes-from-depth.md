# ADR 0070 Estimate equivalence classes from depth

The quantification reservation multiplied the number of possible equivalence
classes by the largest class in the index. For a deep human library this
reached terabytes, and RNAA refused runs that need a few gigabytes.

Four human libraries were counted against all 670,670 GENCODE v50 transcripts:

| Fragments | Classes | Members |
| ---: | ---: | ---: |
| 1 million | 95,333 to 193,053 | 1.3 to 5.1 million |
| 4 million | 184,948 to 378,201 | 3.0 to 9.9 million |
| 16 million | 601,002 and 660,911 | 13.7 and 16.8 million |
| 36 million | 803,285 | 18.1 million |

Classes grow more slowly than the square root of depth. The largest of these
used about 270 MB above the loaded index, from counting through EM.

The reservation now assumes at most 400 classes per square root of a fragment,
and 1,280 bytes per class with 8 mapping threads. That is two to three times
the measured count and about four times the measured size. The old bound still
applies where it is smaller, which it is for small libraries and references.

Since 0.9.0 the number stays at its value for 36 million fragments, 2.4 million classes,
for deeper runs. SRR25432047 with 93 million pairs grew by 0.18 GB while it was counted.
The previous estimate reserved 14 GB for it, so a computer with 16 GB refused the run,
although the process never used more than 2.7 GB.

The estimate for the index had a similar error with `--strand auto`, which loads
the positions of transcripts. It assumed 256 bytes for each of 48.7 million
position sets, as separate bitmaps. kallistors packs them, and they add 0.36 GB
to the GENCODE v50 index. The process peaked at 2.7 GB while loading it, against
an estimate of 24.8 GB. The new estimate is about 10 GB.

Building the GENCODE v50 index had the same problem. RNAA reserved 54 GB with
10 threads, so a computer with 32 GB could not prepare the reference. Peaks for
large references, on an Apple M5:

| Reference | Threads | Peak | Reserved now |
| --- | ---: | ---: | ---: |
| GENCODE v50 | 10 | 5.5 GB | 15.5 GB |
| GENCODE v50, shuffled transcripts | 10 | 12.6 GB | 15.5 GB |
| GENCODE v50 | 1 | 13.6 GB | 22.7 GB |
| 400 million random bases | 10 | 6.2 GB | 12 GB |

Several workers remove repeated k-mers in groups before they are sorted
together. This works best when the transcripts of a gene follow each other. One
worker keeps every k-mer. Small references keep the previous estimate, which is
lower for them.

The new class figure is an expectation, not a bound. When the bound does not fit in
`resources.memory_mb`, RNAA checks the process's resident memory every second
while mapping and stops with an error at the limit. Runs whose bound fits are
not checked, as before.
