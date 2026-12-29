# Assays that are not ordinary RNA-seq

RNAA counts reads against whole transcripts, and its defaults assume that reads come from the whole length of a transcript. In
CAGE and in 3'-tag libraries such as QuantSeq, a read marks one end. This page says which results still hold.

`resolve`, `run` and `deseq2` print a warning if ENA lists a run with a strategy or selection that does not fit, such as `CAGE` or `miRNA-Seq`. 3'-tag libraries
are usually listed as ordinary `RNA-Seq`, so there is no warning for them: the paper or the kit tells.

## What is safe

| Result | CAGE, 3'-tag |
| --- | --- |
| Gene counts, `est_counts` | Yes. One transcript gives one read, whatever its length |
| Differential expression of genes, with the settings below | Yes |
| Unique counts by orientation | Yes |
| Counts scaled by length: `lengthScaledTPM` (the default of `deseq2`), `scaledTPM` | No. They divide by a length that did not matter |
| TPM | No, for the same reason. Compare counts per million instead |
| Transcript estimates, isoform tests, differential usage | No. Reads of one end cannot tell most isoforms apart |
| Bootstraps | They show how badly isoforms are told apart, not how good the assay is |

## What to set

```toml
[quant]
strand = "auto"         # such libraries are stranded; this finds out how
preprocess = true       # poly(A) tails and adapters are common in tag reads
bootstraps = 0          # only isoform tests need them

[deseq2]
counts_from_abundance = "raw"
isoforms = false
```

`"raw"` tests the estimated counts themselves, without a correction for transcript length. For one command, use
`rnaa deseq2 --counts-from-abundance raw --genes-only`.

## What else to check

- **Mapping rate.** 3'-tag reads often lie at the end of the last exon or behind it. If the annotation ends too early, they do not map at all. CAGE reads
  start at the cap, and some begin before the annotated start. A rate below about 40% can come from this alone.
- **Short reads.** An index with `refs.index_k = 31` cannot place reads below 31 bases. CAGE tags of 27 bases need a smaller odd `index_k`, such as 21.
- **Molecular barcodes.** RNAA does not remove PCR duplicates by UMI. If the read starts with a UMI, remove it first, and add your own FASTQ files.
- **Mixed cohorts.** Never test tag libraries against ordinary RNA-seq: the assay would be the largest effect. Use one project for each.

## Other assays

| Assay | Use of RNAA |
| --- | --- |
| Total RNA, ribosomal depletion | As usual. Reads in introns do not map, which lowers the mapping rate |
| Small RNA, miRNA | Not suitable: the reference has long transcripts |
| Ribosome profiling | Gene counts at most, with `"raw"` and a small `index_k` |
| Targeted capture, amplicon | Gene counts within one panel. The size factors assume that most genes do not change |
| Single cell | Not supported by RNAA. `kallistors` makes BUS files |
| ChIP-seq, ATAC-seq, whole genomes | Not suitable. `rnaa add --where library_strategy=RNA-Seq` leaves them out |
