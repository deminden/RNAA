# Guide

The commands for common tasks, and what RNAA prints and writes. Each part can be read alone.
Details are in the [operations reference](operations.md). `rnaa COMMAND --help` lists every option with its default.

## How a project works

- A project is a directory, chosen with `--root DIR` before or after the command. Without it, the current directory is used.
- `rnaa.toml` in the project holds the settings. A command-line option holds for that command only.
- `rnaa status` shows the state and names the next step.
- Repeating a command continues where it stopped, and reuses results whose inputs and settings did not change.
- Do not edit or delete files under `.rnaa_generations/`. Take results from `rnaa export`.

## Tasks

| Task | Commands |
| --- | --- |
| Start | `rnaa init`, then `rnaa add ACCESSION...` (run, experiment, sample, study or submission) |
| Keep only some runs | `rnaa add --where library_strategy=RNA-Seq` |
| Use local FASTQ files | `rnaa add --fastq R1.fastq.gz R2.fastq.gz --run NAME` |
| See or undo what was added | `rnaa remove`, `rnaa remove ACCESSION`, `rnaa remove --where FIELD=VALUE` |
| Look up the runs | `rnaa resolve`, which writes `metadata/samplesheet.tsv` |
| Change the runs through a table | Edit the table that was added, and `rnaa resolve`. [Metadata tables](metadata-refresh.md#edited-tables) |
| Leave out one run | `rnaa add --exclude-run SRR1234567`, then `rnaa resolve` |
| See which runs are still open, and why | `rnaa runs` |
| Build the reference | `rnaa refs prepare`. Human by default; set `custom_cdna` and `custom_gtf` under `[refs]` for your own |
| Get counts | `rnaa run --until quant` |
| Add runs while that works | `rnaa add ACCESSION`, then `rnaa resolve` |
| Take the counts | `rnaa export --per-run DIR` |
| Count with many jobs of a cluster | `rnaa queue create DIR`, then `rnaa queue work DIR` in each job. [Queue](queue.md) |
| Test genes and isoforms (`normalize` is not needed before it) | `rnaa deseq2 --design '~ batch + condition' --contrast condition treated control` |
| Get all bootstrap samples, for your own analysis | `rnaa export --draws DIR`, one compact matrix for each sample |
| The same for sleuth or tximport | `rnaa export --per-run DIR`, then `rnaa export --kallisto DIR` |
| Count again | `rnaa quant --recount`, or `rnaa quant --bootstraps 0` for runs without read classes |
| Do everything | `rnaa run`, up to co-expression |
| Take all tables | `rnaa export`, then `rnaa report` for a summary in Markdown |
| Use more or fewer resources | `--connections N` for downloads, `--cpu-threads N` for everything else |
| Check a long command first | `rnaa run --dry-run`, `rnaa quant --dry-run`, `rnaa deseq2 --contrast ... --dry-run` |
| See dropped and unmapped reads | `rnaa status --reads` |
| Find a problem | `rnaa status`, `rnaa doctor`, and the files in `logs/` |
| Repair a damaged project catalog | `rnaa doctor --repair` |

## Counts of public runs

```bash
rnaa --root project init
rnaa --root project add SRP000001 --where library_strategy=RNA-Seq
rnaa --root project refs prepare
rnaa --root project run --until quant
rnaa --root project export --per-run counts
```

No sample table or design is needed. To trim the reads first, set `preprocess = true` under `[quant]` in `project/rnaa.toml` before `run`.
For large projects on a limited disk, see
[counts of many runs](operations.md#counts-of-many-runs).

## Differential expression

The sample table is TSV or CSV with `run_accession` (or `sample_accession`) and a column for each variable of the design:

```text
run_accession	condition
SRR0000001	control
SRR0000002	treated
```

```bash
rnaa --root project add --metadata samples.tsv
rnaa --root project resolve
rnaa --root project deseq2 --design '~ condition' --contrast condition treated control
rnaa --root project export --what de
```

Corrected the table? Add the same file again: it replaces the earlier version. `rnaa status` lists the tables in use.

`--contrast FACTOR LEVEL REFERENCE`: a positive log2 fold change means higher in `LEVEL`. Each level needs at least two biological samples.
If you put the design into `rnaa.toml` under `[deseq2]`, `rnaa run` uses it too. The default is `~ batch + condition`.
[Model designs](model-designs.md)

## Genes and isoforms

`deseq2` tests genes, and in the same command the transcripts of these genes. Both use the same samples, design and contrasts.

- **Why bootstraps.** The split of reads between similar transcripts is uncertain. RNAA resamples the reads of each run and
  measures how much each transcript varies from this alone. The counts of a transcript are divided by that excess before DESeq2 tests them, so uncertain transcripts need
  stronger evidence. Gene tests do not need this and do not change.
- **Separate tests.** Genes and transcripts get a fit of their own, and each table its own adjustment for multiple testing. If you first pick
  genes and then transcripts within them, the adjusted p-values do not cover that second choice. `deseq2 --stagewise` does:
  [Genes first, then isoforms](#genes-first-then-isoforms).
- **Two questions per transcript.** `log2FoldChange` and `padj` ask whether the transcript changes. `usageLog2FoldChange` and `usagePadj` ask whether its share
  within the gene changes. `geneUsagePadj` has one value for each gene: does any share change?
- **Which transcripts.** Those with at least 10 reads in all samples together, after that division.
- **Costs.** Counting draws no bootstraps. It keeps `classes.kec`, 2 to 4 MB for each human run: how many reads fit each set of transcripts. The
  first `deseq2` that tests isoforms draws the samples from it and needs no reads. That takes 2 to 4 processor-seconds for each sample of a human run: for 6 runs, 3.4 minutes with 8 threads of a Xeon 6252, and 8 seconds for the next contrast. It keeps their mean and spread under
  `bootstraps/` in the project, so that other contrasts and designs with the same number of runs do not draw again.
- **How many.** About 200 for all runs together, because the excess of a transcript is estimated from all of them: 48 for each of 6 runs, 16 for each of 13 or more.
  With 6 human runs, p-values from 48 samples differed from those of 100 no more than those of 100 with another seed did.

| Setting | Effect |
| --- | --- |
| `bootstraps = 100` under `[deseq2]` | This number for each run. The next `deseq2` draws them, without counting again |
| `deseq2 --bootstrap-cache DIR` | Projects share the drawn samples. [Drawing once](#drawing-once-for-several-projects) |
| `deseq2 --genes-only`, `isoforms = false` under `[deseq2]` | No isoform tests, and nothing is drawn |
| `quant --bootstraps N`, `bootstraps = N` under `[quant]` | Samples are drawn with the counts of every run, which takes much longer. `deseq2` uses them, whatever its own number is |
| `keep_bootstraps = true` under `[quant]` | Those samples are all kept, in kallisto's format, about 95 MB for 50. Otherwise only their mean and spread |

**Projects made before 0.14** have `bootstraps = 50` in their `rnaa.toml`, and go on drawing with the counts. Put `bootstraps = 0` under `[quant]` to draw when an analysis needs them.
Counts of all releases stay valid. Runs from before 0.13 have neither samples nor classes, and if no run has any, `deseq2` tests genes only
and says so. `rnaa quant --bootstraps 50` counts such runs again, and downloads their reads if they are gone.

**Classes for other uses.** `rnaa export --classes DIR` writes one file for each study, which has each set of transcripts once.
[kallistors](https://github.com/deminden/kallistors/blob/main/docs/class-files.md) quantifies from it, with or without bootstraps.

**Draws for your own analysis.** `rnaa export --draws draws/ --bootstraps 48` writes one matrix of transcripts × draws for each biological sample, with its runs added up.
[File format and an example in Python](export.md#draws-for-each-sample). Each draw is one estimate of all transcripts together, so it keeps how isoforms of a gene trade reads.
For shares or switches, compute the result for draw 1 of all samples, then draw 2, and so on. The mean
and spread of single transcripts, as in `bootstrap_summary.h5`, cannot replace this. `quant.bootstrap_seed` gives independent repeats.
More draws do not replace biological replicates.

**sleuth and tximport** read kallisto's format. `rnaa export --kallisto results/ --bootstraps 50` writes `bootstraps.h5` for each run that
`rnaa export --per-run results/` or a queue wrote. Copy it as `abundance.h5` into a directory for each run.

### Outliers

As in DESeq2, one extreme count must not decide a test. This is the same for genes and isoforms:

- **From 7 samples in a group on**, such a count is replaced by what the other samples suggest, and the gene or transcript is fitted again. The groups are those of the whole design:
  with `~ batch + condition`, 7 samples must share batch and condition. The tables of counts keep the original numbers, and `deseq2_manifest.json` says how many were fitted again.
- **In groups of 3 to 6 samples**, a gene or transcript with such a count gets no p-value.

`rnaa deseq2 --no-outlier-replacement`, or `outlier_replacement = false` under `[deseq2]`, uses the second rule for all groups, like `minReplicatesForReplace = Inf` in R.

### If only the isoforms fail

The tests of genes do not depend on those of isoforms. If the isoforms cannot be tested, for example because a file of read classes is damaged, the results of the genes are published, and the command
ends with an error and a nonzero exit code. `rnaa status` shows `isoforms are missing` with the reason until a `deseq2` completes them.
Scripts should look at the exit code, or at `isoforms_failed` in `deseq2_manifest.json`.

### Drawing once for several projects

A project keeps its drawn samples. To share them between projects, or to keep them after a project is deleted, name a directory:

```bash
rnaa deseq2 --bootstrap-cache /shared/me/bootstraps --contrast condition treated control
```

`bootstrap_cache = "/shared/me/bootstraps"` under `[storage]` does the same for every command. An entry is found by the checksums of the read classes and abundances, the seed, the number of
samples and the versions, so that it can never be that of other counts. A damaged one is named and drawn again. The command says how many it took and how many were new. Several jobs can use one directory.

`rnaa export --draws DIR --bootstraps 100 --bootstrap-cache CACHE` fills it with the first 16, 32, 48, 64, 80 and 112 of the draws, as far as they go, and with all of them. These are the numbers that `deseq2` asks
for. It then draws nothing, and its results are the same to the last digit. The matrices themselves are no input for `deseq2`: the runs of a sample are added up there.

### Genes first, then isoforms

`rnaa deseq2 --stagewise`, or `stagewise = true` under `[deseq2]`, adds two columns to the isoform tables for this order of work. No other number changes.

| Column | Use |
| --- | --- |
| `stagewisePadj` | Select genes by `padj` of the gene table, then their transcripts by this column |
| `usageStagewisePadj` | Select genes by `geneUsagePadj`, then their transcripts by this column |

At most the chosen share of the selected genes then has any wrong result, for the gene or for one of its transcripts. The limit is
`independent_filter_alpha` under `[deseq2]`, 0.1 by default. **Use the columns only with this limit**: it decides which genes are in the first
selection, and transcripts of all other genes have no value. The method is that of [Van den Berge et al. 2017](https://doi.org/10.1186/s13059-017-1277-0).

Isoform tests do not suit CAGE and 3'-tag libraries. [Assays that are not ordinary RNA-seq](non-standard-assays.md)

## What the files contain

`rnaa export --per-run DIR` writes `DIR/RUN/`:

| File | Columns or content |
| --- | --- |
| `gene_counts.tsv` | `gene_id`, `gene_name`, `est_counts`, `tpm`. Counts are estimates and can be fractions |
| `unique_counts.tsv` | `gene_id`, `unique_forward`, `unique_reverse`; only with `--unique-counts` |
| `abundance.h5` | transcripts: length, effective length, estimated counts, TPM |
| `classes.kec` | reads by the set of transcripts that they fit, for kallistors; with `--unique-counts` for both strands too |
| `bootstraps.h5` | all bootstrap samples in kallisto's format, with `export --kallisto` |
| `bootstrap_summary.h5` | only with `quant --bootstraps`: mean and standard deviation of the bootstrap samples of each transcript |
| `run_info.json` | reads and mapping rates |
| `rnaa_run.json` | run, sample, reference, sizes and checksums |

`rnaa export` writes a new directory under `exports/` with a folder `de/` and prints its path:

| File | Content |
| --- | --- |
| `de_FACTOR_LEVEL_vs_REFERENCE.tsv` | one row for each gene with fold change, p-value and adjusted p-value |
| `isoforms_FACTOR_LEVEL_vs_REFERENCE.tsv` | one row for each transcript. [Genes and isoforms](#genes-and-isoforms) |
| `gene_counts.tsv`, `gene_norm_counts.tsv`, `vst.tsv` | genes in rows, samples in columns |
| `size_factors.tsv`, `sample_metadata.tsv` | one row for each sample |

The last column of both result tables, `estimability`, is `direct` if some batch has samples of both levels, and
`indirect` if they are only connected through other conditions. Indirect contrasts are valid but rest on more assumptions.
[Designs with many groups](model-designs.md#designs-with-many-groups)

Files ending in `_annotated.tsv` also have gene symbols and biotypes. [Export](export.md)

## For scripts and language models

- **Output.** Results go to stdout as `name<TAB>value`. Notes, warnings and errors go to stderr.
- **Before a long job.** `rnaa run --dry-run` prints one line per point as `plan<TAB>point<TAB>ok|warning|problem<TAB>text`, changes
  nothing, and ends with 1 if a problem would stop the command.
- **State.** `rnaa status --json` has `next`, `unresolved` with the accessions that could not be used, `progress`, `state_counts`, and for each run under `active_runs` its `state`, `last_error` and `failure_class`.
  It has one entry per run; `rnaa status` is short for any number of runs.
- **Measurements.** `--metrics-json PATH` works with every command.
- **No questions.** RNAA never waits for input.

Exit codes of `resolve`, `download`, `quant` and `run`:

| Code | Meaning | What to do |
| --- | --- | --- |
| 0 | Success | Go on |
| 1 | The command failed | Read the line that starts with `error:` |
| 2 | Wrong command line | See `rnaa COMMAND --help` |
| 3 | Runs or accessions failed and would fail again. The others are done | Change what `failure_class` and `failure_setting` name |
| 4 | Runs or accessions failed, some perhaps only for now. The others are done | Repeat the command |

What a line that starts with `failed:` means:

| Class | Typical cause | What to do |
| --- | --- | --- |
| `permanent_data` | Damaged data, an accession that does not exist, or a file that neither ENA nor NCBI gives out | Leave the run out: `rnaa remove ACCESSION`, or `rnaa add --exclude-where run_accession=RUN` |
| `needs_setting` | The layout does not fit the reads, or `--no-fallback` forbids the only source | Change the setting that the line names |
| `needs_resources` | Too little memory or disk. A line that starts with `waiting:` said so before | Free space, or request more |
| `temporary` | The network or a server | Repeat the command |

## Common mistakes

- **`download` and `quant` one after the other for many runs.** `rnaa run --until quant` does both at the same time.
- **Only counts wanted, but `rnaa run` fails at the design.** Add `--until quant`. The counts are complete in any case.
- **An option is forgotten by the next command.** Options hold for one command. After `--preprocess`, `--strand reverse` or `--prefer sra`, `rnaa deseq2`
  refuses the counts, because `rnaa.toml` still has the other value. Put such settings into `rnaa.toml`.
- **`~ batch + condition` cannot be fitted.** Some batches share no condition with the other batches. RNAA names them at `rnaa resolve`, and `rnaa run` stops
  before it downloads anything.
  A batch with only one condition is fine if that condition is also in another batch.
- **Everything is compared with the wrong control.** RNAA tests only the contrasts that you name, so give `--contrast` with the control last.
- **`normalize` before `deseq2`.** `deseq2` does everything itself. `normalize` is only for matrices without a test.
- **The project is on NFS, BeeGFS or Lustre, and two nodes work on it.** One node at a time can. `rnaa status` works on all of them. For many nodes, use a [queue](queue.md).
  [Filesystems](operations.md#filesystems)
- **New accessions or filters have no effect.** Run `rnaa resolve` again; `rnaa run` does that itself.
- **CAGE or 3'-tag reads with the default settings.** Their gene counts are fine, but not scaled by transcript length.
  [What to set](non-standard-assays.md#what-to-set)
- **Nearly all reads of a paired run are too short.** RNAA prints the mean length of both mates. If one has about 8 to 30 bases, it is a barcode or a UMI
  of a single-cell or tag library.
- **A run fails and `failure_setting` is `library_layout`.** ENA's declared layout does not fit the reads. `--layout-mismatch archive` uses what the reads show.
  [Layout conflicts](sra-extraction.md#layout-conflicts)
