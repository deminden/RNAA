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
| Build the reference | `rnaa refs prepare`. Human by default; set `custom_cdna` and `custom_gtf` under `[refs]` for your own |
| Get counts | `rnaa run --until quant` |
| Add runs while that works | `rnaa add ACCESSION`, then `rnaa resolve` |
| Take the counts | `rnaa export --per-run DIR` |
| Test differential expression (`normalize` is not needed before it) | `rnaa deseq2 --design '~ batch + condition' --contrast condition treated control` |
| Do everything | `rnaa run`, up to co-expression |
| Take all tables | `rnaa export`, then `rnaa report` for a summary in Markdown |
| Check a long command first | `rnaa run --dry-run`, `rnaa deseq2 --contrast ... --dry-run` |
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

## What the files contain

`rnaa export --per-run DIR` writes `DIR/RUN/`:

| File | Columns or content |
| --- | --- |
| `gene_counts.tsv` | `gene_id`, `gene_name`, `est_counts`, `tpm`. Counts are estimates and can be fractions |
| `unique_counts.tsv` | `gene_id`, `unique_forward`, `unique_reverse`; only with `--unique-counts` |
| `abundance.h5` | transcripts, in kallisto's format |
| `run_info.json` | reads and mapping rates |
| `rnaa_run.json` | run, sample, reference, sizes and checksums |

`rnaa export` writes a new directory under `exports/` with a folder `de/` and prints its path:

| File | Content |
| --- | --- |
| `de_FACTOR_LEVEL_vs_REFERENCE.tsv` | one row for each gene with fold change, p-value and adjusted p-value |
| `gene_counts.tsv`, `gene_norm_counts.tsv`, `vst.tsv` | genes in rows, samples in columns |
| `size_factors.tsv`, `sample_metadata.tsv` | one row for each sample |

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
- **The project is on NFS, BeeGFS or Lustre.** Keep it on a local disk of the node and copy the results with `rnaa export`. `rnaa init` refuses such a place.
  [Filesystems](operations.md#filesystems)
- **New accessions or filters have no effect.** Run `rnaa resolve` again; `rnaa run` does that itself.
- **Qualities in the old Phred+64 encoding**, only in FASTQ files of your own from before 2011. The counts do not depend on them, but
  trimming by quality has no effect. RNAA says so; convert the files with `seqtk seq -Q64 -V` and add them again.
- **Nearly all reads of a paired run are too short.** RNAA prints the mean length of both mates. If one has about 8 to 30 bases, it is a barcode or a UMI
  of a single-cell or tag library.
- **A run fails and `failure_setting` is `library_layout`.** ENA's declared layout does not fit the reads. `--layout-mismatch archive` uses what the reads show.
  [Layout conflicts](sra-extraction.md#layout-conflicts)
