# RNAA

Rust Nucleotide Alignment and Analytics: RNA-seq analysis of public or local
cohorts in one Rust binary. RNAA resolves ENA/SRA accessions, downloads and
optionally trims reads ([fasterp](https://github.com/drbh/fasterp)),
pseudoaligns and quantifies them
([kallistors](https://crates.io/crates/kallistors)), imports transcripts to
genes like tximport, normalises and tests genes and isoforms with DESeq2's method
([rsdeseq2](https://crates.io/crates/rsdeseq2)), computes covariate-adjusted
co-expression (mincorr) and annotates co-expression modules
([rsfgsea](https://crates.io/crates/rsfgsea)). No R, Python or external
bioinformatics tools are needed at run time, and SRA archives are read by RNAA itself
([rsra](https://crates.io/crates/rsra)). Every result is stored as an
immutable, checksummed generation and is reused when its inputs and settings
are unchanged.

## Install

```sh
cargo install rnaa --locked                  # Rust 1.97.1 or newer
```

This checkout builds RNAA 0.15.2, which also opens projects made with 0.5.0 and later. For older
projects, export the results with their producing release and start a fresh one.
[Upgrade guide](docs/releasing.md#upgrade-from-an-earlier-release)

```sh
git clone https://github.com/deminden/RNAA && cd RNAA
cargo build --release --locked -p rnaa      # Rust 1.97.1 or newer
python3 examples/offline_reference.py --binary target/release/rnaa
```

Release binaries for macOS ARM64 and Linux x86-64/ARM64 are on the
[releases page](https://github.com/deminden/RNAA/releases). See
[Linux support](docs/linux-support.md) for build prerequisites.

## Quickstart

```sh
rnaa --root project init
rnaa --root project add SRP000001 --metadata samples.tsv        # run, experiment, sample, study or submission
rnaa --root project refs prepare                               # Human GENCODE preset by default
rnaa --root project run                                         # resolve, download, quantify, normalise, correlate
rnaa --root project status                                      # state and next step
rnaa --root project deseq2 --contrast condition treated control
rnaa --root project export --what all --format tsv
rnaa --root project report                                      # Markdown summary of the newest export
```

The metadata table needs a `run_accession` or `sample_accession` column and the columns
that your model uses; see [model designs](docs/model-designs.md). For your own transcripts, set `custom_cdna` and `custom_gtf`
under `[refs]` in `project/rnaa.toml`. [References](docs/operations.md#choosing-a-reference)

Some things that public data often needs:

- **Choose runs:** `rnaa add --where library_strategy=RNA-Seq` filters by any field of ENA or column of your table,
  and `rnaa remove` takes back anything that was added. [Filters](docs/metadata-refresh.md#filters)
- **Your own FASTQ files:** `rnaa add --fastq R1 R2 --run NAME`. [Local files](docs/operations.md#local-fastq-files)
- **Wrong library layouts:** `--layout-mismatch archive` uses the layout that the reads show.
  [Layout conflicts](docs/sra-extraction.md#layout-conflicts)
- **Where the reads went:** `rnaa status --reads` lists dropped, unmapped and ambiguous reads per run.
  [Mapped and dropped reads](docs/operations.md#mapped-and-dropped-reads)
- **Strand-specific counts of single genes:** `rnaa quant --unique-counts`.
  [Unique counts](docs/operations.md#unique-counts-by-orientation)
- **Only counts, for many runs:** `rnaa run --until quant` counts runs while others download, and needs no design.
  [Counts of many runs](docs/operations.md#counts-of-many-runs)
- **Check before a long job:** `rnaa run --dry-run` judges the runs, design, contrasts and disk, and changes nothing. It also says which runs would be counted again.
- **Projects on a cluster filesystem:** commands keep the project catalog on local disk meanwhile. [Filesystems](docs/operations.md#filesystems)
- **CAGE, QuantSeq and similar:** which results hold, and [what to set](docs/non-standard-assays.md).
- **Depth and mapping limits for biological samples:** `[qc]` in `rnaa.toml` and `rnaa qc samples`. [Limits](docs/operations.md#limits-for-biological-samples)
- **Files with fixed names for each run:** `rnaa export --per-run DIR`. [Export](docs/export.md)

## Genes, isoforms and bootstraps

`rnaa deseq2` tests genes, and in the same command transcripts and their share within the gene. How reads split between similar
transcripts is uncertain, so RNAA resamples the reads and weakens the evidence for transcripts that vary by this alone.

| Step | What it keeps or does |
| --- | --- |
| `quant`, once for each run | Counts, and `classes.kec` with the reads by set of transcripts: 2 to 4 MB for a human run. No bootstraps |
| `deseq2` | Draws about 200 bootstrap samples for all runs together from these files, and keeps their mean and spread for the next contrast |
| `deseq2 --bootstrap-cache DIR` | Shares these samples between projects, so that a run is drawn once |
| `deseq2 --genes-only` | Draws nothing |
| `export --draws DIR` | Writes the draws as one compact matrix for each biological sample, for an analysis of your own |
| `export --kallisto DIR` | Writes them in kallisto's format, for sleuth and tximport |

From 7 samples in a group on, outliers are replaced as DESeq2 does by default, for genes and isoforms. If only the isoforms fail, the gene results are still published, and the command ends
with an error.

No step after `quant` needs the reads, so they can be deleted. [Genes and isoforms](docs/guide.md#genes-and-isoforms)

## Many runs on a cluster

```sh
rnaa --root project queue create /shared/queue                          # runs, settings and reference
sbatch --array=1-20 -c 8 --wrap "exec rnaa queue work /shared/queue"    # as many workers as you like
rnaa queue status /shared/queue                                         # progress, failures, speed of each worker
rnaa --root project queue collect /shared/queue                         # then deseq2, corr and export as usual
```

Workers share one list, need no database, and count alike with any number of threads. A failed run is tried again by its kind of failure. If a
node is the problem and not the run, the run loses no attempt. `queue prioritize` changes the order while workers are active, and `queue drain`
ends single workers without losing what they have begun. Workers on one node share its disk, and can draw bootstrap samples with processors that counting leaves idle. [Queue](docs/queue.md)

A complete public walkthrough with pinned checksums is [the yeast example](examples/public_yeast.md).

Edit `project/rnaa.toml` to set project defaults, including references used by
later commands. Command-line settings apply to that invocation. RNAA records
the effective settings in the catalog and pins automatically resolved
reference releases in `rnaa.lock.toml`. [Configuration precedence](docs/adr/0023-user-owned-configuration.md)

## Commands

| Command | Does |
| --- | --- |
| `init`, `add`, `remove`, `resolve`, `metadata` | create a project, select runs and their metadata; `remove` alone lists the selection |
| `refs prepare` | build or reuse a transcriptome reference and index |
| `refs export`, `refs import` | use a prepared reference in other projects |
| `download`, `quant` | fetch, extract, optionally trim (`--preprocess`) and quantify runs |
| `normalize`, `deseq2` | gene import, size factors, VST, Wald contrasts of genes and transcripts |
| `corr` | [adjusted correlation](docs/correlation-resources.md) including Gaussian-rank, distance correlation and Chatterjee's ξ, with optional modules and enrichment |
| `run` | all steps in one command, counting runs while others download; `--until quant` stops after counting |
| `queue` | [many batch jobs](docs/queue.md) count the runs of one project |
| `qc`, `status`, `doctor`, `jobs` | quality gates, progress, diagnostics, running jobs |
| `export`, `survey` | tables with provenance; frozen survey bundles |
| `report` | one Markdown summary of an export: samples, PCA, contrasts, edges, modules |
| `storage`, `lineage` | storage usage, cleanup, shared store, provenance |

Every command accepts `--metrics` for one-line counters and timings and
`--metrics-json PATH` for a JSON report. The JSON report includes
`error_condition` when a command fails with a recognized condition.
Possible values are `cancelled`, `resource_refused`, `invalid_configuration`,
`input_changed`, and `invalid_input`. The field is omitted on success and
when a failure has no recognized condition. The report covers commands
that run after argument parsing.

## Speed

RNAA measures itself: `bench/run.py` runs fixed scenarios on deterministic
datasets and records wall time, peak memory and work counters (bytes hashed,
decode passes, catalog connections). On the Apple M5 fixture, quantification
of six libraries went from 12.35 s to 1.02 s. A 20,000-gene Pearson top-k
comparison at eight threads went from 4.63 s to 3.59 s.
[Benchmark guide](bench/README.md) · [Recorded results](bench/baselines/)

## Agreement with reference implementations

Import, size factors, dispersions, contrasts, VST, residualisation, every
correlation method and module scores are compared with pinned R packages
(tximport, DESeq2, WGCNA, fgsea) under
[`validation/scientific`](validation/scientific/README.md); the expected values
are generated by R, never by RNAA. A complete tiny pipeline is also guarded by
an output-identity test so refactoring cannot change results silently.
The validation README records agreement and remaining limits for each dataset.

## Documentation

- [Guide](docs/guide.md): commands by task, output files, exit codes, common mistakes. **Start here.** [llms.txt](llms.txt) is the entry for language models
- [Operations reference](docs/operations.md): runtime behaviour, configuration, recovery, outputs
- [Example configuration](configs/rnaa.example.toml) with every setting
- [Filters and sample metadata](docs/metadata-refresh.md), [reads from SRA archives](docs/sra-extraction.md)
- [Glossary](docs/glossary.md) of storage and scheduling terms
- [Many batch jobs on one list of runs](docs/queue.md), [assays that are not ordinary RNA-seq](docs/non-standard-assays.md)
- [One reference for many projects](docs/shared-references.md)
- [Export](docs/export.md), [survey](docs/survey.md), [model designs](docs/model-designs.md), [technical runs](docs/technical-runs.md)
- [Resource reservations](docs/resource-reservations.md), [FASTQ preparation](docs/fastq-preparation.md), [shared storage](docs/shared-storage.md)
- [Architecture](docs/architecture.md), [roadmap](ROADMAP.md), [releasing](docs/releasing.md), [contributing](CONTRIBUTING.md), [changelog](CHANGELOG.md)

## License

MIT.
