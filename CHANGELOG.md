# Changelog

## 0.15.4

Projects and queues of 0.15.3 go on unchanged, also with workers of both versions at once. Counts, effective lengths, read classes and draws are the same.

### Fixed

- **A paired run with mates of very different lengths no longer stops its worker for ever.** An archive gives the text of many spots at once, all of the first mate before the second. With 75 and 8 bases the queue of the long mate filled up while trimming
  waited for the short one. Both mates now go on in step, and the decoder waits only while trimming has reads of both.
- **A run that hangs for any other reason no longer holds its worker.** If no read moves for 10 minutes, the run goes on through files. If a counting command does nothing for 20 minutes, the worker ends it and tries the run once more through files.
  After a second time the run is recorded with the new outcome `stalled`, and the worker goes on. [Failed runs](docs/queue.md#failed-runs)

### Changed

- **`rnaa resolve` asks the archives only about runs that it does not know yet.** Adding 104 runs to a project with 26,000 took 12 minutes, as NCBI was asked about each of the 26,000 again. Now it takes seconds. The runs of a study are still looked up each
  time. `rnaa resolve --force`, which had no effect before, asks about everything again. [Start and resume](docs/operations.md#start-and-resume)
- **Runs with a barcode for a mate are excluded before they are decoded** by workers of a queue, if the lengths of the reads alone show that too few can pass trimming. The outcome, `excluded_by_quality`, and the advice are the same as after trimming.
- kallistors 0.11.1, which reads and writes HDF5 with hdf5-pure 0.49. Counts, read classes and bootstrap samples are those of 0.11.0, and results and cached samples of earlier releases stay valid. The other dependencies are at their latest releases.
- rsdeseq2 0.14.3. It changes only a file reader that RNAA does not use, so that results stay the same.

### Added

- **`queue status` names workers that count without using processor time** for 15 minutes, also those of earlier versions.
- The released Linux executables keep the names of functions, so that a debugger can say where a process waits.

## 0.15.3

Projects and queues of 0.15.2 go on unchanged, also with workers of both versions at once. Counts, effective lengths, read classes and draws are the same.

### Changed

- **Mapping is faster: `quant.match_cache_mb` is now 256 and not 64.** Five human runs took 38% less processor time in a test, with the same counts, for about 0.2 GB more memory for each run that is mapped. Where less than a quarter of the memory limit would stay free, a run gets 64 MB as before.
  Projects and queues that exist have 64 in their `rnaa.toml` and keep it until you change that line. [Threads for each worker](docs/queue.md#threads-for-each-worker)

### Fixed

- **A run that trimming excludes is recorded at once, and only once.** Its record has the new outcome `excluded_by_quality` with the limit that it crossed and the rates. Before, it stayed with its worker until that ended, was recorded as
  `worker_failed` without the reason, and up to eight workers fetched and trimmed it again. `queue status` counts these runs, and `queue retry QUEUE RUN` still repeats them, for example with other limits. Older workers leave them alone too.
  [Failed runs](docs/queue.md#failed-runs)

## 0.15.2

Projects and queues of 0.15.1 go on unchanged, also with workers of both versions at once. Counts, effective lengths, read classes and draws are the same.

### Added

- **`rnaa queue work --max-undrawn N` keeps counting and drawing in balance.** While more than N counted runs lack bootstrap samples, a worker draws the next one instead of counting. Without the option, counting comes first as before.
  [Bootstrap samples](docs/queue.md#bootstrap-samples)
- **`rnaa queue create --draws N --draws-except FILE` and `--draws-from-now`** leave out runs whose samples exist elsewhere, or all that are counted already. `queue status` counts them apart. Workers of 0.15.0 and 0.15.1 do not know this and draw them too.
- **`queue status` shows `unused_cpu_last_hour`**, the processor time that active workers did not use, as the system measures it, for all of them and for each. `unused_cpu` stays the value since the start of the queue, says so, and no longer counts
  drawing as unused. [Threads for each worker](docs/queue.md#threads-for-each-worker)

### Fixed

- A worker that takes no more runs, as after `--max-hours` or `queue drain`, says that it waits for `ending` and not for `no_runs_left`, which it did also with thousands of runs left.
- A worker that ends while it writes samples removes the incomplete file from `draws/`. What a killed job left there is removed when the run is drawn again.

## 0.15.1

Projects and queues of 0.15.0 go on unchanged, also with workers of both versions at once. Counts, effective lengths, read classes, draws and tests are the same.

### Added

- **`rnaa add --exclude-run SRR1234567`** leaves out a single run, and `rnaa remove --exclude-run` takes it back. Versions before 0.15.1 understand this filter too. [Filters](docs/metadata-refresh.md#filters)

### Changed

- **Workers hold fewer runs that wait.** A worker takes no more while at least two runs are ready and last for 20 minutes at its own measured speed, so that nine or ten of them no longer wait for an hour on one disk while others have none.
  [Threads for each worker](docs/queue.md#threads-for-each-worker)
- **`rnaa add` refuses a filter that matches no run of the resolved project**, instead of keeping it with a warning at each resolution. `--force` adds it all the same. For a run accession after `--exclude-sample` it names `--exclude-run`.
- `rnaa run` no longer repeats the warnings that the last resolution gave, such as runs without a value for a `--where`. `rnaa resolve` gives them all, and says how to forget a filter without effect.

### Fixed

- **The memory of `rnaa run` no longer grows with the number of runs.** glibc keeps what is freed in up to eight stores for each processor of the machine, and the threads of the next run seldom find it there. `run` and `quant` now use eight stores in all
  and gives freed memory back after each run. With 60 small runs and 4 threads on 48 processors, it kept 0.8 GB after 10 runs and 1.0 GB at the end, instead of 2.8 and 9.8 GB, and took the same time. `scripts/queue_memory.py` checks this.
- **The memory limit no longer blames the run that is mapped when it is reached.** That run was recorded as `needs_resources` and waited for a larger worker, although earlier runs held the memory. The command now gives memory back,
  maps one run at a time near the limit, and if that is not enough ends after the runs in work; a fresh one repeats the run alone. `queue status` names runs that no worker at work can take as `needs_larger_worker`,
  and workers take again what an older version blamed in this way. [The memory of a worker](docs/queue.md#the-memory-of-a-worker)
- **A closed pipe, as in `rnaa status | head`, no longer ends a command with a panic.** The command goes on without its output.
- `rnaa remove` with a run or sample that came with a study says so, and names the option that leaves it out. It had said that the project does not have it.
- `rnaa export --help` describes each value of `--format` and `--what`.

## 0.15.0

Projects of 0.8.0 to 0.14.2 open unchanged and keep their references, reads and counts. New counts, effective lengths, read classes and draws are the same as with 0.14.2, bit for bit, in 14 public
runs. Queues of 0.13.0 to 0.14.2 go on, also with workers of both versions at once.

### Added

- **`queue status` shows what each worker does now:** MB/s over the last ten minutes, connections, runs that arrive, wait or are counted, threads, free disk, and what it waits for. A note names a worker whose files arrive more than five times slower than those of the others.
- **`rnaa queue drain QUEUE WORKER...`** and `SIGUSR1` let one worker end: it gives back at once what it has not begun and finishes the rest. `--now-if-under 0.3` gives back downloads too that have just begun.
- **`rnaa queue prioritize QUEUE --complete-groups[=WITHIN]`** lets workers finish groups that are begun before they begin new ones of equal, or nearly equal, priority. It is off by default.
- **Queues draw bootstrap samples.** With `queue create --draws 100 --draw-seed 7`, workers draw them for each counted run with processors that counting leaves idle, `queue draw` does nothing else, and both write them to `draws/` in the form of `export --draws`. `queue status` shows what is left. A failed draw never fails a count.
- **`rnaa runs`** lists the runs that are not counted yet, with state, time in it, attempts and last error. `rnaa status` names the last five.
- **`--wait SECONDS`** for all commands says how long to try while another computer has the project.
- **`export --draws DIR --per-run-values`** also writes the effective lengths, counts and draws of each run for samples with several runs, checked against the sample's own values.

### Changed

- **An edited metadata table is used by the next `resolve` or `run`**, which also names the runs that leave or join the project. Before, only the copy that the project had made counted, without a word.
  [Edited tables](docs/metadata-refresh.md#edited-tables)
- **Trimmed reads go straight into mapping** where they would be deleted after counting, as in a queue. Before, they were compressed, written, read back and decompressed. In a test with 10 public
  runs, a worker with 8 threads needed 13% less processor time, 17 to 25% less time, and 6 instead of 17 to 21 GB of local disk. Counts, effective lengths,
  read classes and unique counts stay the same. Joined mates still go through files. [When reads are not stored](docs/operations.md#runtime-behavior)
- A large file that has just arrived is read once for its checksum, not two or three times.

### Fixed

- **One run no longer holds up a project for days.** A run could be marked as `DOWNLOADING` although no command worked on it, after a damaged catalog was repaired, and `run` then waited for it
  without end. Such runs begin again. A download of which less than 1 MB arrives in 15 minutes ends with this reason, and `--min-success-fraction` (0.9 by default) decides
  whether the analysis goes on without it. [Partial failures](docs/operations.md#partial-failures-in-rnaa-run)
- **A command no longer waits without a word or an end** when another one on the same computer hangs. After SIGTERM, a command that hangs at a filesystem is stopped after 90 seconds.
- **Counting with all processors no longer waits for downloads.** Each download had reserved one, so that `quant.threads` equal to the number of processors could wait until all downloads had ended.
- A layout that is found in the reads of a run while `resolve` looks up others, as in a queue worker that takes new runs, is no longer undone. The run had to be repeated.
- **Queue workers no longer fill the disks of their nodes.** The archive and trimmed reads of a run were only deleted when no other run was being decoded or counted, or when the command ended. A busy
  worker of 0.14.2 never came to that point, and kept the reads of up to 150 finished runs. They are now deleted as soon as a run is counted, also in `rnaa run` with `--cleanup`. `queue status` shows what is left of finished runs, and the log says it too.
- **Workers on one node share one account of its disk.** Each had planned with four fifths of what was free when it started. They now count what the runs of all of them can still need, and keep `--keep-free GB`
  for other programs, by default a tenth of the disk and at least 20 GB. With less, a worker takes no new runs and says so.
- **The automatic number of connections no longer falls on a crowded line.** 0.14.2 decided after 2 turns of 6 seconds, which bursts could turn round. Now 3 to 12 turns are compared until the difference is
  larger than its uncertainty, and in doubt the number stays. Each file has at least 4 connections. The log says which speeds led to a decision.

## 0.14.2

**Isoform tests of studies with 7 or more biological samples in a group failed in 0.13.0 to 0.14.1**, always with "rsdeseq2 returned an incomplete or unexpected fit". No wrong
results came out of it: the command failed, and the results of the genes were not published either. With 0.14.2, repeat the `deseq2` command. Samples that were drawn are
found again if the project still exists.

Projects of 0.8.0 to 0.14.1 open unchanged and keep their references, reads and counts. New counts, effective lengths and draws are the same as before, and so are all tests
of studies with at most 6 samples in each group.

### Fixed

- **Isoforms are tested in groups of any size.** From 7 samples on, outliers are replaced and their transcripts fitted again, as DESeq2 does by default and as RNAA always did for genes.
  A study with 4 and 8 samples that had failed now completes, and one with 6 and 6 gives the same tables as before, byte for byte. In simulated data with 7 samples and an outlier, effects and p-values agree with DESeq2 1.47 in R to 6 digits. [Outliers](docs/guide.md#outliers)
- **A problem with the isoforms no longer takes the genes with it.** The gene results are published, the command still ends with an error, and `status`, the report and
  `deseq2_manifest.json` say what is missing and why. The same command tries again.
- **A design or contrast that cannot be fitted is refused before the bootstrap samples are drawn**, not half an hour later.
- **Paired-end runs in which no pair shows its fragment length** are named, when they are counted and in `status`. RNAA assumed 200 ± 20 bases without a word. `run_info.json` and
  `classes.kec` now name these values, so that `kallistors quant --from-classes` accepts the file. [Fragment lengths](docs/operations.md#runs-without-a-fragment-length)
- A cleanup that waits for another reader of the project no longer ends a finished command with an error. It tries for 10 seconds and then leaves a note.
- `deseq2` names counted runs that it leaves out.

### Added

- `deseq2 --no-outlier-replacement` keeps outliers, for genes and isoforms.
- **`deseq2 --bootstrap-cache DIR`** keeps the drawn samples where other projects find them, by the checksums of all they follow from. `export --draws --bootstrap-cache DIR` fills it.
  [Drawing once](docs/guide.md#drawing-once-for-several-projects)
- `export --draws` writes `SAMPLE.json` with the seeds, checksums, reference and order of the transcripts, and the same into the file. It continues where it stopped, `--shard I/N` divides the
  work between jobs, and a sample with runs that are not counted is refused.
- **Order in a queue.** `queue prioritize QUEUE FILE` and `queue create --priority FILE` say which runs come first, also while workers are active. `queue status` counts by group.
  `queue work QUEUE1 QUEUE2 ...` goes from one to the next. [Order](docs/queue.md#order-and-groups)
- `queue work --files N`. By default a worker fetches 2 files, and up to 8 while its processors wait for reads. `queue status` says for what the network waited.
- **Limits for biological samples**: `min_mapped_fragments` and `min_mapped_share` under `[qc]` ask the sum of a sample's runs, and `rnaa qc samples` lists those that fail.
  [Limits](docs/operations.md#limits-for-biological-samples)

### Changed

- **Queue workers with 4 threads finish 1.4 to 1.5 times as fast**, because a run is decoded while another one is mapped. Before, these steps followed each other. In a test with 7 human
  runs (5.8 GB), one worker needed 403 instead of 568 seconds on one node, and 709 instead of 1,051 on a busier one.
- The number of download connections is found by comparing each pair of numbers twice in turns, so that other programs on the line mislead it less.

## 0.14.1

Projects of 0.8.0 to 0.14.0 open unchanged and keep their references, reads and counts. New counts are the same as before.

### Fixed

- **Catalogs on cluster filesystems no longer get damaged.** The catalog is an SQLite database, and a second node that used the project, even with `rnaa status`, could
  damage it. On a network filesystem, commands now work on a copy on local disk, and the project gets a complete copy every 30 seconds and at the end. One computer at a time
  changes a project; the others can read it. SIGTERM loses nothing. `storage.catalog_dir` chooses the place.
  [Filesystems](docs/operations.md#filesystems)
- **A restart on another node does not read all files again.** Each node gives a cluster filesystem a device number of its own, by which known checksums did not count.
  A project with 986 GB of reads was read for hours, one file at a time and without a word.
- **`run --dry-run` counts the runs that would be counted again**, with the reason, such as missing read classes or bootstraps.
- **Two queue workers on one node can take the reference at the same time.** One of them could stop with "generation payload differs from its expected bytes".
- **`status` no longer shows old states as work.** It says what a command does now, on which computer, or that none has reported.

### Added

- **`rnaa export --draws DIR`** writes the bootstrap samples as one compact matrix for each biological sample, with its runs added up. Also for the runs of a queue.
  [Draws for each sample](docs/export.md#draws-for-each-sample)
- **`rnaa quant --recount`** counts selected runs again. `--bootstraps 0` now counts runs again that have no read classes. `rnaa quant --dry-run` says what would happen.
- **Files are checked in parallel at the start**, with progress. `run` uses the answers of ENA from earlier commands, so a restart does not ask for all accessions again.
- `status --json` has `now`, `states_are_stale` and `catalog_copy`.

### Changed

- `init` accepts projects on network filesystems, as above. `--allow-network-filesystem` is only needed with `catalog_dir = "project"`.
- The resource pool of a user whose home directory is on a network filesystem is in `/tmp` by default.

## 0.14.0

Projects of 0.8.0 to 0.13.0 open unchanged and keep their references, reads and counts. New counts are the same as before. **New projects count human reads
about twice as fast as with 0.13.0** (180 instead of 373 seconds for 3 runs with 8 threads), because bootstraps are drawn only when isoforms are tested.
The first test of isoforms takes longer instead: 3.4 minutes for 6 human runs, and seconds for the next contrast.

**The Linux program of 0.13.0 crashes on processors with AVX512 but without VNNI**, such as Intel Skylake servers (Xeon 6148, 6152, 5118), with
"Illegal instruction". Programs from `cargo install` are not known to be affected.

### Fixed

- **The crash above.** The build tool compiled one C library for newer processors than intended. The release build now checks the library.
- **Tasks of one worker no longer wait for each other's processors**, which could fail a run after five minutes, for example at the checksum of its download.
  Waits for memory or disk behind tasks that go on are not given up either. If one is, the failure is `temporary` and no longer `needs_resources`.
- **A failed download no longer ends `run` for all others** if the run was taken out of the project meanwhile, as queue workers do.
- **A queue worker can try a run again on which it failed before.** Such attempts had nothing to do and ended without a result.
- **Cleaning up reads the FASTQ files no more than once.** It read them again after each step of their way through the trash, and on a machine with slow checksums
  a queue worker gave up a counted run meanwhile. Workers now wait for the cleanup, and take no new run for which the disk has no room yet.
- **A queue worker goes on after a failure between adding and resolving runs.** It could only stop. A worker that is told to end now still records how much it used.
- Cleaning up no longer fails because a run has no counts yet. The record of a cancelled job says who or what asked for it.

### Added

- **Bootstraps from kept read classes**, with kallistors 0.11.0. Counting keeps `classes.kec`, 2 to 4 MB for a human run, and `deseq2` draws samples from it for
  the runs of its design, if it tests isoforms. They are the same samples as if they were drawn with the counts, and another number of them needs no reads.
  `quant.keep_classes`. [Genes and isoforms](docs/guide.md#genes-and-isoforms)
- **`deseq2.bootstraps`**, the number of samples for each run. Without it, about 200 are drawn for all runs together. The manifest has the number, seed and source for each run.
- **`rnaa export --classes DIR`** writes the classes of all runs into one file for each study, for kallistors.
- **`quant.fragment_length_threads`**, 2 in new projects. Paired-end counts depend slightly on the sample of fragment lengths, which followed the number of
  mapping threads in this and all earlier releases. Now it follows this setting, whatever `--threads` and the CPUs of a machine are. **Projects from before this setting behave as before**, and
  count like it if it is set to the `--threads` that they used. RNAA refuses to count or collect paired-end runs with another number than those that the
  project has, unless `quant.mix_fragment_length_threads = true`. Single-end counts do not depend on it.
- **Queue workers that cannot count stop**, with the reason in `queue status`, and use up no attempts of their runs (outcome `worker_failed`).
- **`queue status` and the metrics of `queue work` show how well workers used their threads and their network.** Records have the seconds of each step.
- **`resolve` asks for many runs at once**: 153 runs took 30 seconds instead of 27 minutes. It prints how far it is, and repeats what failed for a while.
- **`refs import` takes another project**, and references share their files on one file system. So does `queue create`.
- **`rnaa export --kallisto DIR --bootstraps N`** writes all bootstrap samples of runs in kallisto's format, for sleuth, tximport and analyses of your own.

### Changed

- **New projects have `quant.bootstraps = 0`** and draw when an analysis needs samples, as above. Projects that name a number in `rnaa.toml`, as those of 0.13 do, go on drawing with the counts.
  `quant.keep_bootstraps` is `false`, because all samples can be drawn again.
- **Files of a run are smaller**, 45 instead of 195 MB for a human run. Transcript names in `abundance.h5` are compressed. RNAA before this release cannot read the new files; this one reads all old files.
  Workers of this release finish a queue that 0.13.0 made. Use this release for `queue collect` then, too.
- `bootstrap_summary.h5` has 32-bit numbers, so that new results of isoform tests can differ from those of 0.13.0 in the seventh digit.

## 0.13.0

Projects of 0.8.0 to 0.12.0 open unchanged and keep their references, reads and counts. New counts are the same as before, and come with bootstraps.
**Counting human reads takes about three times as long because of them.** `quant.bootstraps = 0` counts as fast as 0.12.0.

### Added

- **`rnaa queue`: many batch jobs count the runs of one project.** Workers take runs from one list on shared storage, work on the disk of their node, and
  write results and a record of each attempt to one place. Failed runs are tried again according to their class, runs of a dead node are
  taken over, and `queue collect` brings the counts into the project. No database and no locks on the shared storage. [Queue](docs/queue.md)
- **50 bootstraps for each run**, with kallistors 0.10.0. All samples are kept in kallisto's format, about 95 MB for a human run, and their mean and spread in
  10 MB. Each run has random numbers of its own, so that uncertain splits do not agree between samples by construction. Counts from earlier releases
  stay valid; `quant --bootstraps 50` counts them again to add the samples. `quant.bootstraps`, `quant.keep_bootstraps`, `quant.bootstrap_seed`.
- **`deseq2` also tests transcripts**, and whether their share within the gene changes. Uncertain splits between similar transcripts count
  less, as measured by the bootstraps. Gene results do not change. `--genes-only` or `deseq2.isoforms = false` leaves it out, and
  `export --what isoforms` selects the tables. [Genes and isoforms](docs/guide.md#genes-and-isoforms)
- **`deseq2 --stagewise`** adjusts isoforms for the choice of their genes, for those who select genes first and then isoforms within them. By default both
  levels stay separate. [Genes first, then isoforms](docs/guide.md#genes-first-then-isoforms)
- **`--connections N`** for all downloads together and **`--cpu-threads N`** for everything that computes. The older options `--concurrency`, `--parts`,
  `--worker-budget`, `--workers` and `--threads` still work, and `--help` lists them under "Fine tuning".
- **A column `estimability`** in the tables of `deseq2`: `direct`, or `indirect` if no batch has both levels. The manifest has it too.
- **A warning if ENA lists an assay that the settings do not suit**, such as CAGE with counts scaled by transcript length.
  `counts_from_abundance = "raw"` and `deseq2 --counts-from-abundance raw` test the counts without such scaling.
  [Assays that are not ordinary RNA-seq](docs/non-standard-assays.md)

### Changed

- **RNAA finds the number of connections by measuring**, for all files together, and looks again every ten minutes. Before, each file searched for
  itself. `download.connections` sets a fixed number.
- **Reads extracted from archives are not hashed a second time**, and hashing is faster on processors without SHA instructions. One archive
  that took 101 s to extract spent 53 s on this.
- **Idle processors help the runs in work**, for extraction, trimming, abundance estimation and bootstraps. Counts do not depend on it.
- **FASTQ files in the old Phred+64 encoding are converted** when they are trimmed. Before, RNAA only said so.
- `resolve` always asks ENA for the library strategy, selection and source, also in older projects.
- **The tables of `deseq2` have one more column at the end**, so `deseq2` computes once more when you run it.

## 0.12.0

Projects of 0.8.0 to 0.11.0 open unchanged and keep their references, reads and counts. As after every release, `deseq2` and `corr` compute once more
when you run them, with the same results.

### Added

- **`--dry-run` for `run` and `deseq2`** checks the runs, metadata tables, design, contrasts, disk, memory and filesystem in seconds, and changes nothing.
- **The other source is used if the preferred one refuses a run**, with one line and an entry in the download manifest. `--no-fallback` or
  `download.fallback = false` forbids it. Before, a 403 of NCBI failed the run although ENA had its FASTQ files.
- **Copies of the project catalog.** `download`, `quant` and `run` keep the last two checked copies and replace a damaged catalog when they
  start. `rnaa doctor --repair` does it by hand. [Filesystems](docs/operations.md#filesystems)
- **A line that starts with `waiting:`** says what a command waits for: the needed and usable memory or disk, the directory, its filesystem and the time left.
- **Peak memory** of `download`, `quant` and `run`, on the console and in `--metrics-json`.
- **Notes on contrasts without a shared batch**, which are estimated through other conditions, and a list of the levels if no
  contrast is given. [Designs with many groups](docs/model-designs.md#designs-with-many-groups)
- A note if fewer threads are used than requested, if one mate of an excluded run is only a barcode, and if FASTQ files of your own have qualities in the old
  Phred+64 encoding.

### Changed

- **One accession that cannot be used no longer stops `resolve`.** It is named with its class, and the command ends with 3 or 4 like
  `quant` with a failed run. Before, one unknown accession in a list, or one re-registered run in a study, left the project without runs.
- **`rnaa run` stops before the first download if its design cannot be fitted** or lacks values. Before, it counted all runs first. `--until quant`
  counts without a design.
- **Adding the same metadata file again replaces its earlier version.** Before, both were merged. `status` lists the tables, and `resolve` says which
  runs join or leave the project.
- **`rnaa init` refuses network and cluster filesystems.** `--allow-network-filesystem` allows them. Existing projects go on with a warning.
- **A wait for disk space ends after one minute if no other task of RNAA could free any**, instead of after `resources.wait_seconds`.
- **One download speed.** `run` and `status` show the same number in MB/s, measured over ten minutes, and ETAs go by bytes. `download_speed_mib_per_second` of
  `status --details` is now `download_speed`.
- The largest source files are split, and long tests are in files of their own.

### Fixed

- **SRA archives are taken from the public copy on AWS** if NCBI lists several addresses. RNAA took the alphabetically first one, which refuses some runs
  with 403, such as SRR22540161.
- **Runs that NCBI registered twice**, such as SRR10092232 of GSE135624, use their FASTQ files from ENA. NCBI names the archive of the first registration, and this ended
  `resolve` for the whole project.
- **Archives with unknown qualities** above 93, such as SRR2454051, failed with "qualities outside the range of Phred+33".
- The line about the network limit printed speeds below 0.5 MB/s as 0, and read as if they were speeds of one connection.

## 0.11.0

Projects of 0.8.0 to 0.10.0 open unchanged and keep all results.

### Added

- **`rnaa run --until quant`** downloads and counts at the same time and stops there. It needs no sample metadata or design and
  has the exit codes of `quant`. `--until` also takes `download`, `normalize`, `deseq2` and `corr`.
  `run` could always overlap both steps, but it went on to differential expression.
  [Counts of many runs](docs/operations.md#counts-of-many-runs)
- **`rnaa run` takes the options of `download` and `quant`**, such as `--prefer`, `--concurrency`, `--parts`, `--preprocess`,
  `--strand`, `--threads` and `--workers`. They hold for this command only.
- **RNAA reports idle time.** `run` ends with the share of time in which the processors or the network had nothing to do.
  `--metrics-json` has it for all three commands under `utilisation`, with the total speed over time, the seconds of each step, and the seconds that each run
  spent downloading, waiting, extracting, trimming and mapping. `download` and `quant` say so if they ran one after the other for
  several runs. If more connections do not make the downloads faster, a line says that the connection is the limit.
- **A guide with the commands by task**, output files and exit codes: [docs/guide.md](docs/guide.md). `llms.txt` is the entry for language models.
  `rnaa --help` has examples and exit codes, and the options of `run` are in groups with their defaults.
- **Runs can be added to a working `rnaa run`**, with `rnaa add` and `rnaa resolve` from another shell. So one command can take
  study after study. [Feeding a running command](docs/operations.md#feeding-a-running-command)
- `rnaa status` names the next step, also as `next` in `--json`. `run` and `quant` end with the command that writes the counts.
- `run` warns before it starts if the design needs values that the sample sheet lacks.
- **`rnaa remove`** forgets accessions, filters and metadata tables. Before, one mistyped `--where` or a lost
  metadata table made a project unusable. Without arguments it lists them.
- **Submissions and experiments** (`DRA`, `ERA`, `SRA`, `DRX`, `ERX`, `SRX`) can be added like studies.
- **`rnaa add DRA008311`** works without `--id`. GEO accessions get an error that says what to use instead.
- **Filters can use every field of ENA**, such as `--where library_strategy=RNA-Seq`. RNAA did not ask ENA for
  this field, so the filter silently left no run.
  [Filters](docs/metadata-refresh.md#filters)

### Changed

- rsdeseq2 0.14.2. All results are bit-identical.
- **Large runs are downloaded and counted first**, so that one of them does not keep a few processors busy at the end. Before, the last
  accession came first. `--order accession` or `download.order` changes it.
- **`rnaa status` is short.** The lines for each run, result directory and QC decision are now in `rnaa status --details`. `--json` keeps all
  its fields.
- Progress leaves out estimates that are not known, analysis steps, and the disk needs of runs below 1 GB.
- **With `--trash-days 0`, automatic cleanup deletes files at once.** Before, they stayed in the trash until
  `rnaa storage files gc`. The default is still 7 days.
- **A filter without effect is reported.** `resolve` fails if a filter names an unknown field, or if a `--where`
  matches no run, and shows the values that the runs have. The previous selection stays.
  An `--exclude-where`, a sample or a metadata table that matches nothing gives a warning.
- **`rnaa add` checks everything before it changes the project**: accessions, filters and
  the columns, rows and library layouts of metadata tables.
- `rnaa refs prepare` warns if its options, such as `--cdna` and `--gtf`, differ from `rnaa.toml`. They are not saved, and
  a later `quant` uses the reference of `rnaa.toml`.

### Fixed

- **One failed download ended `rnaa run`**, also when other runs were being counted. The others are now finished, and the failed
  run is reported at the end.
- **`rnaa run --storage-limit` failed after five minutes above the limit**, although counting could still free space. It now waits as long as a
  run is at work, takes the size of the next archives into account, and removes used archives in between.
- **The download speed and its ETA ignored that several runs arrive at the same time.** With 8 runs at a time, the speed was shown
  about 8 times too low. `download_speed_mbps`, which was in MiB/s, is now `download_speed_mib_per_second`.
- **`normalize`, `deseq2`, `corr`, `export` and `resolve` wait for another analysis of the project** up to `resources.wait_seconds`. Before, they failed at once.
- **A design that cannot be fitted is explained**, for example `batch 'S1', 'S5' with condition 'untreated' (8 of 1944 samples)` share nothing with the other samples. `rnaa resolve` and
  `run` check it before anything is downloaded, and `rnaa doctor` too.
- **Counts made with `--prefer sra`** were marked as failed by a later `deseq2` when `rnaa.toml` had `prefer = "fastq"`. Now the counts stay, and RNAA names the settings to
  save in `rnaa.toml`, already when counting ends.
- Status 403 for a part of a file, as ENA answers to too many connections, now lowers the number of connections, like 429 and 503.
- `download`, `quant` and `run` repeat the warning about a project on a network filesystem, and catalog errors there name the cause.
- **The last archives were decoded one after the other** although processors were free. With 8 threads and trimming, one run took 5 of
  them and the next waited for 5 more. The waiting runs now share the free threads if the memory allows it, and one thread per run
  is no longer kept idle.
- `run` found a finished download up to two seconds late while processors were free.
- `--where Condition=A` never matched a column with a capital letter.
- `RNAA_METRICS=1` stopped every command. Every value now works; `0`, `false`, `no`, `off` and an empty one turn metrics off.
- The error for a lost metadata table names the table and how to forget it.
- `corr` says what to set in `rnaa.toml` if `deseq2` was run with another `--design`.
- The documentation is up to date with 0.10. The yeast example used the human reference for its counts, because its
  reference was given to `refs prepare` only.

## 0.10.0

### Upgrade

- Projects from 0.8.0 to 0.9.0 open unchanged. They keep their extracted and trimmed
  reads and their finished counts.
- `xsra` is not needed any more.
- **Downloads need a processor from about 2015 or later**, with AVX2, ADX and BMI2 on x86-64.
  RNAA names the missing instruction on others. [Linux support](docs/linux-support.md)

### Added

- **RNAA reads SRA archives itself.** Earlier releases started the program `xsra`, which had to be
  installed and crashed on some archives of aligned reads. The new reader is the crate
  [rsra](https://crates.io/crates/rsra), written in Rust from NCBI's public-domain sources.
  It gave the same reads as xsra for 141 archives of 72 runs from all kinds of instruments, uses several threads, and works with one
  CPU. RNAA starts no other programs now.
  [SRA archives](docs/sra-extraction.md)
- **Problems of an archive show up before it is decoded.** RNAA reads the lengths of all reads first, which takes
  about a second for 60 million spots. A wrong layout, incomplete spots, joined mates and
  too little disk space are reported then, and the disk space is exact.
- **Archives aligned to contigs of whole-genome projects work**, such as those aligned to a human reference with decoy sequences.
- **Failed layouts say what the reads look like.** `rnaa status --json` gives a run whose
  declared layout does not fit its reads `declared_layout`, `reads_per_spot`,
  `mean_read_lengths` and `suggested_layout`, so a script no longer has to read the error
  text. The line of the failed run at the end of `quant` and `run` has the same facts. Two
  reads of very different length get no suggestion, because one of them is probably a barcode
  or an index read.
- **RNAA can correct wrong library layouts itself.** With `extract.layout_mismatch = "archive"`
  or `--layout-mismatch archive`, a run that is declared `SINGLE` is used as `PAIRED` when
  its archive has two similar reads in each spot, and the other way round when it has one.
  `archive+joined` also pairs joined mates by their order. Paired reads must pass the check that
  `PAIRED_JOINED` uses. A layout from a metadata table always wins. By default RNAA
  refuses such runs, as before. [Layout conflicts](docs/sra-extraction.md#layout-conflicts)
- **Each corrected layout is on record.** The manifests of extraction and counts and
  `rnaa lineage` have the declared layout, the layout used, the rule, the read lengths and the
  pairing check. `rnaa status` lists the runs, and the sample sheet keeps the original value in
  `declared_library_layout`.
- **The same rules hold for FASTQ files from ENA.** RNAA compares their number with the
  layout before the download, and the reads after it. **A run that is declared `SINGLE`, but has the
  files `RUN_1` and `RUN_2` at ENA, is now refused.** With `download.prefer = "fastq"`, the
  default, earlier releases counted both files as single reads, so each fragment counted twice.
  SRR10969229 is an example. Finished counts of such runs stay as they are. They have two
  `FASTQ_SINGLE` files in `rnaa lineage --group download`. Set their layout in a metadata table and
  run `rnaa resolve` and `rnaa quant`.

- **Every run records where its reads went**: unmapped, in one or several genes, without a gene,
  the detected genes and the fragment length. `rnaa status --reads` prints this for all runs together with the
  reads that trimming dropped, and the report shows the share of ambiguous fragments.
  `quant.read_summary` or `--read-summary` can be `compact` (default), `full` or `none`. Counts do not
  change. [Mapped and dropped reads](docs/operations.md#mapped-and-dropped-reads)

- **RNAA explains why trimming excluded a run.** `quant` and `run` end with one line per excluded run: the
  limits that it crossed, the rates of its reads, and the path of its trimming report, which RNAA
  keeps. `rnaa export --per-run` writes these reports to `excluded/` and the rates to
  `excluded_runs.tsv`. [Trimming limits](docs/operations.md#trimming-limits)

### Changed

- **`SINGLE` accepts every archive with one read in each spot.** In SRR13281118, SRR8382182 and
  SRR8382183 the reads are stored in two blocks of different size. They cannot be paired, and
  RNAA also refused them as single reads. It now counts them one by one, with a warning, because
  both mates of a fragment can be among them.
- **Rust libraries replace C ones** for TLS, for the compression of trimmed reads, and in
  kallistors 0.9.1. Trimmed files, indexes and counts are byte-identical. SQLite remains, and zlib-ng remains until
  a fasterp release makes it optional, so building RNAA still needs a C compiler.
  [Reasons](docs/adr/0076-prefer-rust-libraries.md)

- rsdeseq2 0.14.1. Differential expression results are the same, and direct predictions of its local
  dispersion trend are faster.
- mincorr 0.5.1. Pearson correlation keeps its precision for values with a very large common offset.
  Correlations of expression values can differ in the last digits, and are computed again.
- kallistors 0.9.2. It also fixes wrong counts with indexes that Bioconda's kallisto wrote. RNAA is not
  affected, because it builds its own indexes. Counts are the same, except for a run whose
  abundances do not settle within the iteration limit of 10,000 rounds: it now stops exactly there,
  as kallisto does, and earlier counts of such a run are kept.

### Removed

- The settings `executable`, `child_memory_bytes` and `allow_remote_references` of
  `[extract]` have no effect. `rnaa.toml` may keep them.

## 0.9.0

### Upgrade

- Projects from 0.8.0 and 0.8.1 open unchanged and keep their finished counts.

### Added

- **Scripts can tell which failures are worth repeating.** `rnaa status --json` gives each
  failed run a `failure_class`: `permanent_data`, `needs_setting`, `needs_resources` or
  `temporary`, with the setting or resource when RNAA knows it. `download`, `quant` and
  `run` end with exit code 3 when every failed run would fail again unchanged, and with 4
  when some may succeed. Other errors still give 1.
  [Failed runs](docs/operations.md#failed-runs)

- **Archives of aligned reads work with the default settings.** RNAA fetches the reference
  sequences that SRR6129069, SRR16313925 and similar archives need, checks their
  published MD5, keeps them for later runs and records them in the extraction manifest
  and `rnaa lineage`. When xsra crashes, which happens at times with such archives, RNAA starts
  it again, up to three times. `extract.fetch_references = false` turns this off, and
  `extract.reference_cache` sets the directory.
  [Aligned archives](docs/sra-extraction.md#aligned-archives)

- **RNAA says why a preferred source is not used.** With `download.prefer = "fastq"`, a run
  without fitting FASTQ files at ENA falls back to its SRA archive. `download` now prints
  one line for such a run with the reason, and the download manifest records the source.
  Until now only the log file had a message.

- **Archives with incomplete spots can be used.** In SRR25432047 a quarter of the spots has a
  read of only one mate, and extraction failed with "expected spot 96276333, got 96276334".
  RNAA now names the problem and uses the FASTQ files from ENA when they fit. Without them,
  `extract.incomplete_spots = "skip"` leaves such spots out and records how many.
  [Incomplete spots](docs/sra-extraction.md#incomplete-spots)

- **Projects can share a prepared reference.** `rnaa refs export DIR` writes a reference with
  its checksums, and `rnaa refs import DIR` uses it in another project, on any machine,
  without network and without building the index again. The index and the counts are the
  same. [One reference for many projects](docs/shared-references.md)

- **Results of each run have stable names.** `rnaa export --per-run DIR` writes one directory
  per run with `abundance.h5`, `unique_counts.tsv`, `run_info.json` and the manifests. It adds
  `gene_counts.tsv`, the estimated counts and TPM per gene.
  [One directory per run](docs/export.md#one-directory-per-run)

- **FASTQ files on this computer can be quantified.** `rnaa add --fastq R1 [R2] --run NAME
  --sample NAME` adds one run, and `--fastq-table FILE` adds many. The files are used where
  they are, or copied with `--copy`. They get the same trimming, counting and manifests as
  downloaded runs, and the same files give the same counts. Lineage records their paths,
  sizes and SHA-256. RNAA never deletes files outside the project.
  [Local FASTQ files](docs/operations.md#local-fastq-files)

### Changed

- **Archives need much less disk space.** With trimming on, reads now go from the archive to
  trimming in memory, and the untrimmed reads are never written. The counts and the recorded
  SHA-256 of the untrimmed reads stay the same. `quant.fastq_retention` cannot keep the
  original reads of such runs. Runs without
  trimming, with joined mates or with reads above about 500 bases still use files.
  RNAA prints the disk space that a run needs at its peak before it decodes it.
  [Disk space](docs/sra-extraction.md#disk-space)
- **CPUs without SHA instructions lose less time.** Extraction and trimming
  took 48% longer there than on other CPUs, and now take 26% longer, because untrimmed reads are no longer hashed a second time.
  Hashing was 18% of the CPU time there, so the hash itself stays SHA-256.
  [Measurements](docs/operations.md#cpus-without-sha-instructions)
- **Extraction and trimming wait for disk space.** When another job has filled the disk,
  they now wait up to `resources.wait_seconds` before the run fails with the class
  `needs_resources`. Extraction failed at once before.
- **Logs of batch jobs are short.** When the output is not a terminal, `quant` and `run`
  write the status block once, and later only the lines that changed. The time and
  the ETA alone no longer repeat it every 10 seconds. The last lines name each
  failed run with its stage, cause and failure class.
- **Very deep runs need less reserved memory.** The estimate for a run with 93 million
  pairs is now about 12.4 instead of 14 GB, so it can be counted on a computer with 16 GB.
  The process uses less than 3 GB.
- `extract.fetch_references` replaces `extract.allow_remote_references`, which let xsra
  fetch sequences that RNAA neither checked nor recorded.
- `rnaa quant` now fails when a run of the project failed earlier and was not repeated,
  for example at download. It ended with success before.
- **One large file uses the connections of idle download slots.** `--concurrency` ×
  `--parts` is now the budget of the whole command, with at most 64 connections for one
  file. RNAA adds connections while the file arrives faster, and gives them back when the
  server answers 429 or 503 or the speed falls,
  but a slow network alone never leaves fewer than `--parts`. `--metrics-json` and the download manifest
  record the connections and MB/s of each file.

### Removed

- `rnaa storage migrate-views`, which converted results made before a project had a
  shared store. Those results stay valid as private files, and views that the command
  made earlier keep working.

## 0.8.1

### Upgrade

- Projects from 0.7.0 to 0.8.0 keep their counts, except those that 0.8.0 already
  asked to repeat. Results of runs that work do not change.

### Added

- **Runs with joined mates can be quantified.** Some paired runs, such as SRR12513944
  from a BGISEQ-500, hold all reads of one mate and then all reads of the other in one
  stream. RNAA recognises this pattern, and names it in the error and in `rnaa status`.
  Choose `library_layout` for such a run in a table for `rnaa add --metadata`:
  - `PAIRED_JOINED` pairs the reads of the two blocks by their order. It works with the SRA
    archive and with the single FASTQ file from ENA, which needs no `xsra`.
  - `SINGLE` counts each mate as a fragment of its own. It now works with the archive too.

  RNAA never pairs such reads by itself.
  [Joined mates](docs/sra-extraction.md#joined-mates)
- **A pairing check protects `PAIRED_JOINED`.** Before counting, RNAA maps the first
  million pairs as pairs and as single reads. The run fails if the mates do not fit
  together.
- The manifests and `rnaa lineage` record the declared layout, the pattern, the layout used
  and the numbers of the check. The sample sheet has a column `declared_library_layout` for
  layouts that a metadata table replaced.

## 0.8.0

### Upgrade

- **Projects quantified with `--strand forward` or `--strand reverse` need `rnaa quant`
  again**, with the original FASTQ files available. Those counts included reads of
  both orientations, see [Fixed](#fixed). Then repeat `rnaa deseq2` and `rnaa corr`.
- Counts of 0.7.0 and 0.7.1 made with `--strand unstranded` or `auto` stay valid.
  Older projects need `rnaa quant` first, as for 0.7.0.

### Added

- **`--unique-counts` for `rnaa quant` and `rnaa run`** counts, for every gene and both
  library orientations, the fragments that belong to that gene only. It shows
  antisense transcription and which counts rest on shared sequence. The counts
  come from the same mapping pass, which took 3-7% longer in two human libraries.
  Set `unique_counts = true` under `[quant]` to keep it on.
  [Unique counts](docs/operations.md#unique-counts-by-orientation)
- `rnaa export --what unique` writes the two tables of genes and samples, in the gene order
  of the gene counts. `rnaa survey` includes them, and `rnaa report` shows how each run's
  unique fragments split by orientation.
- Turning the option on does not change abundances or make existing counts invalid.
  Runs that are already quantified need their reads again. RNAA says how many, and
  keeps the counts of runs whose reads are no longer available.

### Fixed

- **`--strand forward` and `--strand reverse` now keep only reads of that library
  orientation**, as `--strand auto` does. Before, they set a search direction in
  the index and kept almost all reads. In a reverse-stranded human library
  `forward` counted 4.3 million of 4.4 million pairs; 0.25 million have that
  orientation. `unstranded`, the default, and `auto` were not affected.

- **FASTQ files of paired runs `SRR1…`, `ERR1…` and `DRR1…` are used again.** Their
  accessions contain "R1", so both files were taken for read 1. RNAA then downloaded the
  SRA archive, or failed where `xsra` is not installed. Run `rnaa resolve` in
  projects with such failed runs. Runs that were read from the archive hold the
  same reads and keep their counts.

### Dependencies

- kallistors 0.9.0, which counts both orientations in one pass. Its other results are
  those of 0.8.1. [Release notes](https://github.com/deminden/kallistors/blob/main/docs/releases/0.9.0.md)

## 0.7.1

### Upgrade

- **P-values in `module_fgsea.tsv` change.** Run `rnaa corr` with the same options
  to compute them again. `--fgsea-simple` keeps the previous method. Do not
  compare p-values of the two methods.
- Projects from 0.7.0 keep their counts. Differential expression, correlations,
  modules and over-representation (`module_ora.tsv`) give the same results.

### Changed

- **`rnaa corr` tests the pathways of modules with fgsea's multilevel method.**
  The previous permutation test could not report a p-value below about 0.001 with
  the default of 1,000 permutations, however strong the enrichment was. Results
  match R's fgsea 1.38.0 down to its limit of 1e-50.
  [Which enrichment to read](docs/module-enrichment.md#which-enrichment-to-read)
- The manifest records the method as `preranked_test`.

### Dependencies

- rsfgsea 0.5.1. Its multilevel method gives correct p-values when most genes have
  no correlation with a module. Those of R's fgsea are too large there. RNAA
  0.7.0 did not use this method.
  [Upstream changes](https://github.com/deminden/rsfgsea/blob/main/CHANGELOG.md)

## 0.7.0

This release removes the workarounds that a cohort of 872 public human samples
needed on a cluster.

### Upgrade

- **References and counts are computed again**, because kallistors is new. Run
  `rnaa quant` or `rnaa run` first, with the original FASTQ files available.
- **Counts of projects with a GENCODE preset change**, because the presets have
  fewer transcripts. Do not mix samples counted before and after this change;
  finish a running cohort with its version. Counts with your own reference
  (`refs.custom_cdna`) differ by less than 0.00000001 reads.
- `rnaa.toml` stores every setting, so existing projects keep the old limits on
  extraction and trimming. [Values to change](docs/releasing.md#upgrade-from-an-earlier-release)

### Faster

- **Quantification is about 2.6 times as fast on human samples.** Two libraries
  with 59 million read pairs take 43 instead of 113 seconds on an Apple M5, with
  less memory. [New engine](docs/adr/0073-use-the-reusing-quantification-engine.md)
- Distance correlation is 2.2 times as fast, and differential expression of a
  synthetic cohort 1.2 times, with identical results.
- **SRA archives are extracted many times faster.** A run of 21 million pairs
  went from 15 MB/s to 508 MB/s on an Apple M5, with identical reads. RNAA slept
  while the decoder waited for it, and updated its disk reservation for every
  64 KiB. [Extraction](docs/adr/0072-extract-in-blocks-and-read-archives-in-place.md)
- **Large files download over 8 connections** (`download.parts`, `--parts`).
  Resuming and checksums work as before, and servers without range support still
  work. [Parallel downloads](docs/adr/0069-parallel-downloads-keep-one-writer.md)

### Changed

- **Presets contain only annotated transcripts.** GENCODE v50 also has 26,378
  transcripts on patches and alternate haplotypes that compete with the primary
  gene for its reads. `refs.include_alt = true` or `refs prepare --include-alt`
  keeps them, now with their genes.
  [Preset references](docs/adr/0071-preset-references-follow-their-annotation.md)
- Quantification reserves the memory that a library of its depth needs. It no
  longer refuses deep human runs, and stops if the process itself reaches
  `resources.memory_mb`. Preparing the GENCODE v50 reference reserves 16 GB
  instead of 54, so a computer with 32 GB can do it. [Measurements](docs/adr/0070-estimate-equivalence-classes-from-depth.md)
- Extraction has no fixed 64 GiB limit. It derives the size from the archive and
  checks the free disk space first.
- Preparing a reference keeps less disk space free: 10 GB instead of 20 for
  GENCODE v50, whose index takes 1.4 GB.
- Trimming has no input limit by default. It was 1 GB of decoded reads.
- The archive is no longer copied before extraction.
- Linux executables run with glibc 2.28 and later instead of 2.38.

### Fixed

- `resolve` waits and asks again when ENA returns nothing for a run, then uses
  NCBI's description of it. It names both sources when neither knows the run.
- ENA downloads try HTTP when HTTPS fails, if ENA gave an MD5 to check.
- A prepared preset is used without contacting its server again.
- A run declared paired whose archive has one read per spot is reported as such
  before decoding. A `library_layout` column in a metadata table corrects it.
- Archives that need reference sequences from NCBI say so.
  `extract.allow_remote_references = true` lets xsra fetch them.
- `deseq2` and `normalize` name the settings that differ between the counts and
  `rnaa.toml`. They used to mark such counts as failed, so that correcting the
  file was not enough.
- A metadata table with only a `run_accession` column no longer applies its rows
  to every run without a sample accession.
- A run no longer looks busy, and is no longer skipped, when another worker
  starts a child process at the moment its previous stage ends.

### Dependencies

- kallistors 0.8.1, rsdeseq2 0.12.0, rsfgsea 0.5.0 and mincorr 0.5.0. All direct
  dependencies are at their latest stable versions.
  [Dependency audit](validation/dependencies/2026-12-25-0.7.0.json)

### Clearer output

- `quant` and `run` print one line for each failed run with the stage and the
  cause, and whether repeating can help.
- `download` says when a run has no FASTQ files and its archive is used.

## 0.6.3

- rsdeseq2 0.11.0. Differential expression results do not change: every exported
  table of four benchmark cohorts is byte-identical to 0.6.2.
- **`deseq2` and `run` warn when statistics can be wrong**: when the units of
  numeric covariates, such as age or minutes of ischemia, spoil the design; when
  genes did not converge; and when the dispersion search of genes stopped at its
  lower bound. DESeq2 1.54.2 has the same problems without saying so. Writing
  `scale(age)` instead of `age` in the design usually helps.
  [Reading the warnings](docs/model-designs.md#warnings-about-a-fit)
- The warnings are kept with the result, list the affected genes, and appear
  again when the result is reused and in `rnaa report`. ashr warnings are
  printed too instead of only logged.
- A fit that fails because of covariate units, for example with years, now says
  so and how to fix it.
- Designs whose genes need a slower second fit are faster, because those genes
  are fitted in parallel.
  [Upstream measurements](https://github.com/deminden/rsdeseq2/releases/tag/v0.11.0)
- Upgrading from 0.6.2 keeps trimmed reads, references and counts. Only
  differential expression and correlation are computed again. Projects from
  0.5.0 to 0.6.1 need `rnaa quant` first.

## 0.6.2

### Upgrade

- 0.6.2 opens projects made with 0.5.0 and later. Run `rnaa quant` (or
  `rnaa run`) once more before any analysis command, with the original FASTQ
  files available.
- **After this, new releases keep your counts.** Earlier versions recomputed
  references, trimmed reads and counts after every RNAA update. They are now
  recomputed only when kallistors, fasterp or their dependencies change.
  [Count identity](docs/adr/0068-keep-counts-across-releases.md)

### Fixed

- `normalize` and `deseq2` fail when there are no quantified runs. They used to
  report success without computing anything.
- `quant` and `corr` check for runs before preparing a reference. In a project
  without runs they used to start downloading the human reference.
- Runs that still wait for trimming are no longer reported as "excluded by QC
  gate", and a finished project no longer names a limiting stage.
- `resolve` gives up on a connection that never opens after 15 seconds per
  attempt instead of 90. It reports what it looks up and how many runs it found.

### Clearer output

- `--help` describes every command and option.
- `deseq2` and `corr` report what they wrote, and `deseq2` says when no contrast
  was given. `download` says when a project has no runs.
- Errors name the missing file, say how to create a project, and tell you to run
  `rnaa quant` when counts are out of date. `export --require-current` names the
  settings that differ from `rnaa.toml`.

## 0.6.1

- rsdeseq2 0.11.0. Differential expression now works for wide designs, such as
  a paired study with 80 or more patients. These runs stopped with "invalid
  dimensions for Cox-Reid weighted design determinant". RNAA's test case with
  101 coefficients now passes. [Wide-design results](bench/baselines/2026-12-23-rsdeseq2-0.11.0-wide-de-macos-arm64.json)
- In designs this wide, dispersions can differ from DESeq2 1.54.2, which
  continues with an infinite value where rsdeseq2 computes the correct one.
  [Upstream comparison](https://github.com/deminden/rsdeseq2/releases/tag/v0.11.0)
- Differential expression is faster for cohorts with hundreds of samples.
  [Upstream measurements](https://github.com/deminden/rsdeseq2/releases/tag/v0.10.0)
- Results for other designs do not change. Every exported table of four
  benchmark cohorts is byte-identical to 0.6.0.
- Upgrading: 0.6.1 opens projects made with 0.5.0 and 0.6.0. As with every
  engine update, run `rnaa quant` (or `rnaa run`) before any analysis command,
  with the original FASTQ files available.

## 0.6.0

### Upgrade

- 0.6.0 opens projects made with 0.5.0. Run `rnaa quant` (or `rnaa run`)
  first: normalization, differential expression and correlation stop with an
  error until the runs are quantified again with the new engines. This needs
  the original FASTQ files.
- **Adapters are now trimmed from single-end reads.** Earlier releases trimmed
  them only from paired reads. Trimmed reads and counts can change for any
  project that uses preprocessing.
- Differential expression also records genes that outlier replacement leaves
  with only zero counts when no other gene is refitted. They now report
  0/0/0/1 statistics, as DESeq2 does.
- `quant.preprocess_threads` defaults to 3 instead of 16. Existing `rnaa.toml`
  files keep their value; set 3 there to get the faster schedule.

### Preprocessing

- Trimming uses fasterp 0.4.0 from crates.io through its library API and
  follows fastp 1.4.0. Trimming alone is 1.7 to 4.7x faster on paired reads
  and up to 2x on single-end reads, and paired trimming peaks at about half
  the memory. [Preprocessing engine](docs/adr/0067-use-the-fasterp-library-api.md)
- With the new thread default, several runs are trimmed at once.
  Quantification with preprocessing is 1.2 to 1.6x faster on four benchmark
  cohorts than with 16 threads per run.
- QC counts reads for paired runs too, and the `max_duplication_rate` gate now
  works. The old engine always reported zero.
- Trimmed reads are written as independent 256 KiB gzip members, compressed in
  parallel with libdeflate. Quantification decodes such members in parallel.

### Quantification and differential expression

- kallistors 0.7.1 and rsdeseq2 0.9.3. The move from kallistors 0.6.4 made
  quantification 1.2x faster on the synthetic paired-end cohorts and 2.0x
  faster on the public yeast cohort, on an Apple M5 with 10 cores. Peak memory
  rises by 20 to 50%.
- Quantification loads the packed kallistors index, which keeps one k-mer
  filter for all runs instead of building one per run. With 40,000 synthetic
  genes it is 1.3x faster and peak memory falls from 2.4 to 1.0 GiB. The
  memory estimate now includes the filter.
- Parallel row loops no longer contend on one cancellation counter. The
  200-sample DE benchmark imports TSV abundances 2.2x faster.

### Storage and scheduling

- Digests of large inputs are kept between commands in `digests.sqlite`.
  Analysis commands no longer read the raw cohort again when it is unchanged.
  `rnaa lineage --verify` still reads every byte.
  [Digests and write order](docs/adr/0066-keep-file-digests-and-order-writes.md)
- Resource reservations are no longer flushed to the drive, and generations
  use ordered writes with one full sync per seal. Reservations left from
  before a restart are discarded.
- Threads that share a resource catalog queue for it, and lock and memory
  waits poll from 1 ms with back-off instead of every 25 to 50 ms.
- Publishing a run no longer scans the whole project catalog to estimate its
  own metadata memory.
- Together the storage changes make quantification of cohorts of small runs
  4.3x (200 runs) to 4.7x (2,000 runs) faster on macOS, and repeated DE
  commands 5 to 8x faster. Outputs are byte-identical. Peak memory with 2,000
  runs rises from 149 to 347 MiB.

### Dependencies and packaging

- All dependencies now come from crates.io, and the vendored copies of fasterp,
  nalgebra and statrs are removed. The portable beta function and the
  `libm::hypot` SVD used for edge p-values, residualization and design rank
  live in `rnaa-analysis`, with the licence notices of the crates they are
  adapted from. Recorded probability bit patterns are unchanged.
- mincorr 0.4.0 comes from crates.io instead of a Git pin, from the same commit
  (`766f8d4`).
- The seven workspace crates are prepared for crates.io. Scientific engines are
  pinned exactly, recorded in `rnaa-storage`'s manifest and checked against
  `Cargo.lock`, so builds without the workspace lockfile still report them.
- walkdir 3 reads directories relative to an open parent, so a directory
  replaced by a symlink during a scan is not followed.

## 0.5.0

- Differential expression algorithm version 11 uses rsdeseq2 0.8.0 and its
  Compatible fitting mode. Changes in GLM fallback can affect fitted
  statistics, VST and downstream correlation and module outputs. The
  synthetic and airway oracles use DESeq2 1.54.0.
  [Upstream release](https://github.com/deminden/rsdeseq2/releases/tag/v0.8.0) ·
  [Scientific validation](validation/scientific/README.md)
- The Cox–Reid determinant can exceed the numeric range in wide full-rank
  designs. The 101-coefficient qualification fixture still reproduces that
  limit in rsdeseq2 0.8.0. [Design diagnostics](docs/model-designs.md)
- Project catalogs use RNAP version 2. Archive downloads advance directly to
  `EXTRACT_PENDING`, FASTQ downloads advance to `VERIFIED`, and failed
  download verification records `DOWNLOAD_FAILED`. Quantified runs retain
  `QUANT_DONE` after input cleanup. Start a fresh project for version 2.
- Removed the unused standalone resource-pool recovery API and airway-only
  concordance command. [Current entry points](docs/adr/0063-remove-unused-recovery-and-concordance-entry-points.md)
- Status and quantification startup preserve failed download states and
  their diagnostics when the only evidence is an older input registration.
  Retry those downloads with `rnaa download`. [Download state ownership](docs/adr/0064-use-recorded-download-outcomes.md)
- Kallistors 0.6.4 shares hdf5-pure 0.48.0 with RNAA. Quantification
  continues to share one prepared index across compatible samples.
  [Index sharing](docs/quant-index-sharing.md)
- Fresh journaled HFS+ archive downloads can authenticate the installed
  file with one SHA-256 pass. The installed-file digest remains the fallback
  for resumed transfers and unavailable write proofs.
  [Archive verification](review/reports/WP1.md#qualify-journaled-hfs-archive-verification-in-the-download-cli)
- Preprocessing buffers compressed FASTQ output under its disk and memory
  reservations. The pinned 200-library workflow reduced median preprocessing
  and quantification time from 44.23 to 40.00 seconds against the 0.4.0
  archive. [Workflow measurements](review/reports/WP6.md#qualify-buffered-workflows-on-both-pinned-cohorts)

## 0.4.0

### Upgrade

- Start a fresh 0.4.0 project and rerun the stages you need. Project catalogs
  use the RNAP format at version 1, and shared stores use schema 6. Use the
  producing RNAA version to export older results before switching. Preserve
  the old catalog and payloads together. [Upgrade guide](docs/releasing.md#upgrade-from-an-earlier-release)
- Numerical stages and export use native HDF5. The retained TSV conversion
  and legacy ownership import commands were retired. Export current results
  to TSV, CSV, or AnnData as supported by the selected artifact.
  [Export guide](docs/export.md)
- QC eligibility requires a sealed preprocessing report. DE reports require
  the cohort QC record emitted by the current producer. Use the canonical CLI
  spellings shown in help. [QC evidence requirements](docs/adr/0055-require-current-qc-evidence.md)

### Scientific analyses

- Differential expression algorithm version 10 uses rsdeseq2 0.7.0. The
  150-gene replay saw changes at floating-point precision for one gene and
  identical adjusted p-values. Independent R fixtures cover real airway
  and GTEx counts, including outlier replacement in a 22-vs-30 comparison.
  [R-reference validation](validation/scientific/README.md)
- DE supports alternate contrasts, Wald fold-change thresholds,
  configurable independent filtering, likelihood-ratio tests and ashr
  shrinkage. Normalization emits cohort QC with sample correlations,
  PCA and diagnostics for potential confounding.
  [Model designs](docs/model-designs.md)
- Correlation uses mincorr 0.4.0 with Gaussian-rank, distance correlation,
  symmetric Chatterjee ξ, Pearson, Spearman, Kendall, bicor and hellcor.
  Pearson and Spearman edges support p-values and exact Benjamini–Hochberg
  adjustment over defined unordered pairs. Covariate adjustment uses
  portable residualization and design rank calculations.
  [Correlation methods](docs/correlation-resources.md)
- Correlation algorithm revision 14 makes constant expression rows exactly
  zero when the adjustment model spans the constant vector. Pairs involving
  those rows are excluded from edge output and multiple-testing adjustment.
  Rerun correlation to produce revision 14 results.
  [Correlation adjustment](docs/correlation-adjustment.md)
- Module analysis supports a configurable neighbour count, community
  resolution, eigengenes, over-representation and optional ranked
  enrichment. [Module analysis](docs/module-enrichment.md)
- Kallistors 0.6.3 shares hdf5-pure 0.48.0 with RNAA and indexes concatenated
  gzip references on one CPU. Paired fragment-length sampling is repeatable
  at a fixed effective mapping thread count. Reusing a paired result requires
  the same effective mapping thread count. Abundance and effective lengths
  can differ from 0.6.1. [Quantification resources](docs/quant-index-resources.md)

### Performance and operations

- Streaming preprocessing uses fasterp 0.4.0+rnaa.1. Quantification checks
  the bytes read while decoding FASTQ and reuses verified reference
  digests. The measured six-library counter gate sees one decode pass per
  FASTQ and zero private HDF5 copy bytes.
  [Performance evidence](review/reports/SUMMARY.md#headline-numbers-same-machine-apple-m5)
- Resource reservations cover the principal ingest, model, matrix and
  publication phases. Commands accept metrics flags for timings, I/O and
  typed failure conditions. Local catalog and pool files need a filesystem
  that supports locking and atomic renames. [Operations guide](docs/operations.md)
- Commands preserve user-owned `rnaa.toml`. CLI overrides apply to one
  invocation, and automatically resolved reference releases are recorded in
  `rnaa.lock.toml`. [Configuration precedence](docs/adr/0023-user-owned-configuration.md)
- Export records provenance and can validate current cohort membership,
  admission, design or reconstructed scientific requests. `rnaa report`
  writes one Markdown summary per export. [Export guide](docs/export.md)
- Current project generations and shared views use verified, immutable
  payloads. Cleanup and reuse preserve ownership across interrupted
  operations. [Shared store](docs/shared-storage.md)

## 0.3.1 — 2026-11-05

- Update `rsdeseq2` from 0.3.1 to 0.4.0, including upstream model and numerical
  corrections. Independent pinned R-reference tests remain the acceptance gate.
- Integrate `fasterp` GitHub main revision `dcca6ad25e238ecfb4c2372ae5d4c83b6cc68281`
  (upstream package version 0.2.1), preserving RNAA's bounded native API. RNAA
  continues to use its bounded native path; upstream's newer compatibility engine
  is available in the vendor library but is not silently substituted for it.
- Bump preprocessing request and processing identity to revision 4. Earlier
  preprocessing results cannot be mistaken for outputs from the updated engine.
  Reprocessing may require recoverable original inputs; retained historical
  results are preserved. Dependency lock changes also affect cache identities.
- Update direct registry dependencies and compatible lockfile selections; see the
  [dependency audit](validation/dependencies/2026-11-04-0.3.1.json).
- Add upstream compatibility and WebAssembly checks to CI, alongside independent
  scientific references and bounded processing regression tests.

## 0.3.0 — 2026-10-31

This release consolidated the development work since 0.2.1, including incompatible
catalog and CLI changes. See the gates in [the release guide](docs/releasing.md).

### Added

- Durable attempts, leases, cancellation and fenced publication of complete output
  generations, with recovery and retained producer history.
- Cohort membership, biological-sample pooling, typed designs, controlled metadata
  refresh, retained QC decisions and separate ingest/analysis progress.
- Content-addressed shared storage, dependency lineage and reversible cleanup of
  eligible inputs, generations and tracked unpublished work.
- Independent, pinned scientific fixtures for import, normalization, differential
  expression, five correlation methods, PCA and module enrichment.
- A common local resource pool for downloads, reference preparation, preprocessing
  and quantification, plus bounded input/index preflight and shared resident indexes.
  Correlation adjustment and network computation also reserve estimated resources;
  other analysis phases are not yet fully admitted.
- Operator guides, dependency audits, scale probes and source-bound check evidence.
- Native Ubuntu ARM64 qualification and a CI matrix covering Linux x86-64/ARM64,
  macOS ARM64 and the declared minimum Rust compiler.
- Candidate archive/source-install verification, automatic-resource smoke checks
  and refusal to package an executable with the wrong workspace version.

### Changed

- Doctor provides read-only catalog/configuration checks and a JSON report. The
  vendored S3 client is updated to 1.157.0. Its lockfile change alters the recorded
  dependency fingerprint, so previously cached references, preprocessing,
  quantification and analysis may need recomputation; retained history is preserved.
- `status --json` reports structured active-cohort progress, stage outcomes,
  reference selection, storage, generation heads and diagnostic errors. A stale
  cohort produces an explicit reason and null active progress.
- `export` writes TSV or CSV tables from verified sealed analysis generations,
  verifies the bytes actually consumed, and records provenance and output hashes
  with bounded, cancellable manifests and atomic no-replacement publication. Exported
  generations are frozen snapshots and are not revalidated against current settings.
- `survey` combines compatible frozen analysis and correlation generations with
  sample metadata summaries, provenance and checks on sample and gene identities.
- Interrupted tracked exports and surveys are reconciled on the next export or
  survey after the prior lease expires, preserving staging for inspection.
- Export and survey can optionally require current active-cohort membership;
  other scientific inputs and settings are not revalidated by this check.
- An additional admission check compares QC eligibility, quantified abundances
  and the selected reference without refreshing QC decisions.
- An optional design check reconstructs the recorded model from current used
  sample metadata; other scientific settings remain outside its scope.
- `--require-current` reconstructs supported current scientific requests and
  checks saved module options, pathway contents and selected external matrices;
  it fails closed when the relevant current inputs cannot be established.
- Correlation computes tiled outputs with bounded top-k state; module scores use
  standardized first principal components with deterministic signs. Gene selection
  and matrix adjustment process rows incrementally; adjustment and primary network
  output enforce their reserved byte limits, and network work checks cancellation
  between groups of tiles.
- Reference preparation consumes every gzip member, plans decoded input and graph
  shape before building, and keeps temporary work inside recoverable generations.
- Reference requests use algorithm revision 2. Older references may rebuild once;
  retained generations remain available. Resource-only changes preserve valid reuse.
- Large workflow files are split around ownership, input planning, publication,
  resource guards and recovery responsibilities.
- Direct registry dependencies use the audited stable releases. `mincorr` remains
  pinned to a Git revision; vendored `fasterp` retains documented RNAA patches.

### Upgrade notes

- Back up an idle project, including its SQLite catalog, configuration, generations
  and any shared store, before opening it with this release. Schema upgrades run
  when the catalog opens. Downgrading an upgraded catalog is not supported; restore
  the backup with its matching executable instead.
- All commands sharing a resource pool must use the same pool configuration.
  Analysis and some publication paths still fall outside this pool.
- Consult [FASTQ limits](docs/fastq-preparation.md) and
  [reference/resource limits](docs/resource-reservations.md) before large jobs.
- DESeq2 replacement is deferred. Production continues to use `rsdeseq2 0.3.1`;
  this release does not claim to fix the separately tracked engine issues.

### Known limits

SRA extraction is incomplete. Export and survey use frozen results; current-settings validation is optional
and limited to supported inputs. Cross-project
semantic result reuse, some cleanup/recovery classes, prompt cancellation inside
native computations and supported-host production qualification remain open.
The release inventory retains dependency licenses; mincorr licensing review is
deferred by user instruction. Production-scale qualification remains incomplete.
