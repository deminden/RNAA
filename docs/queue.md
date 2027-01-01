# Many batch jobs, one list of runs

`rnaa queue` lets any number of jobs of a cluster count the runs of one project. Each worker takes runs from a shared list, works on the
local disk of its node, and writes only finished results to the shared storage. No wrapper script is needed.

## Steps

```bash
# 1. On a login node or in a small job: the runs, the settings and the reference
rnaa --root project init
rnaa --root project add SRP000001 SRP000002
rnaa --root project resolve
rnaa --root project refs prepare
rnaa --root project queue create /shared/me/queue

# 2. As many workers as you like, each in a job of its own
sbatch --array=1-20 --cpus-per-task=8 --time=24:00:00 --wrap "exec rnaa queue work /shared/me/queue"

# 3. At any time
rnaa queue status /shared/me/queue

# 4. For an analysis: bring the counts into the project
rnaa --root project queue collect /shared/me/queue
rnaa --root project deseq2 --design '~ condition' --contrast condition treated control
```

The settings under `[refs]`, `[download]`, `[extract]` and `[quant]` of the project hold for all workers. Workers know every run from the
project, so they do not look it up again. The reference is built once. On the file system of the project, the queue shares its files, so that several queues need no more space.
`rnaa refs import OTHER_PROJECT` gives a second project the same reference, again without a copy.

**Paired-end counts depend slightly on `quant.fragment_length_threads`** (2 by default). RNAA samples fragment lengths as this number of mapping threads did in
earlier releases, however many threads there are. `queue create` fixes the number, so that workers of any size count alike. To count like earlier runs, use the number of mapping threads that they had. In projects made before
this setting, that is `quant.threads`, or `--threads`. `queue collect` refuses runs that were counted with another number than the project has, unless
`quant.mix_fragment_length_threads = true`. Single-end counts do not depend on it.

`queue create` again with the same directory adds the project's new runs, also while workers are busy, and takes over
corrected metadata such as a layout. It refuses other settings or another reference, because the counts would not fit together.

## Workers

| Option | Default |
| --- | --- |
| `--local DIR` | `$TMPDIR` or `/tmp`. Must be a disk of the node, not a network filesystem |
| `--cpu-threads N` | The CPUs of the batch job |
| `--memory GB` | The memory of the Slurm job, or a share of the node by the CPUs |
| `--disk GB` | What is free there, without `--keep-free` |
| `--keep-free GB` | A tenth of the disk, and at least 20 GB, stay free for other programs |
| `--files N` | 2 at once, and up to 8 while processors wait for reads |
| `--connections N` | Found by measuring |
| `--max-hours H` | None. In a Slurm job, no run is started in its last 20 minutes |

A worker downloads ahead while it counts, starts as many runs as its disk holds, and ends when nothing is left for it. It deletes the reads of a run as soon as the run is counted. If the job is cancelled
or reaches its end, it gives its unfinished runs back at once. For
this, the signal has to reach it: start it with `exec`, as above, or as the last command of the script with `exec`. It deletes its files on the node when it ends.

On one node, one worker with 32 CPUs needs less memory than four with 8, because the index of the reference is loaded once per worker:
about 2 GB for human transcripts. Several smaller workers use the free places of a busy cluster better.

### The disk of a node

Workers on one node that share `--local` keep one account of its disk. Each tells the others what its runs can still need, and takes a run only if `--keep-free` stays free besides. Otherwise it finishes the
runs that it has, and `queue status` says `no disk for more runs`. A worker that has none left waits 20 minutes for room and then ends. Workers whose jobs have a private `/tmp` do not see
each other's files, but in this case Slurm usually gives each job its own space. Workers before 0.15.0 do not take part.

### Threads for each worker

Ask for 4 to 8 threads. With fewer, the trimming of one large run holds up all others. With more, one worker often waits for its downloads. In a load test with
153 runs and 100 bootstraps, four workers with 4 threads each had 2.4 of them at work on average, and all idle for 2 to 4% of the time. Their network was idle for
80 to 88% of the time, so more workers would have finished sooner.

`rnaa queue status` says how much processor time is unused. `unused_cpu_last_hour` is what the system measured for the programs of the active workers in the last hour, or since they began. If it is above a third, use fewer threads for each worker.
`unused_cpu` covers all ended counting commands since the queue began, also those of ended workers and earlier versions. It counts the threads that runs and drawings reserved, so that a thread which only fetches files is unused there, and it is usually higher.
The [lines of the workers](#what-the-workers-do-now) have the last hour of each worker.
If a queue draws bootstraps with the counts, they take most of the time of a run: 2 to 4 processor-seconds for each sample of a human run with 250,000 transcripts or more.
Queues from new projects do not. Their runs keep [the classes of the reads](guide.md#genes-and-isoforms), from which `deseq2` draws the samples that it needs, also after `queue collect`.

`network_waited_for` in `queue status` says why no file arrived: `counting` (all runs of a worker are here and wait for its processors or memory), `disk`, `no_runs_left`,
`new_project` (a worker makes its local project anew after 150 runs) or `ending` (the time of the worker is over, or it was drained or stopped; runs may be left for others). If it is mostly `counting`, more files or connections do not help, but more workers do.

A worker takes no more runs while at least two are ready and last for 20 minutes at its own speed, which it measures from the runs that it counted. It also looks at the runs that still
arrive: if they and the ready ones last for 40 minutes, it waits. Its other runs stay in the queue for workers that have nothing to count, and use no disk.

Queues that were made before 0.15.3 have `match_cache_mb = 64` in their `rnaa.toml`. With 256, the default since then, mapping a human run took 38% less processor time in a test, with the same counts and about 0.2 GB more memory for each run that is
mapped. You can change it in the `rnaa.toml` of the queue at any time. Workers of all versions read it when they start.

### A worker that cannot count

If a worker cannot count anything, for example because the processor of the node lacks an instruction or the job has too little memory, its runs go back with the outcome
`worker_failed`. This does not use up one of their attempts. It then tries single runs, and stops after three failures in a row, or at once if the program does not suit the processor:

```text
$ rnaa queue status /shared/me/queue
runs            153
done            121
...
attempts        121 done, 3 temporary, 9 worker_failed
unused_cpu      31% (14.2 h) of all ended commands since the start
worker_stopped  sonic55.compute-1498921-755205  sonic55.compute  no run can be counted on this machine: `rnaa run` was killed, which often means ...
```

A worker whose disk cannot hold a download leaves that run to others, and stops if nothing else is left.

`logs/WORKER.log` has the details. Exclude the node or give the job more memory, and start another worker.

### The memory of a worker

`--memory` is the limit for the whole counting command: the index, which stays, and the runs in work. Freed memory goes back to the system after each run, so a worker may count for days.
Near the limit, a command maps one run at a time. If it goes above the limit all the same, the run that is mapped then need not be the reason. The command finishes the other runs in work and ends,
and a fresh one counts this run first and alone. Only a run that does not fit even then is recorded as `needs_resources`. `rnaa run` outside of a queue does the same.

Versions before 0.15.1 recorded the first case as `needs_resources` too. A worker of 0.15.1 takes such runs again, as long as they have attempts left.

## What the workers do now

`rnaa queue status` has a line for each active worker, which is at most half a minute old:

| Column | Meaning |
| --- | --- |
| `speed` | MB/s in the last ten minutes, while a file arrived |
| `receiving` | The part of these minutes in which a file arrived |
| `connections` | Open now |
| `not_begun`, `downloading`, `ready`, `counting` | Its runs. `ready` ones wait for processors or memory |
| `threads` | Threads at work, of those that it has |
| `free_disk` | On the disk of its node |
| `of_finished_runs` | Reads of counted runs that are still on this disk. They go within seconds, so this should be near 0 |
| `waits_for` | Why no file arrives, if none does. The reasons are those of `network_waited_for` above |
| `unused_cpu` | Processor time that the programs of this worker did not use in the last hour. Only on Linux, after a minute |

`workers_wait` counts these reasons over all workers. If a worker receives its files more than five times slower than the median of the others, a note names it:

```text
note: sonic52 fetches 4.6 MB/s, others 36 MB/s; consider another node, and `rnaa queue drain QUEUE sonic52-1498921-755205` for this one
```

The network of a node can be slow for all of its programs, and then no setting of RNAA helps. With `--json`, the same is under `live` of each worker, `waiting_workers` and `slow_workers`.

## Ending a worker

```bash
rnaa queue drain /shared/me/queue sonic52                      # an identifier, a node or a batch job
rnaa queue drain /shared/me/queue sonic52 --now-if-under 0.3   # also give back downloads of which less than 30% is here
```

The worker gives back at once what it has not begun, finishes the other runs, takes no new ones and ends. `SIGUSR1` to `rnaa queue work` does the same,
for example with `scancel --signal=USR1 JOB`. Runs that go back lose no attempt. Workers before 0.15.0 do not know this. Cancel their jobs instead, and they give back all their runs.

## Order and groups

Workers take the largest runs first. A table changes that, at the start or while they work:

```text
run_accession   priority   group
SRR0000001      20         pilot
SRR0000002      10         package-1
```

```bash
rnaa queue prioritize /shared/me/queue order.tsv        # or: queue create ... --priority order.tsv
```

The highest number comes first, and runs without one have 0. Workers look at it whenever they take a run; runs in work go on. Each table changes only the runs and columns that it has. With groups,
`queue status` counts each of them. The columns are separated by tabs, and `group` is optional.

With many workers, many groups are begun and few are complete. `rnaa queue prioritize /shared/me/queue --complete-groups` lets workers finish groups that are begun
before they begin others of the same priority; `--complete-groups=5` also before those whose priority is higher by up to 5. Of the begun groups, the one with the fewest runs left comes first. `--complete-groups=off` ends this. `queue create` has the option too.
It is off by default. Workers before 0.15.0 do not know it.

`rnaa queue work QUEUE1 QUEUE2 ...` goes to the next queue when nothing is left in one, and passes those without work. Workers of earlier releases ignore the order.

## Bootstrap samples

```bash
rnaa --root project queue create /shared/me/queue --draws 100 --draw-seed 7
```

lets the workers also draw 100 bootstrap samples of each counted run. The command works for a queue that exists too, also when it is finished. Counting comes first: a worker draws only with threads that no run uses, and the
drawing rests as soon as a run wants them. A worker without runs to count draws those that others counted. Only the read classes are needed, and no index.

```bash
sbatch --cpus-per-task=4 --time=8:00:00 --wrap "exec rnaa queue draw /shared/me/queue --follow"
```

starts a job that only draws. It needs no internet and hardly any local disk, so it suits nodes with a slow line. It ends when no counted run is left, and with `--follow` when no worker counts either.

100 samples of a human run take about 150 processor-seconds, which can be more than the threads that counting leaves idle. Then the draws fall behind. Instead of guessing how many jobs should only draw, let the workers decide:

```bash
rnaa queue work /shared/me/queue --max-undrawn 20
```

While more than 20 counted runs lack samples and nobody draws them, this worker finishes the runs in work, begins no other, and draws with all its threads. Its downloads go on. A worker claims the run that it will draw at once, so that no more
workers change than there are runs too many. It counts again when a quarter fewer than 20 are left. If thousands of counted runs lack samples, all workers with this option draw until they are done. Without the option, counting comes first.

`draws/RUN.h5` and `draws/RUN.json` are the same files as those of [`rnaa export --draws`](export.md) for one run. The seed of a run is the first 8 bytes, as a little-endian number, of the SHA-256
of `<seed> <run>`, and `kallistors quant --from-classes` with it gives the same samples. Without `--draw-seed`, the seed is `quant.bootstrap_seed`, and the samples are those of the project.

`queue status` shows how many runs have their samples. If the samples of a run cannot be drawn, its counts stay as they are, `draws/RUN.failed` has the reason, and `queue retry` lets workers try again.
Workers before 0.15.0 only count.

Turned on for a queue with counted runs, `--draws` is for them too. If their samples exist elsewhere or are not needed, add `--draws-from-now`, which leaves out all runs that are counted at this moment, or `--draws-except runs.txt` with
one accession in each line. Both fill `draws-except.txt` in the queue, and later calls add to it; remove a line to have the samples of a run after all. `queue status` counts these runs apart. Workers of 0.15.0 and 0.15.1 do not know the list and
draw the runs all the same, with the same samples as others.

## Results

| Path in the queue | Content |
| --- | --- |
| `runs/RUN/` | What `rnaa export --per-run` writes: abundances, gene counts, read classes, reports, manifests |
| `draws/RUN.h5`, `draws/RUN.json` | Bootstrap samples, if the queue wants them |
| `records/RUN.N.OUTCOME.json` | How attempt `N` of a run ended, where, with which limits, why, and the seconds of each step. The record of an excluded run is `RUN.N.needs_setting.json`, a name that workers before 0.15.3 know, with the empty file `RUN.N.excluded_by_quality` beside it; `outcome` in the record is `excluded_by_quality`. The same holds for `stalled` |
| `workers/WORKER.json` | What a worker did: attempts by outcome, how well it used its threads and its network, and why it stopped |
| `logs/WORKER.log` | Output of the commands of one worker |
| `resolved.tsv`, `rnaa.toml`, `options.json`, `reference/` | What the workers start from |

A directory in `runs/` appears only when it is complete.

## Failed runs

| Outcome | What happens |
| --- | --- |
| `temporary` | Tried again by any worker after 1, 5 and 30 minutes, up to four attempts (`queue create --max-attempts`) |
| `needs_resources` | It did not fit alone in a fresh process, or found too little disk. Tried again by a worker with at least half as much memory or disk again. `needs_larger_worker` in `queue status` names the runs that no worker at work can take; start a larger one for them |
| `needs_setting` | Waits for you. `needs` in the record names the setting |
| `permanent_data` | Not tried again |
| `excluded_by_quality` | Too few of its reads passed trimming, by the limits under `[quant.qc_gate]`. `reason` in the record has the limit and the rates. Not tried again, and counted among the failed ones. A run from an SRA archive is excluded before it is decoded if the lengths of its reads alone decide it, as with a barcode of 8 bases for one mate |
| `stalled` | It did nothing and used no processor time for 20 minutes, twice, the second time with its reads in files between all steps. Not tried again by itself. Please report it with the log of the worker |
| `worker_failed` | Taken by another worker at once. The first six of a run do not count as attempts |

**Runs that hang.** Two checks end what would otherwise wait for ever. If no read moves between extraction, trimming and mapping for 10 minutes and the process only waits, the run goes on through files at once.
If a whole counting command does nothing for 20 minutes, the worker ends it, starts another, and passes the reads of that run through files. The other runs of the worker go on. `queue status` names workers
that count without using processor time for 15 minutes, also those of earlier versions, which cannot end such a run themselves:

```text
note: sonic52 counts but used no processor time for 60 minutes; one of SRR35407208 may be stuck. End the job of worker sonic52-1498921-755205: its runs go back to the queue, ...
```

If a node dies, its runs are taken over after 15 minutes, and a worker without other work waits for them. Such an attempt counts, so a run that kills its worker cannot do so for ever.

`rnaa queue retry QUEUE` puts failed runs back, except those with `permanent_data` and `excluded_by_quality`; `rnaa queue retry QUEUE RUN...` takes any run. To give excluded runs another chance, change the limits in the `rnaa.toml` of the queue, name the runs, and start new workers. `rnaa queue stop
QUEUE` lets workers finish what they have and take no more, until the next `retry`.

A run that is interrupted because its command ends is no failure: the same worker goes on with it. A wait for processors or memory behind other tasks is `temporary`, and `needs_resources` means
that the worker as a whole is too small.

`rnaa queue status --json` has the same numbers for scripts, `failures` with the last record of each failed run, and `ended_workers`. `rnaa --metrics-json FILE queue work` writes the same
`utilisation` block as for `rnaa run`, for all runs of the worker.

## Collected counts

`queue collect` checks each file against its checksum and the reference against the project's. It can run while workers are busy, and again later for the rest.
`quant` and `run` do not count collected runs again.
The project then holds the abundances, unique counts, the read classes or the summary of the bootstraps, and the trimming reports, which its own `[quant.qc_gate]`
judges. It treats them as counts from outside: manifests and all bootstraps stay in the queue.

## Why there is no database on the shared storage

SQLite and file locks are not reliable on many cluster filesystems. A worker owns an attempt if it created the file of that attempt, which only one can,
and all other files appear complete by being renamed. The queue needs nothing else from the filesystem. It was tested on BeeGFS.
