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
project, so they do not look it up again. The reference is built once and copied.

`queue create` again with the same directory adds the project's new runs, also while workers are busy, and takes over
corrected metadata such as a layout. It refuses other settings or another reference, because the counts would not fit together.

## Workers

| Option | Default |
| --- | --- |
| `--local DIR` | `$TMPDIR` or `/tmp`. Must be a disk of the node, not a network filesystem |
| `--cpu-threads N` | The CPUs of the batch job |
| `--memory GB` | The memory of the Slurm job, or a share of the node by the CPUs |
| `--disk GB` | Four fifths of what is free there |
| `--connections N` | Found by measuring |
| `--max-hours H` | None. In a Slurm job, no run is started in its last 20 minutes |

A worker downloads ahead while it counts, starts as many runs as its disk holds, and ends when nothing is left for it. If the job is cancelled
or reaches its end, it gives its unfinished runs back at once. For
this, the signal has to reach it: start it with `exec`, as above, or as the last command of the script with `exec`. It deletes its files on the node when it ends.

On one node, one worker with 32 CPUs needs less memory than four with 8, because the index of the reference is loaded once per worker:
about 2 GB for human transcripts. Several smaller workers use the free places of a busy cluster better.

## Results

| Path in the queue | Content |
| --- | --- |
| `runs/RUN/` | What `rnaa export --per-run` writes: abundances, gene counts, bootstraps, reports, manifests |
| `records/RUN.N.OUTCOME.json` | How attempt `N` of a run ended, where, with which limits, and why |
| `logs/WORKER.log` | Output of the commands of one worker |
| `resolved.tsv`, `rnaa.toml`, `reference/` | What the workers start from |

A directory in `runs/` appears only when it is complete.

## Failed runs

| Outcome | What happens |
| --- | --- |
| `temporary` | Tried again by any worker after 1, 5 and 30 minutes, up to four attempts (`queue create --max-attempts`) |
| `needs_resources` | Tried again by a worker with at least half as much memory or disk again. Start a larger one for them |
| `needs_setting` | Waits for you. `needs` in the record names the setting |
| `permanent_data` | Not tried again |

If a node dies, its runs are taken over after 15 minutes, and a worker without other work waits for them. Such an attempt counts, so a run that kills its worker cannot do so for ever.

`rnaa queue retry QUEUE` puts failed runs back, except those with `permanent_data`; `rnaa queue retry QUEUE RUN...` takes any run. `rnaa queue stop
QUEUE` lets workers finish what they have and take no more, until the next `retry`.

`rnaa queue status --json` has the same numbers for scripts, and `failures` with the last record of each failed run.

## Collected counts

`queue collect` checks each file against its checksum and the reference against the project's. It can run while workers are busy, and again later for the rest.
`quant` and `run` do not count collected runs again.
The project then holds the abundances, unique counts, the summary of the bootstraps and the trimming reports, which its own `[quant.qc_gate]`
judges. It treats them as counts from outside: manifests and all bootstraps stay in the queue.

## Why there is no database on the shared storage

SQLite and file locks are not reliable on many cluster filesystems. A worker owns an attempt if it created the file of that attempt, which only one can,
and all other files appear complete by being renamed. The queue needs nothing else from the filesystem. It was tested on BeeGFS.
