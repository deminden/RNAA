#!/usr/bin/env python3
"""Check that the memory of a long counting command does not grow with its runs.

    scripts/queue_memory.py target/release/rnaa QUEUE --local DIR

QUEUE should have about 60 small runs and one worker, on a machine with many processors:
the growth that this looks for was in proportion to their number. The lowest use while
some runs are counted says what the command keeps, as the highest depends on the runs. It takes
twenty runs to see it, because a moment without a run in work is short.
"""

import argparse
import json
import pathlib
import subprocess
import sys
import time


def children(pid):
    path = pathlib.Path(f"/proc/{pid}/task/{pid}/children")
    return [int(child) for child in path.read_text().split()]


def used_mb(pid):
    """Memory of the command `rnaa run` of this worker."""
    for child in children(pid):
        if b"--until" in pathlib.Path(f"/proc/{child}/cmdline").read_bytes():
            for line in pathlib.Path(f"/proc/{child}/status").read_text().splitlines():
                if line.startswith("RssAnon:"):
                    return int(line.split()[1]) / 1024
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("rnaa")
    parser.add_argument("queue", type=pathlib.Path)
    parser.add_argument("--local", required=True)
    parser.add_argument("--threads", default="4")
    parser.add_argument("--first", type=int, default=10, help="compare with this run")
    parser.add_argument("--most-mb", type=float, default=1024, help="growth allowed")
    options = parser.parse_args()

    samples = []
    worker = subprocess.Popen(
        [options.rnaa, "queue", "work", str(options.queue), "--local", options.local]
        + ["--cpu-threads", options.threads],
        stdout=subprocess.DEVNULL,
    )
    while worker.poll() is None:
        time.sleep(2)
        try:
            used = used_mb(worker.pid)
        except (OSError, IndexError):
            continue
        if used:
            done = len(list((options.queue / "records").glob("*.done.json")))
            samples.append((done, used))
    last = max((done for done, _ in samples), default=0)
    if worker.returncode or last < options.first + 40:
        sys.exit(f"the worker ended with {worker.returncode} after {last} runs")

    def kept(first, end):
        return min(used for done, used in samples if first <= done <= end)

    report = {
        "runs": last,
        "early_mb": round(kept(options.first - 5, options.first + 15)),
        "late_mb": round(kept(last - 20, last - 1)),
        "highest_mb": round(max(used for _, used in samples)),
    }
    print(json.dumps(report))
    if report["late_mb"] > report["early_mb"] + options.most_mb:
        sys.exit("the memory grew with the number of runs")


if __name__ == "__main__":
    main()
