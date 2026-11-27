#!/usr/bin/env python3
"""Kill an owned library extraction after decoded output, then honor its real lease.

This exercises the owned extraction qualification path.
The probe never shortens a lease or changes the clock. Its fresh project remains
at OUTPUT_ROOT for inspection. Report JSON omits local directory paths.
"""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import signal
import subprocess
import time

from owned_probe import catalog, sha


def processes():
    rows = {}
    for line in subprocess.check_output(["ps", "-eo", "pid=,ppid=,stat=,args="], text=True).splitlines():
        parts = line.split(None, 3)
        if len(parts) == 4:
            pid, parent, state, args = parts
            rows[int(pid)] = (int(parent), state, args)
    return rows


def wait_for(check, seconds):
    deadline = time.monotonic() + seconds
    while not check():
        if time.monotonic() > deadline:
            raise RuntimeError("owned extraction did not reach its controlled boundary")
        time.sleep(0.01)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("benchmark", type=Path)
    parser.add_argument("tool", type=Path)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output_root", type=Path)
    args = parser.parse_args()
    source = json.loads(Path(__file__).with_name("qualification.json").read_text())["cases"]["single"]["archive"]
    assert args.archive.stat().st_size == source["bytes"] and sha(args.archive) == source["sha256"]
    root = args.output_root.resolve()
    assert not root.exists(), "use a fresh output root"
    root.mkdir(parents=True)
    command = [str(args.benchmark.resolve()), "archive", "extract", str(args.tool.resolve()),
               str(args.archive.resolve()), str(root), "single"]
    guardian = native = None
    guardian_paused = False
    with (root / "kill-probe.log").open("w") as log:
        parent = subprocess.Popen(command, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT)
        try:
            def decoded():
                assert parent.poll() is None, "extraction finished before decoded-output observation"
                return any(path.stat().st_size > 0 for path in root.glob(".rnaa_generations/*/payload/extract/RUN1/RUN1.fastq"))
            wait_for(decoded, 30)
            # Inspect while the writer can finish its transaction. Pausing it
            # first can strand a WAL writer lock and invalidate the observation.
            assert catalog(root, "select count(*) from generation_heads where output_group='extract'") == [(0,)]
            # Freeze ancestors first, holding their descendants' unreaped PIDs.
            parent.send_signal(signal.SIGSTOP)
            wait_for(lambda: processes().get(parent.pid, (0, ""))[1].startswith("T"), 3)
            rows = processes()
            guards = [pid for pid, row in rows.items() if row[0] == parent.pid and not row[1].startswith("Z")]
            assert len(guards) == 1, "native tool completed before the controlled freeze"
            guardian = guards[0]
            os.kill(guardian, signal.SIGSTOP)
            guardian_paused = True
            wait_for(lambda: processes().get(guardian, (0, ""))[1].startswith("T"), 3)
            rows = processes()
            children = [pid for pid, row in rows.items() if row[0] == guardian and " dump " in row[2] and not row[1].startswith("Z")]
            assert len(children) == 1, "native dump exited before the controlled freeze"
            native = children[0]
            os.kill(guardian, signal.SIGCONT)
            guardian_paused = False
            started = time.monotonic()
            parent.kill()
            parent.wait(timeout=5)
            def stopped():
                rows = processes()
                return all(pid not in rows or rows[pid][1].startswith("Z") for pid in (guardian, native))
            wait_for(stopped, 3)
            stop_seconds = time.monotonic() - started
        finally:
            if guardian_paused:
                os.kill(guardian, signal.SIGCONT)
            if parent.poll() is None:
                parent.kill()
                parent.wait(timeout=5)
    assert not list(root.glob(".rnaa_generations/*/payload/extract/RUN1/rnaa_extract_manifest.json"))
    # Read the final heartbeat only after the owner is dead: it could have
    # renewed between the pre-pause inspection and SIGSTOP. Never retry against
    # an earlier observed expiry, and never inspect a deliberately frozen writer.
    expiry, heartbeat = catalog(root, "select lease_expires_ms,heartbeat_ms from job_attempts where stage='extract' and state='RUNNING'")[0]
    assert expiry - heartbeat == 45000
    assert catalog(root, "select count(*) from generation_heads where output_group='extract'") == [(0,)]
    for name in (hashlib.sha256(b"run:RUN1").hexdigest() + ".lock", "generation-store.lock"):
        with (root / ".rnaa-locks" / name).open("r+b") as proof:
            fcntl.flock(proof, fcntl.LOCK_EX | fcntl.LOCK_NB)
    assert time.time() * 1000 < expiry, "lease expired before early-restart check"
    early = subprocess.run(command, capture_output=True, text=True, timeout=15)
    (root / "early-restart.log").write_text(early.stdout + early.stderr)
    assert early.returncode != 0 and "extraction owner is live, unexpired" in early.stderr
    assert catalog(root, "select count(*) from job_attempts where stage='extract'") == [(1,)]
    assert catalog(root, "select count(*) from generation_heads where output_group='extract'") == [(0,)]
    while time.time() * 1000 <= expiry:
        time.sleep(min(1, max(0.01, expiry / 1000 - time.time())))
    restarted = subprocess.run(command, capture_output=True, text=True, timeout=180)
    (root / "restarted.log").write_text(restarted.stdout + restarted.stderr)
    assert restarted.returncode == 0, restarted.stderr
    result = json.loads(restarted.stdout)
    assert result["download_verified"] and result["run_state"] == "VERIFIED" and result["job_state"] == "SUCCEEDED"
    assert catalog(root, "select state from job_attempts where stage='extract' order by rowid") == [("INTERRUPTED",), ("SUCCEEDED",)]
    assert catalog(root, "select state from artifact_generations where output_group='extract' order by rowid") == [("ABANDONED",), ("COMMITTED",)]
    output = next(file for file in result["outputs"] if file["kind"] == "FASTQ_SINGLE")
    expected = json.loads(Path(__file__).with_name("qualification.json").read_text())["platforms"]["macos_arm64"]["cases"]["single"]["outputs"][0]
    assert output["checksum"] == expected["sha256"] and output["bytes"] == expected["bytes"]
    print(json.dumps({
        "phase": "after visible decoded FASTQ output", "parent_sigkill_stopped_guardian_and_native": True,
        "seconds_until_observed_stop": stop_seconds, "early_restart_refused_without_new_attempt": True,
        "lease_shortened_or_clock_changed": False, "writer_and_maintenance_exclusion_released_after_native_exit": True,
        "recorded_lease_duration_milliseconds": expiry - heartbeat,
        "attempt_states_after_restart": ["INTERRUPTED", "SUCCEEDED"],
        "generation_states_after_restart": ["ABANDONED", "COMMITTED"],
        "partial_generation_selected": False, "restarted_fastq_sha256": output["checksum"],
        "restarted_fastq_bytes": output["bytes"], "download_producer_still_verified": True,
    }, indent=2))


if __name__ == "__main__":
    main()
