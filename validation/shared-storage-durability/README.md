# Shared-storage power-loss fixture

This procedure uses a dedicated Linux test host and an empty disposable
ext4 volume. It parks RNAA at eight shared-copy handoffs and six collection
handoffs. The operator controls the power interruption. The runner records
the boot ID, volume UUID, device number, and per-case results. Keep that
evidence and the test executables on a filesystem separate from the test
volume.

Build the fixture and the existing crash worker from the same checkout.
The runner requires Python 3.11 or later, a C compiler, and `findmnt`.

```sh
cargo build --locked -p rnaa-storage --example shared_storage_durability
cargo test --locked -p rnaa-storage --test crash --no-run
```

Set `mount` to the disposable volume's mountpoint, `evidence` to a new
directory on the host filesystem, and `worker` to the crash executable
printed by Cargo. Keep the fixture binary at the path used when arming.

```sh
fixture=target/debug/examples/shared_storage_durability
python3 validation/shared-storage-durability/run.py arm \
  "$mount" "$evidence" "$fixture" --worker "$worker"
```

Wait for `ALL_WORKERS_PARKED` and leave the process running. `armed.json`
records when the controller began waiting for the cut. If a worker exits
or the controller handles an interruption, `disarmed.json` invalidates the
trial. For a physical trial, record the test host, storage model and firmware,
and the external power-cut time. After power is restored, mount the original
volume at its original path. Retain the kernel's filesystem recovery log with
the fixture evidence. The device number may change.

```sh
python3 validation/shared-storage-durability/run.py recover \
  "$mount" "$evidence" "$fixture"
```

The verifier checks the selected volume and changed boot ID, checks SQLite
integrity and foreign keys, and compares producer, blob, and canary bytes.
It also verifies the recorded copy inode wherever ownership had been
recorded. The runner writes all 14 case results to `recovered.json` on
success. Use a fresh fixture for each interruption. An abrupt virtual guest
stop can exercise the harness. Physical qualification also requires the
external record of power loss and the actual device being qualified.
