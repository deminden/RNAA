#!/usr/bin/env python3
"""Arm and recover the shared-store fixture on a disposable Linux ext4 mount."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import selectors
import signal
import subprocess
import time


COPY_PHASES = ('intent', 'unrecorded', 'owned', 'partial', 'two_names', 'unlinked', 'installed', 'cleaned')
OPERATIONS = ('trash', 'restore', 'purge')
BOUNDARIES = ('before', 'after')
BOOT_ID = Path('/proc/sys/kernel/random/boot_id')


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def mount_record(mount):
    require(mount != Path('/'), 'the system root cannot be the fixture mount')
    result = subprocess.check_output([
        'findmnt', '--json', '--mountpoint', mount,
        '--output', 'TARGET,SOURCE,FSTYPE,UUID',
    ], text=True)
    filesystems = json.loads(result)['filesystems']
    require(len(filesystems) == 1, 'expected one fixture mount')
    result = filesystems[0]
    require(result['fstype'] == 'ext4' and result['uuid'], 'the fixture needs an ext4 volume UUID')
    return {**result, 'st_dev': mount.stat().st_dev, 'boot_id': BOOT_ID.read_text().strip()}


def write_record(path, value):
    with path.open('x') as stream:
        json.dump(value, stream, indent=2)
        stream.write('\n')
        stream.flush()
        os.fsync(stream.fileno())
    sync_directory(path.parent)


def sync_directory(path):
    directory = os.open(path, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(directory)
    finally:
        os.close(directory)


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def park(children, log, command, environment, event):
    child = subprocess.Popen(command, env={**os.environ, **environment}, stdin=subprocess.DEVNULL,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    children[child.pid] = (child, log.stem)
    deadline = time.monotonic() + 15
    output = bytearray()
    with selectors.DefaultSelector() as selector:
        selector.register(child.stdout, selectors.EVENT_READ)
        with log.open('xb') as transcript:
            while time.monotonic() < deadline:
                if not selector.select(max(0, deadline - time.monotonic())):
                    break
                data = os.read(child.stdout.fileno(), 8192)
                transcript.write(data)
                if not data:
                    break
                output.extend(data)
                if event in output.splitlines(keepends=True):
                    transcript.flush()
                    os.fsync(transcript.fileno())
                    return
    raise RuntimeError(f'{log.stem} did not reach its handoff. See {log}')


def collection_paths(case):
    sha = (case / 'orphan-digest').read_text()
    live = Path((case / 'managed-live-path').read_text())
    return live, case / 'store' / 'trash' / f'{sha}.blob'


def interrupt_arm(signum, _frame):
    raise InterruptedError(f'arming controller received {signal.Signals(signum).name}')


def arm(mount, root, evidence, fixture, worker, volume):
    require(all(path.name == 'lost+found' for path in mount.iterdir()), 'fixture mount must be empty')
    evidence.mkdir(mode=0o700)
    sync_directory(evidence.parent)
    shim = evidence / 'collection_boundary.so'
    subprocess.run([
        'cc', '-shared', '-fPIC', '-O2', '-Wall', '-Wextra', '-Werror',
        Path(__file__).with_name('collection_boundary.c'), '-o', shim,
    ], check=True)
    root.mkdir(mode=0o700)
    subprocess.run([fixture, 'init', root], check=True)
    subprocess.run(['sync', '-f', mount], check=True)
    children = {}
    live_paths = {}
    try:
        for phase in COPY_PHASES:
            park(children, evidence / f'copy-{phase}.log',
                 [worker, '--exact', 'shared_copy_crash::crash_worker', '--nocapture'],
                 {'RNAA_COPY_CRASH_ROOT': str(root / f'copy-{phase}'), 'RNAA_COPY_CRASH_PHASE': phase},
                 f'RNAA-TEST-READY {phase}\n'.encode())
        for boundary in BOUNDARIES:
            for operation in OPERATIONS:
                scenario = f'{operation}-{boundary}'
                case = root / scenario
                live, trash = collection_paths(case)
                park(children, evidence / f'{scenario}.log', [fixture, 'execute', case, operation],
                     {'LD_PRELOAD': str(shim), 'RNAA_CRASH_PATH': str(live if operation == 'trash' else trash),
                      'RNAA_CRASH_CALL': 'unlinkat' if operation == 'purge' else 'renameat2',
                      'RNAA_CRASH_MOMENT': boundary}, b'RNAA-COLLECTION-READY\n')
                names = (live.is_file(), trash.is_file())
                expected = ((operation == 'trash', operation != 'trash') if boundary == 'before'
                            else (operation == 'restore', operation == 'trash'))
                require(names == expected, f'{scenario} has unexpected live and trash names')
                live_paths[scenario] = names
        write_record(evidence / 'armed.json', {
            'mount': volume, 'fixture_sha256': digest(fixture), 'worker_sha256': digest(worker),
            'copy_phases': COPY_PHASES, 'collection_names': live_paths, 'armed_unix_ns': time.time_ns(),
        })
        require(all(child.poll() is None for child, _ in children.values()), 'a parked worker exited')
        print('ALL_WORKERS_PARKED', flush=True)
        pid, status = os.waitpid(-1, 0)
        child, scenario = children[pid]
        child.returncode = os.waitstatus_to_exitcode(status)
        raise RuntimeError(f'{scenario} worker exited with status {child.returncode}')
    except BaseException as error:
        if (evidence / 'armed.json').exists():
            write_record(evidence / 'disarmed.json', {
                'boot_id': volume['boot_id'], 'disarmed_unix_ns': time.time_ns(),
                'reason': str(error) or type(error).__name__,
            })
        raise
    finally:
        for child, _ in children.values():
            if child.poll() is None:
                child.kill()
            child.wait()
            child.stdout.close()


def recover(root, evidence, fixture, volume):
    armed = json.loads((evidence / 'armed.json').read_text())
    require(not (evidence / 'disarmed.json').exists(), 'the controller disarmed the trial before recovery')
    armed_at = armed.get('armed_unix_ns')
    require(type(armed_at) is int and armed_at > 0, 'the arming timestamp is missing or invalid')
    original = armed['mount']
    require(original['uuid'] == volume['uuid'] and original['target'] == volume['target'],
            'the original volume must return at the original mountpoint')
    require(original['boot_id'] != volume['boot_id'], 'the fixture host has not rebooted')
    require(digest(fixture) == armed['fixture_sha256'], 'recovery requires the original fixture binary')
    with (evidence / 'recovery.log').open('x') as output:
        subprocess.run([fixture, 'recover', root], stdout=output, check=True)
    cases = [json.loads(line) for line in (evidence / 'recovery.log').read_text().splitlines()]
    copy = {case['phase']: case for case in cases if 'phase' in case}
    collection = {f"{case['operation']}-{case['boundary']}": case for case in cases if 'operation' in case}
    require(set(copy) == set(COPY_PHASES) and set(collection) == set(armed['collection_names'])
            and len(cases) == len(copy) + len(collection), 'missing or duplicated recovery cases')
    write_record(evidence / 'recovered.json', {
        'mount_before': original, 'mount_after': volume, 'copy': copy, 'collection': collection,
        'collection_names_before_stop': armed['collection_names'], 'armed_unix_ns': armed_at,
    })
    print(f'Verified {len(copy)} copy cases and {len(collection)} collection cases')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('arm', 'recover'))
    parser.add_argument('mount', type=Path)
    parser.add_argument('evidence', type=Path)
    parser.add_argument('fixture', type=Path)
    parser.add_argument('--worker', type=Path, help='crash integration-test binary, required when arming')
    args = parser.parse_args()
    mount = args.mount.resolve(strict=True)
    evidence = args.evidence.resolve()
    fixture = args.fixture.resolve(strict=True)
    volume = mount_record(mount)
    require(evidence.parent.stat().st_dev != volume['st_dev'], 'evidence needs a separate filesystem')
    require(fixture.stat().st_dev != volume['st_dev'], 'fixture binary must reside outside the test volume')
    root = mount / 'rnaa-durability-fixture'
    if args.action == 'arm':
        if args.worker is None:
            parser.error('--worker is required when arming')
        worker = args.worker.resolve(strict=True)
        require(worker.stat().st_dev != volume['st_dev'], 'worker binary must reside outside the test volume')
        for signum in (signal.SIGTERM, signal.SIGHUP):
            signal.signal(signum, interrupt_arm)
        arm(mount, root, evidence, fixture, worker, volume)
    else:
        require(evidence.stat().st_dev != volume['st_dev'], 'evidence needs a separate filesystem')
        require(root.is_dir() and not root.is_symlink(), 'the original fixture is missing')
        recover(root, evidence, fixture, volume)


if __name__ == '__main__':
    main()
