#!/usr/bin/env python3
"""Prepare local review archives; never tag, publish or change source versions."""
import argparse
import datetime
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import tarfile
import tempfile
import tomllib

ROOT = Path(__file__).resolve().parents[1]
PRIVATE_PATH = re.compile(rb"/(?:Users|home)/[A-Za-z0-9._-]+/|/(?:private)/var/folders/")


def bundled_source_path(name):
    """Select the guides and evidence distributed with the executable."""
    return name in (
        "LICENSE", "README.md", "CHANGELOG.md", "ROADMAP.md", "CONTRIBUTING.md",
        "bench/README.md",
    ) or name.startswith(("docs/", "configs/", "examples/", "validation/",
                          "bench/baselines/", "bench/datasets/", "review/"))


def command(*args, cwd=ROOT):
    return subprocess.check_output(args, cwd=cwd, text=True)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def json_bytes(document):
    return (json.dumps(document, indent=2, sort_keys=True) + "\n").encode()


def snapshot_key(sources):
    inventory = {name: {"sha256": sha(data), "mode": mode}
                 for name, (data, mode) in sources.items()}
    return sha(json_bytes(inventory))


def runtime_requirements(binary):
    requirements = {"os": platform.system()}
    if platform.system() == "Linux":
        symbols = command("readelf", "--version-info", str(binary))
        versions = re.findall(r"Name: GLIBC_([0-9.]+)", symbols)
        if not versions:
            raise ValueError("Expected glibc symbol versions for the native Linux GNU executable")
        requirements["libc"] = "glibc"
        requirements["minimum_glibc"] = max(versions, key=lambda v: tuple(map(int, v.split("."))))
        requirements["dynamic_dependencies"] = sorted({line.strip().split()[0]
                                                        for line in command("ldd", str(binary)).splitlines()
                                                        if line.strip()})
    return requirements


# Keep scientific fixtures and the small set of evidence cited by the guides.
# Superseded experiment records remain available in version history.
VALIDATION_GUIDES = {
    "validation/cli/README.md",
    "validation/cli/workflow.py",
    "validation/cli/qualification.json",
    "validation/cli/sra-cohort-qualification.json",
    "validation/cli/stable-dependencies-qualification.json",
    "validation/cli/analysis-views-qualification.json",
    "validation/correlation-scale/README.md",
    "validation/correlation-scale/release-profile.json",
    "validation/sra-adapter/README.md",
    "validation/sra-adapter/qualification.json",
    "validation/sra-adapter/compare.py",
    "validation/sra-adapter/crash_probe.py",
    "validation/sra-adapter/owned_probe.py",
    "validation/sra-adapter/owned_restart_probe.py",
    "validation/sra-adapter/owned-qualification.json",
    "validation/sra-adapter/cli_probe.py",
    "validation/real-data-smoke/run_probe.py",
    "validation/retained-views/README.md",
    "validation/retained-views/probe.py",
    "validation/retained-views/qualification.json",
    "validation/retained-views/format-migration-qualification.json",
    "validation/retained-views/scientific-input-qualification.json",
    "validation/retained-views/correlation-input-qualification.json",
    "validation/retained-views/abundance-input-qualification.json",
    "validation/retained-views/input-views-qualification.json",
    "validation/retained-views/input-views.md",
    "validation/retained-views/input_probe.py",
    "validation/retained-views/input_fixtures.py",
    "validation/retained-views/input_migration_probe.py",
    "validation/correlation-scale/2026-10-31-selection.json",
    "validation/dependencies/2026-10-31-release-wrap.json",
    "validation/dependencies/2026-11-04-0.3.1.json",
    "validation/dependencies/2026-11-13-stable.json",
    "validation/dependencies/2026-11-15-stable.json",
    "validation/dependencies/2026-11-27-stable.json",
    "validation/dependencies/README.md",
    "validation/dependencies/2026-12-02-0.5.0.json",
    "validation/dependencies/2026-12-23-0.6.0.json",
    "validation/dependencies/2026-12-23-0.6.1.json",
    "validation/dependencies/2026-12-23-0.6.2.json",
    "validation/dependencies/2026-12-24-0.6.3.json",
    "validation/dependencies/2026-12-26-0.9.0.json",
    "validation/shared-storage-durability/README.md",
    "validation/shared-storage-durability/run.py",
    "validation/shared-storage-durability/collection_boundary.c",
    "validation/checks/2026-10-31-release-wrap.json",
    "validation/real-data-smoke/2026-10-31-yeast-release.md",
    "validation/real-data-smoke/2026-10-31-yeast-release.json",
    "validation/real-data-smoke/2026-10-31-yeast-linux.json",
    "validation/real-data-smoke/manifest.json",
}


def source_snapshot(omitted=None):
    names = subprocess.check_output(
        ["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard"], cwd=ROOT)
    snapshot = {}
    for name in sorted(set(names.decode().split("\0")) - {""}):
        if name.startswith("validation/") and not name.startswith(("validation/scientific/", "validation/native-fixture/")) and name not in VALIDATION_GUIDES:
            if omitted is not None:
                omitted.append(name)
            continue
        path = ROOT / name
        if path.is_symlink():
            raise ValueError(f"Review source symlink before packaging: {name}")
        if path.is_file():
            data = path.read_bytes()
            if PRIVATE_PATH.search(data):
                raise ValueError(f"Source contains a machine-specific path: {name}")
            snapshot[name] = (data, 0o755 if path.stat().st_mode & 0o111 else 0o644)
    for required in ["Cargo.lock", "LICENSE",
                     "crates/rnaa-analysis/licenses/nalgebra-LICENSE-Apache-2.0",
                     "crates/rnaa-analysis/licenses/statrs-LICENSE-MIT.md"]:
        if required not in snapshot:
            raise ValueError(f"Source snapshot is missing {required}")
    return snapshot


def inventory(host, root=ROOT):
    metadata = json.loads(command("cargo", "metadata", "--locked", "--all-features",
                                  "--format-version", "1", "--filter-platform", host, cwd=root))
    packages = {p["id"]: p for p in metadata["packages"]}
    nodes = {p["id"]: p for p in metadata["resolve"]["nodes"]}
    pending = [p["id"] for p in packages.values() if p["name"] == "rnaa"]
    seen, components, notices = set(), [], {}
    while pending:
        identity = pending.pop()
        if identity in seen:
            continue
        seen.add(identity)
        package = packages[identity]
        base = Path(package["manifest_path"]).parent
        files = [p for p in base.iterdir() if p.is_file() and
                 p.name.lower().startswith(("license", "copying", "notice", "copyright"))]
        if package["license_file"]:
            files.append(base / package["license_file"])
        if identity in metadata["workspace_members"]:
            files.append(root / "LICENSE")
        stem = f'{package["name"]}-{package["version"]}'
        notice_names = []
        for path in sorted(set(files)):
            if not path.is_file():
                raise ValueError(f"Missing declared license file: {path}")
            name = f"licenses/{stem}/{path.name}"
            notices[name] = (path.read_bytes(), 0o644)
            notice_names.append(name)
        components.append({"name": package["name"], "version": package["version"],
                           "source": package["source"] or "workspace/local",
                           "license": package["license"], "repository": package["repository"],
                           "license_files": sorted(set(notice_names))})
        pending.extend(dep["pkg"] for dep in nodes[identity]["deps"]
                       if any(kind["kind"] in (None, "build") for kind in dep["dep_kinds"]))
    return sorted(components, key=lambda p: (p["name"], p["version"])), notices


def archive(path, prefix, entries):
    with path.open("xb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", filename="", mtime=0) as gz:
        with tarfile.open(fileobj=gz, mode="w|") as tar:
            for name, (data, mode) in sorted(entries.items()):
                relative = Path(name)
                if relative.is_absolute() or ".." in relative.parts:
                    raise ValueError(f"Unsafe archive entry: {name}")
                entry = tarfile.TarInfo(f"{prefix}/{name}")
                entry.size, entry.mode, entry.mtime = len(data), mode, 0
                tar.addfile(entry, io.BytesIO(data))


def materialize_source(root, sources):
    for name, (data, mode) in sources.items():
        path = root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        path.chmod(mode)


def verify_frozen_source(root, sources):
    actual = {str(path.relative_to(root)) for path in root.rglob("*") if path.is_file()}
    if actual != set(sources):
        raise ValueError("Frozen source inventory changed during candidate build")
    for name, (data, mode) in sources.items():
        path = root / name
        if path.is_symlink() or path.read_bytes() != data or (path.stat().st_mode & 0o777) != mode:
            raise ValueError(f"Frozen source changed during candidate build: {name}")


def glibc_version(text):
    if not re.fullmatch(r"2\.[0-9]{1,2}", text):
        raise argparse.ArgumentTypeError("glibc version must look like 2.28")
    return text


def build_command(host, glibc):
    """Link against an older glibc with zig, so older systems can run the result."""
    if glibc is None:
        return ["cargo", "build"], host
    if not host.endswith("-linux-gnu"):
        raise ValueError("--glibc applies only to Linux GNU targets")
    return ["cargo", "zigbuild"], f"{host}.{glibc}"


def limit_instructions(env, host):
    """Keep zig from using VNNI in the AVX512 code of zlib-ng.

    zlib-ng asks for `-mtune=cascadelake`, which only schedules instructions with GCC and Clang. zig reads it as
    a processor to compile for, so code chosen for every AVX512 processor stops with an illegal instruction on
    those without VNNI, such as Skylake servers.
    """
    if host.startswith("x86_64"):
        name = f'CFLAGS_{host.replace("-", "_")}'
        env[name] = f'{env.get(name, env.get("CFLAGS", ""))} -mno-avx512vnni'.strip()


def keep_function_names(binary):
    """Remove only the debug information, so that a debugger can still say where a process waits."""
    subprocess.run(["objcopy", "--strip-debug", str(binary)], check=True)
    if "rnaa_ingest" not in subprocess.run(["nm", str(binary)], check=True, capture_output=True, text=True).stdout:
        raise ValueError("The executable has no function names")


def verify_instructions(target_dir, host):
    if not host.startswith("x86_64"):
        return
    libraries = list((target_dir / host / "release/build").glob("libz-ng-sys*/**/out/lib/libz-ng.a"))
    if not libraries:
        raise ValueError("The build has no libz-ng.a to check; update verify_instructions")
    for library in libraries:
        listing = subprocess.run(["objdump", "-d", str(library)], check=True, capture_output=True, text=True).stdout
        if "vpmaddwd" not in listing:
            raise ValueError(f"{library} could not be read as x86-64 code")
        if found := re.search(r"\bvpdp\w+", listing):
            raise ValueError(f"{library.name} uses {found[0]}, which AVX512 processors without VNNI cannot run")


def build_from_snapshot(root, sources, host, target_dir, glibc=None):
    env = os.environ.copy()
    flags = env.get("CARGO_ENCODED_RUSTFLAGS", "").split("\x1f") if env.get("CARGO_ENCODED_RUSTFLAGS") else []
    for source, replacement in [(str(Path.home()), "/rnaa-build-user"),
                                (str(Path(tempfile.gettempdir()).resolve()), "/rnaa-build-tmp"),
                                (str(root), "/rnaa-build-source")]:
        flags.append(f"--remap-path-prefix={source}={replacement}")
    env["CARGO_ENCODED_RUSTFLAGS"] = "\x1f".join(flags)
    build, target = build_command(host, glibc)
    if glibc:
        limit_instructions(env, host)
        # zig removes all symbols if cargo asks it to remove the debug information.
        env["CARGO_PROFILE_RELEASE_STRIP"] = "none"
    subprocess.run([*build, "--release", "--all-features", "--locked", "-p", "rnaa",
                    "--target", target, "--target-dir", str(target_dir)], cwd=root, check=True, env=env)
    binary = target_dir / host / "release" / ("rnaa.exe" if os.name == "nt" else "rnaa")
    if glibc:
        verify_instructions(target_dir, host)
        keep_function_names(binary)
    verify_frozen_source(root, sources)
    return binary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--label", required=True)
    parser.add_argument("--build-target-dir", type=Path, default=ROOT / "target/candidate-build",
                        help="Compiler cache for the build from frozen source")
    parser.add_argument("--allow-dirty", action="store_true")
    parser.add_argument("--glibc", type=glibc_version,
                        help="Oldest glibc the Linux executable must run with; needs cargo-zigbuild")
    args = parser.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9.-]{0,79}", args.label):
        raise ValueError("Label must contain at most 80 letters, digits, dots or hyphens")
    status = command("git", "status", "--porcelain=v1")
    if status and not args.allow_dirty:
        raise ValueError("Review the dirty source tree and explicitly use --allow-dirty")
    host = next(line.split(": ", 1)[1] for line in command("rustc", "-vV").splitlines()
                if line.startswith("host: "))
    omitted = []
    sources = source_snapshot(omitted)
    source_key = snapshot_key(sources)
    expected = tomllib.loads(sources["Cargo.toml"][0].decode())["workspace"]["package"]["version"]
    with tempfile.TemporaryDirectory(prefix="rnaa-candidate-build-") as temporary:
        frozen = Path(temporary) / "source"
        materialize_source(frozen, sources)
        components, notices = inventory(host, frozen)
        binary = build_from_snapshot(frozen, sources, host,
                                     args.build_target_dir.resolve() / f"snapshot-{source_key}",
                                     args.glibc)
        version = command(str(binary), "--version").strip()
        if version != f"rnaa {expected}":
            raise ValueError(f"Executable version {version!r} does not match workspace {expected}")
        binary_data = binary.read_bytes()
        if PRIVATE_PATH.search(binary_data):
            raise ValueError("Built executable contains a machine-specific home or temporary path")
        runtime = runtime_requirements(binary)
        if args.glibc:
            needed = tuple(map(int, runtime["minimum_glibc"].split(".")))
            if needed > tuple(map(int, args.glibc.split("."))):
                raise ValueError(f'Executable needs glibc {runtime["minimum_glibc"]}, newer than {args.glibc}')
    source_hashes = {name: sha(value[0]) for name, value in sources.items()}
    report = {"schema_version": 1, "prepared_at": datetime.datetime.now(datetime.timezone.utc).isoformat(),
              "label": args.label, "executable_version": version, "target": host,
              "git_head": command("git", "rev-parse", "HEAD").strip(), "dirty": bool(status),
              "source_sha256": source_hashes, "binary_sha256": sha(binary_data),
              "source_snapshot_sha256": source_key,
              "omitted_historical_validation_files": omitted,
              "binary_build": f'{" ".join(build_command(host, args.glibc)[0])} --release --all-features --locked from frozen source',
              "lockfile_sha256": sha(sources["Cargo.lock"][0]),
              "rustc": command("rustc", "--version").strip(),
              "runtime_requirements": runtime,
              "distribution_approved": False,
              "deferred_work": ["Production-scale scientific and operational qualification remains incomplete"],
              "public_release_blockers": ["Verify platform and installation evidence for this exact source snapshot",
                                          "Verify a clean final commit and approve publication"],
              "components_without_root_license_files": [f'{p["name"]} {p["version"]}'
                                                        for p in components if not p["license_files"]]}
    output = ROOT / "target/release-candidates" / args.label
    output.mkdir(parents=True, exist_ok=False)
    manifest = json_bytes(report)
    dependencies = json_bytes({"scope": "Host normal/build dependency closure; not a compatibility verdict",
                               "target": host, "components": components})
    bundle = {name: value for name, value in sources.items() if bundled_source_path(name)}
    bundle.update(notices)
    bundle.update({"bin/rnaa": (binary_data, 0o755),
                   "RELEASE-MANIFEST.json": (manifest, 0o644),
                   "DEPENDENCIES.json": (dependencies, 0o644)})
    archive(output / "source.tar.gz", f"rnaa-{args.label}-source", sources)
    archive(output / f"{host}.tar.gz", f"rnaa-{args.label}-{host}", bundle)
    (output / "RELEASE-MANIFEST.json").write_bytes(manifest)
    (output / "DEPENDENCIES.json").write_bytes(dependencies)
    sums = [f"{sha(path.read_bytes())}  {path.name}" for path in sorted(output.iterdir())]
    (output / "SHA256SUMS").write_text("\n".join(sums) + "\n")
    print(f"Prepared local candidate: {output}")
    print(f"{len(sources)} source files; {len(components)} dependency components; distribution_approved=false")


if __name__ == "__main__":
    main()
