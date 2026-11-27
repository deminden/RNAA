#!/usr/bin/env python3
"""Audit direct dependencies against non-yanked stable crates.io releases.

Python 3.11+, standard library only. Reads both maintained lockfiles; never edits
manifests or resolves dependencies. Network failures are failures, not fresh results.
"""

import argparse
import concurrent.futures
import datetime
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tomllib
import urllib.request


ROOT = Path(__file__).resolve().parents[1]
USER_AGENT = "RNAA-dependency-audit (https://github.com/deminden/RNAA)"
MINCORR_REPOSITORY = "https://github.com/deminden/min-rust-corr"


def read_json(url):
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(request, timeout=30) as response:
        return json.load(response)


def stable_release(name):
    url = f"https://crates.io/api/v1/crates/{name}"
    try:
        response = read_json(url)
        stable = response["crate"]["max_stable_version"]
        release = next(item for item in response["versions"] if item["num"] == stable)
        if release["yanked"] or "-" in stable.split("+")[0]:
            raise ValueError("registry did not return a non-yanked stable release")
        return name, {
            "stable": stable,
            "rust_version": release["rust_version"],
            "license": release["license"],
            "source": url,
        }
    except Exception as error:
        return name, {"error": str(error), "source": url}


def version_core(version):
    return version.lstrip("=^~").split("+")[0]


def dependency_tables(document):
    yield document.get("workspace", {}).get("dependencies", {})
    for source in (document, *document.get("target", {}).values()):
        for section in ("dependencies", "dev-dependencies", "build-dependencies"):
            yield source.get(section, {})


def check_git_release(entry, packages, releases):
    result = {key: value for key, value in entry.items() if key != "lockfile"}
    if (entry["name"], entry["git"]) != ("mincorr", MINCORR_REPOSITORY):
        result["status"] = "unreviewed_git_dependency"
        return result

    release = releases["mincorr"]
    stable = release.get("stable")
    result["latest_stable"] = stable
    result["release_source"] = release["source"]
    result["status"] = "needs_review"
    if stable is None:
        result["error"] = release["error"]
        return result

    tag = f"refs/tags/v{stable}"
    peeled_tag = tag + "^{}"
    try:
        refs = subprocess.check_output(
            ["git", "ls-remote", "--exit-code", "--tags", MINCORR_REPOSITORY, tag, peeled_tag],
            text=True,
            timeout=30,
        )
    except (OSError, subprocess.SubprocessError) as error:
        result["error"] = str(error)
        return result

    commits = {ref: commit for commit, ref in (line.split() for line in refs.splitlines())}
    revision = commits.get(peeled_tag) or commits.get(tag)
    result["release_revision"] = revision
    source = f"git+{MINCORR_REPOSITORY}?rev={revision}#{revision}"
    if revision and entry.get("rev") == revision and any(
        package["name"] == "mincorr" and package["version"] == stable
        and package.get("source") == source for package in packages
    ):
        result["status"] = "current"
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-report", type=Path)
    args = parser.parse_args()
    specifications = []
    git_dependencies = []
    lock_hashes = {}
    workspace_manifest = tomllib.loads((ROOT / "Cargo.toml").read_text())
    workspace = workspace_manifest["workspace"]
    workspace_patches = {
        name: tomllib.loads((ROOT / spec["path"] / "Cargo.toml").read_text())["package"]["version"]
        for name, spec in workspace_manifest.get("patch", {}).get("crates-io", {}).items()
        if isinstance(spec, dict) and "path" in spec
    }
    manifests = [
        ("Cargo.toml", "Cargo.lock"),
        *((f"{member}/Cargo.toml", "Cargo.lock") for member in workspace["members"]),
        ("vendor/fasterp/Cargo.toml", "vendor/fasterp/Cargo.lock"),
    ]
    lockfiles = {}
    for lock in sorted({lock for _, lock in manifests}):
        raw = (ROOT / lock).read_bytes()
        lock_hashes[lock] = hashlib.sha256(raw).hexdigest()
        lockfiles[lock] = tomllib.loads(raw.decode())["package"]
    for manifest, lock in manifests:
        document = tomllib.loads((ROOT / manifest).read_text())
        for entries in dependency_tables(document):
            for alias, specification in entries.items():
                entry = {"version": specification} if isinstance(specification, str) else specification
                name = entry.get("package", alias)
                if "git" in entry:
                    git_dependencies.append({"name": name, "manifest": manifest,
                                             "lockfile": lock, **entry})
                    continue
                if "version" not in entry or "path" in entry:
                    continue
                versions = [
                    package["version"]
                    for package in lockfiles[lock]
                    if package["name"] == name
                    and (package.get("source", "").startswith("registry+")
                         or (manifest == "Cargo.toml" and "source" not in package
                             and workspace_patches.get(name) == package["version"]))
                ]
                specifications.append({
                    "name": name,
                    "manifest": manifest,
                    "requirement": entry["version"],
                    "locked": sorted(versions),
                })
    names = {entry["name"] for entry in specifications}
    git_release_names = {entry["name"] for entry in git_dependencies
                         if (entry["name"], entry["git"]) == ("mincorr", MINCORR_REPOSITORY)}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        releases = dict(pool.map(stable_release, sorted(names | git_release_names)))
    failures = []
    for entry in specifications:
        latest = releases[entry["name"]]
        stable = latest.get("stable")
        entry["latest_stable"] = stable
        entry["current"] = bool(
            stable
            and version_core(entry["requirement"]) == version_core(stable)
            and any(version_core(version) == version_core(stable) for version in entry["locked"])
        )
        if not entry["current"]:
            failures.append(entry)

    git_results = [check_git_release(entry, lockfiles[entry["lockfile"]], releases)
                   for entry in git_dependencies]
    failures.extend(result for result in git_results if result["status"] != "current")

    report = {
        "checked_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "scope": "Direct registry requirements and reviewed Git pins, including vendored optional/dev dependencies; compatible transitive updates use cargo update.",
        "lockfile_sha256": lock_hashes,
        "registry_releases": releases,
        "dependencies": specifications,
        "git_dependencies": git_results,
        "passed": not failures,
    }
    if args.write_report:
        args.write_report.parent.mkdir(parents=True, exist_ok=True)
        args.write_report.write_text(json.dumps(report, indent=2) + "\n")
    for failure in failures:
        print(json.dumps(failure), file=sys.stderr)
    print(f"Checked {len(names)} registry packages across {len(specifications)} direct requirements; "
          f"{len(git_results)} Git pins checked, {len(failures)} failures.")
    return int(bool(failures))


if __name__ == "__main__":
    sys.exit(main())
