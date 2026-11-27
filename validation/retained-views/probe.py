#!/usr/bin/env python3
"""Produce real schema-22 private history, then qualify byte-preserving migration.

The producer and migration executables have independent identities. Production
and migration are separate invocations so the original producer can run while a
new release executable is being built. Projects, backups and raw oracles stay local.
"""
import argparse
from contextlib import closing
import importlib.util
import json
import os
from pathlib import Path
import shutil
import sqlite3
import stat
import tomllib

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
spec = importlib.util.spec_from_file_location("workflow", HERE.parent / "cli/workflow.py")
w = importlib.util.module_from_spec(spec)
spec.loader.exec_module(w)
NUMERICAL = {"QuantAbundanceH5", "QuantAbundanceTsv", "Counts", "NormalizedCounts",
             "SizeFactors", "Vst", "VstRds", "DeTable", "CorrEdges", "CorrDense",
             "CorrModules", "EnrichmentTable", "AdjustedMatrix", "SelectedMatrix"}


def save(path, value):
    with Path(path).open("x") as stream:
        json.dump(value, stream, indent=2, sort_keys=True)
        stream.write("\n")


def attach(binary, root):
    project = object.__new__(w.Project)
    project.binary = Path(binary).resolve(strict=True)
    project.root = Path(root).resolve(strict=True)
    project.logs = {}
    return project


def frozen(project):
    generations = project.rows("SELECT generation_id,inventory_json,artifacts_json,payload_path "
                               "FROM artifact_generations ORDER BY generation_id")
    return {"generations": generations, "heads": project.heads(),
            "requests": project.rows("SELECT project_id,request_sha256,request_json "
                                     "FROM scientific_requests ORDER BY project_id,request_sha256"),
            "seals": {row[0]: w.digest(Path(row[3]).parent / "seal.json") for row in generations
                      if row[1] is not None},
            "bindings": project.rows("SELECT generation_id,binding_json FROM generation_input_bindings "
                                     "ORDER BY generation_id"),
            "dependencies": project.rows("SELECT consumer_generation_id,producer_generation_id,artifact_json "
                                         "FROM generation_dependencies ORDER BY 1,2,3")}


def normalized(value):
    # JSON round trip makes fresh SQLite tuples comparable to a saved oracle.
    return json.loads(json.dumps(value))


def backup_project(project, backup):
    w.require(not backup.exists(), "Preserve the existing backup; use a fresh qualification project")
    w.require(not project.rows("SELECT 1 FROM job_attempts WHERE state='RUNNING' LIMIT 1"),
              "Qualification backup requires an idle project")
    # SQLite sidecars can disappear at the last connection's close. A raw copy
    # also cannot snapshot a WAL-backed catalog consistently. Use its backup API:
    # https://www.sqlite.org/backup.html
    def ignore(directory, names):
        if Path(directory) == project.root:
            return set(names) & {"state.sqlite", "state.sqlite-wal", "state.sqlite-shm", "state.sqlite-journal"}
        return set()
    shutil.copytree(project.root, backup, ignore=ignore)
    uri = (project.root / "state.sqlite").as_uri() + "?mode=ro"
    with closing(sqlite3.connect(uri, uri=True)) as source, \
            closing(sqlite3.connect(backup / "state.sqlite")) as destination:
        source.backup(destination)
        w.require(destination.execute("PRAGMA journal_mode=DELETE").fetchone() == ("delete",),
                  "Qualification backup could not leave WAL mode")
        w.require(destination.execute("PRAGMA integrity_check").fetchall() == [("ok",)],
                  "Qualification catalog backup failed integrity verification")
    # Some SQLite builds leave this file behind after a private backup leaves WAL mode.
    (backup / "state.sqlite-shm").unlink(missing_ok=True)


def export(project, label):
    result = project.step(label, "export", "--what", "all", "--require-current")
    root = Path(next(line.split("\t", 1)[1] for line in result.stdout.splitlines()
                     if line.startswith("export\t")))
    manifest = json.loads((root / "export-manifest.json").read_text())
    w.require(manifest["files"], "Strict export produced no files")
    result = {}
    for entry in manifest["files"]:
        path = root / entry["output"]
        w.require(w.digest(path) == entry["output_sha256"], "Export receipt mismatch")
        result[entry["output"]] = w.digest(path)
    return result


def native(project, group, subject):
    stage = {"quant": "quant", "de": "deseq2", "corr": "corr"}[group]
    manifests = []
    for record in project.outputs(group, subject):
        if record["kind"] != "Manifest":
            continue
        w.require(w.digest(record["path"]) == record["checksum"], "Producer manifest changed")
        manifest = json.loads(Path(record["path"]).read_text())
        if manifest.get("stage") == stage and manifest.get("id") == subject:
            manifests.append((record, manifest))
    w.require(len(manifests) == 1, "Missing unique native producer manifest for " + stage)
    record, manifest = manifests[0]
    w.require("shared_result" not in manifest["parameters"] and
              manifest["parameters"].get("execution") != "shared_result_reuse",
              "Qualification adopted a result instead of computing it")
    return {"sha256": record["checksum"], "engines": manifest["tool_versions"]}


def produce(args):
    w.require(not os.environ.get("RNAA_SHARED_ROOT"), "Unset RNAA_SHARED_ROOT for private production")
    provenance = json.loads(args.provenance.read_text())
    w.require(w.digest(args.binary) == provenance["binary_sha256"] and
              args.binary.stat().st_size == provenance["bytes"], "Preserved producer binary mismatch")
    dataset = json.loads((HERE.parent / "real-data-smoke/manifest.json").read_text())
    references = [args.reference / "yeast.fa.gz", args.reference / "yeast.gtf.gz"]
    for path, expected in zip(references, dataset["reference"]["files"]):
        w.require(path.stat().st_size == expected["bytes"] and w.digest(path) == expected["sha256"],
                  "Pinned reference mismatch")
    project = w.Project(args.binary, args.project)
    metadata = project.root / "metadata.tsv"
    metadata.write_text("run_accession\tcondition\n" + "".join(
        sample["run"] + "\t" + sample["condition"] + "\n" for sample in dataset["samples"]))
    arguments = ["add"]
    for sample in dataset["samples"]:
        arguments += ["--id", sample["run"]]
    project.step("old-add", *arguments, "--metadata", metadata)
    project.configure([
        ("refs", "custom_cdna", str(references[0].resolve())),
        ("refs", "custom_gtf", str(references[1].resolve())),
        ("refs", "organism", "saccharomyces_cerevisiae"), ("refs", "ensembl", "63"),
        ("refs", "index_threads", 1), ("download", "prefer", "fastq"),
        ("quant", "preprocess", False), ("quant", "fastq_retention", "both"),
        ("quant", "worker_budget", 3), ("quant", "threads", 2), ("quant", "workers", 1),
        ("download", "concurrency", 2), ("resources", "cpu_threads", 3),
        ("resources", "memory_mb", 8192), ("resources", "disk_headroom_mb", 0),
        ("resources", "pool_root", str(project.root / "pool")),
        ("storage", "shared_root", ""), ("deseq2", "design", "~ condition"),
        ("corr", "model", "~ condition"), ("corr", "method", "spearman"),
        ("corr", "geneset", "topvar:1000"), ("corr", "output", "edges:topk=10"),
        ("corr", "threads", 1)])
    project.step("old-initial-run", "run", timeout=900)
    initial = project.heads()
    project_id = project.rows("SELECT project_id FROM projects")[0][0]
    producers = {"initial_de": native(project, "de", project_id),
                 "initial_corr": native(project, "corr", project_id)}
    for sample in dataset["samples"]:
        records = project.outputs("download", sample["run"])
        reads = [r for r in records if r["kind"] == "FastqSingle"]
        w.require(len(reads) == 1 and reads[0]["bytes"] == sample["fastq_bytes"] and
                  w.digest(reads[0]["path"]) == sample["downloaded_sha256"] and
                  w.digest(reads[0]["path"], "md5") == sample["ena_md5"], "Pinned publisher reads differ")
        producers["initial_quant:" + sample["run"]] = native(project, "quant", sample["run"])
    config = tomllib.loads((project.root / "rnaa.toml").read_text())
    project.configure([("quant", "single_fragment_length", config["quant"]["single_fragment_length"] + 10),
                       ("corr", "geneset", "topvar:100"), ("corr", "output", "dense")])
    project.step("old-new-count-history", "quant", timeout=900)
    project.step("old-explicit-contrast", "deseq2", "--contrast", "condition", "DMSO", "Cordycepin")
    project.step("old-current-correlation", "corr", timeout=900)
    for group, subject, identity in initial:
        if group in {"quant", "de", "corr"}:
            w.require(project.head(group, subject) != identity, "Expected a real retained producer: " + group)
    versions = project.rows("SELECT version FROM schema_migrations ORDER BY version")
    w.require(len(versions) == 22 and not project.rows(
        "SELECT name FROM sqlite_master WHERE name='generation_shared_views'"), "Producer did not create schema 22")
    producers["current_de"] = native(project, "de", project_id)
    producers["current_corr"] = native(project, "corr", project_id)
    for sample in dataset["samples"]:
        producers["current_quant:" + sample["run"]] = native(project, "quant", sample["run"])
    science = frozen(project)
    files = []
    for row in science["generations"]:
        for record in json.loads(row[2] or "[]"):
            if record["kind"] in NUMERICAL:
                path = Path(record["path"])
                w.require(not record.get("shared_path") and not record.get("blob_id") and
                          path.stat().st_mode & 0o222 and w.digest(path) == record["checksum"],
                          "Old numerical output is not a private native file")
                files.append(record["path"])
    w.require(files, "Old producer emitted no numerical history")
    output = {"schema_version": 1, "producer": provenance, "producer_runtime": w.runtime(args.binary),
              "producer_helper_sha256": w.digest(Path(__file__)),
              "producer_support_sha256": w.digest(HERE.parent / "cli/workflow.py"),
              "dataset_manifest_sha256": w.digest(HERE.parent / "real-data-smoke/manifest.json"),
              "schema_migrations": versions, "native_producers": producers, "scientific_authority": science,
              "numerical_files": sorted(files), "strict_exports": export(project, "old-strict-export"),
              "logs": project.logs}
    w.require(w.digest(args.binary) == provenance["binary_sha256"], "Producer changed during qualification")
    save(args.oracle, output)


def migrate(args):
    project = attach(args.binary, args.project)
    oracle = json.loads(args.oracle.read_text())
    compiler_inputs = w.compiler_inputs(REPO)
    runtime = w.runtime(args.binary)
    w.require(normalized(frozen(project)) == oracle["scientific_authority"], "Old scientific authority changed")
    backup = Path(str(project.root) + ".pre-view-migration")
    backup_project(project, backup)
    shared = project.root / "retained-shared"
    preview = json.loads(project.step("new-preview", "storage", "--shared-root", shared, "migrate-views").stdout)
    w.require(not preview["busy"] and not preview["applied"] and not shared.exists(), "Preview changed shared content")
    w.require(not project.rows("SELECT artifact_path FROM generation_shared_views"), "Preview published a receipt")
    w.require(normalized(frozen(project)) == oracle["scientific_authority"], "Preview changed scientific authority")
    expected = set(oracle["numerical_files"])
    w.require({e["path"] for e in preview["entries"]} == expected, "Preview omitted or added numerical data")
    result = json.loads(project.step("new-apply", "storage", "--shared-root", shared, "migrate-views", "--apply").stdout)
    w.require(not result["busy"] and result["applied"] and len(result["entries"]) == len(expected), "Incomplete migration")
    identities = {}
    for entry in result["entries"]:
        local, blob = Path(entry["path"]), Path(entry["shared_path"])
        left, right = local.lstat(), blob.lstat()
        w.require(stat.S_ISREG(left.st_mode) and stat.S_ISREG(right.st_mode) and
                  not left.st_mode & 0o222 and not right.st_mode & 0o222 and
                  left.st_nlink == right.st_nlink == 1 and
                  (left.st_dev, left.st_ino) != (right.st_dev, right.st_ino) and
                  local.stat().st_size == blob.stat().st_size == entry["bytes"] and
                  w.digest(local) == w.digest(blob) == entry["sha256"], "Invalid migrated view")
        identities[entry["path"]] = (left.st_dev, left.st_ino)
    receipt_sql = "SELECT generation_id,artifact_path,descriptor_json,descriptor_sha256,state,method,view_identity_json FROM generation_shared_views ORDER BY generation_id,artifact_path"
    receipts = project.rows(receipt_sql)
    w.require(normalized(frozen(project)) == oracle["scientific_authority"], "Migration rewrote scientific authority")
    w.require(export(project, "new-strict-export") == oracle["strict_exports"], "Scientific exports changed")
    repeated = json.loads(project.step("new-repeat", "storage", "--shared-root", shared, "migrate-views", "--apply").stdout)
    w.require(all(e["action"] == "already_shared" for e in repeated["entries"]) and
              len(repeated["entries"]) == len(expected) and project.rows(receipt_sql) == receipts,
              "Repeated migration rewrote its associations")
    for path, identity in identities.items():
        observed = Path(path).stat()
        w.require((observed.st_dev, observed.st_ino) == identity, "Repeated migration replaced an intact view")
    gc = json.loads(project.step("new-gc", "storage", "--shared-root", shared, "gc", "--apply", "--purge-expired").stdout)
    w.require(not gc["errors"] and all(e["action"] == "held_owned" for e in gc["entries"]), "Collection lost ownership")
    with closing(sqlite3.connect(shared / "catalog.sqlite3")) as db:
        owners = db.execute("SELECT artifact_path,generation_id,state FROM owners ORDER BY artifact_path").fetchall()
    w.require({o[0] for o in owners} == expected and len(owners) == len(expected) and
              all(o[1] and o[2] == "COMMITTED" for o in owners), "Missing committed per-file owners")
    w.require(normalized(frozen(project)) == oracle["scientific_authority"] and
              w.compiler_inputs(REPO) == compiler_inputs and w.runtime(args.binary) == runtime,
              "Qualification inputs changed")
    report = {"schema_version": 1, "scope": "Small public FASTQ cohort; actual preserved schema-22 native producer to current views; no conversion, scale or power-loss claim.",
              "producer": oracle["producer"], "producer_runtime": oracle["producer_runtime"],
              "migration_runtime": runtime, "migration_compiler_inputs_sha256": compiler_inputs,
              "helper_sha256": w.digest(Path(__file__)), "support_sha256": w.digest(HERE.parent / "cli/workflow.py"),
              "oracle_sha256": w.digest(args.oracle), "dataset_manifest_sha256": oracle["dataset_manifest_sha256"],
              "native_producers": oracle["native_producers"], "strict_export_sha256": oracle["strict_exports"],
              "migrated": result, "owner_count": len(owners), "blob_count": len(gc["entries"]),
              "original_authority_unchanged": True, "repeat_kept_inodes_and_receipts": True, "logs": project.logs}
    # Reports may be committed; the raw oracle/backup and all runtime paths stay local.
    report = json.loads(json.dumps(report).replace(str(project.root), "<project>"))
    save(args.report, report)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="stage", required=True)
    for name in ("produce", "migrate"):
        command = sub.add_parser(name)
        command.add_argument("binary", type=Path)
        command.add_argument("project", type=Path)
        command.add_argument("oracle", type=Path)
        if name == "produce":
            command.add_argument("provenance", type=Path)
            command.add_argument("reference", type=Path)
        else:
            command.add_argument("report", type=Path)
    args = parser.parse_args()
    (produce if args.stage == "produce" else migrate)(args)


if __name__ == "__main__":
    main()
