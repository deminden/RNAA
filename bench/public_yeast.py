"""Materialize and verify the public yeast benchmark from pinned ENA reads."""
import csv
import hashlib
import json
import shutil
import tempfile
import urllib.request
from pathlib import Path

BENCH = Path(__file__).resolve().parent


def sha256(path):
    with path.open("rb") as stream:
        return sha256_stream(stream)


def sha256_stream(stream):
    digest = hashlib.sha256()
    for chunk in iter(lambda: stream.read(1024 * 1024), b""):
        digest.update(chunk)
    return digest.hexdigest()


def fetch(destination, url, expected):
    if destination.is_file() and sha256(destination) == expected:
        return
    with tempfile.TemporaryDirectory(dir=destination.parent) as scratch:
        downloaded = Path(scratch) / destination.name
        with urllib.request.urlopen(url, timeout=45) as response, downloaded.open("wb") as stream:
            shutil.copyfileobj(response, stream)
        if sha256(downloaded) != expected:
            raise ValueError(f"SHA-256 mismatch for {url}")
        downloaded.replace(destination)


def prepare(directory, expected):
    directory.mkdir(parents=True, exist_ok=True)
    with (BENCH / "datasets" / "yeast.tsv").open(newline="") as stream:
        runs = list(csv.DictReader(stream, delimiter="\t"))
    sources = {f"{row['run_accession']}.fastq.gz": row["url"] for row in runs}
    smoke = json.loads((BENCH.parent / "validation/real-data-smoke/manifest.json").read_text())
    for ref in smoke["reference"]["files"]:
        name = "annotation.gtf.gz" if ref["name"].endswith(".gtf.gz") else "transcripts.fa.gz"
        sources[name] = ref["url"]
    for name, url in sources.items():
        fetch(directory / name, url, expected[name])
    fields = ("run_accession", "condition", "batch")
    sheet = "\t".join(fields) + "\n" + "".join(
        "\t".join(row[field] for field in fields) + "\n" for row in runs
    )
    sheet = sheet.encode()
    if hashlib.sha256(sheet).hexdigest() != expected["samplesheet.tsv"]:
        raise ValueError("SHA-256 mismatch for the public yeast sample sheet")
    with tempfile.TemporaryDirectory(dir=directory) as scratch:
        staged = Path(scratch) / "samplesheet.tsv"
        staged.write_bytes(sheet)
        staged.replace(directory / staged.name)
