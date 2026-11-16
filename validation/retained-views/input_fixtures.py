#!/usr/bin/env python3
"""Prepare the pinned input-view fixtures from caller-supplied public inputs.

The caller downloads the two SRA archives and three ENA gzip files; this helper
never fetches data or modifies those files. It creates a fresh output directory.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path


def digest(path, algorithm="sha256"):
    value = hashlib.new(algorithm)
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def entry(path, kind):
    path = path.resolve(strict=True)
    return dict(path=str(path), kind=kind, sha256=digest(path), md5=digest(path, "md5"),
                bytes=path.stat().st_size, basename=path.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["sra-single", "ena-single", "sra-paired", "ena-paired-1", "ena-paired-2", "output"]:
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    single_archive = entry(args.sra_single, "Sra")
    single_ena = entry(args.ena_single, "Fastq")
    paired_archive = entry(args.sra_paired, "Sra")
    paired_ena = [entry(args.ena_paired_1, "Fastq"), entry(args.ena_paired_2, "Fastq")]
    assert single_archive["sha256"] == "350b11e8a0a2dcaeb9e4fc80e36903768901a6862fa6f62bb7495b9e6014abc8"
    assert single_archive["bytes"] == 16143261 and single_archive["basename"] == "SRR12999707.sra"
    assert single_ena["sha256"] == "e022f06bfbeaacf7cf64159affe1d800ddf2e3f10ea7f9e04df768096f7e0caa"
    assert single_ena["bytes"] == 15021221 and single_ena["md5"] == "597aec58c1d0b43bc2b514d805e5a401"
    assert paired_archive["sha256"] == "aa3e9a4829115172334a5b41df6f260292369a055ec484a48b3ac7f85e6677f4"
    assert paired_archive["bytes"] == 232351 and paired_archive["basename"] == "SRR10664993.sra"
    assert [(e["bytes"], e["md5"]) for e in paired_ena] == [
        (55121, "bf3b6d212c70547320616fa6adf78a68"),
        (72807, "93bd35ceaa5fad50e148efe64c36619b")]
    root = args.output.resolve()
    root.mkdir()  # create-only, including after a failed earlier preparation
    state, sequence = 1729, ""
    for _ in range(1024):
        state ^= (state << 13) & ((1 << 64) - 1)
        state ^= state >> 7
        state ^= (state << 17) & ((1 << 64) - 1)
        sequence += "ACGT"[state & 3]
    cases = []
    for paired in [False, True]:
        name = "fastq-paired" if paired else "fastq-single"
        folder = root / name
        folder.mkdir()
        files = []
        for role in range(2 if paired else 1):
            path = folder / (f"RUN1_{role + 1}.fastq" if paired else "RUN1.fastq")
            records = []
            for number in range(32):
                read = sequence[50 + number * 13:150 + number * 13]
                if role:
                    read = read.translate(str.maketrans("ACGT", "TGCA"))[::-1]
                records.append(f"@read{number}" + (f"/{role + 1}" if paired else "") +
                               "\n" + read + "\n+\n" + "I" * 100 + "\n")
            path.write_text("".join(records))
            files.append(entry(path, f"FastqR{role + 1}" if paired else "Fastq"))
        cases.append(dict(name=name, paired=paired, files=files, sequence=sequence,
                          public_archive=False, expected_records=32))
    for name, paired, archive, ena, reads in [
            ("sra-single", False, single_archive, [single_ena], 89234),
            ("sra-paired", True, paired_archive, paired_ena, 430)]:
        sequences = []
        for file in ena:
            with gzip.open(file["path"], "rt") as stream:
                for _ in range(32):
                    assert stream.readline()
                    sequences.append(stream.readline().strip())
                    assert stream.readline() and stream.readline()
        cases.append(dict(name=name, paired=paired, files=[archive], ena=ena,
                          public_archive=True, expected_records=reads,
                          sequence=("N" * 40).join(sequences)))
    manifest = dict(schema_version=1, cases=cases,
                    scope="Seeded resolved descriptors; synthetic reference from fixed synthetic reads or first 32 publisher ENA reads; exact preserved public SRA bytes and independent pinned ENA comparisons. No live resolver or biological/production-scale claim.")
    with (root / "manifest.json").open("x") as stream:
        json.dump(manifest, stream, indent=2)
        stream.write("\n")
    print(root / "manifest.json")


if __name__ == "__main__":
    main()
