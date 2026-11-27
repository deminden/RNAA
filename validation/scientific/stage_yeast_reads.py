#!/usr/bin/env python3
"""Stage reproducible compact FASTQs from the four pinned public yeast runs."""
import argparse
import gzip
import hashlib
import json
from itertools import groupby
from pathlib import Path

K = 31
READS_PER_CLASS = 400
COMPLEMENT = bytes.maketrans(b"ACGT", b"TGCA")


def read_targets(fasta):
    targets = {}
    for record in fasta.read_bytes().split(b">")[1:]:
        header, *lines = record.splitlines()
        targets[header.split()[0]] = b"".join(lines)
    return targets


def indexed_targets(targets):
    kmers = {}
    for target, sequence in targets.items():
        for strand in (sequence, sequence.translate(COMPLEMENT)[::-1]):
            for i in range(len(strand) - K + 1):
                kmers.setdefault(strand[i:i + K], set()).add(target)
    return kmers


def stage(source, destination, targets, kmers):
    selected = {"single_target": 0, "unmapped": 0}
    with gzip.open(source, "rb") as raw, destination.open("wb") as file, \
            gzip.GzipFile(fileobj=file, mode="wb", filename="", mtime=0) as output:
        for header in raw:
            sequence, separator, quality = (raw.readline() for _ in range(3))
            bases = sequence.rstrip()
            if len(bases) < K or bases.translate(None, b"ACGT"):
                continue
            hits = [(i, kmers[bases[i:i + K]]) for i in range(len(bases) - K + 1)
                    if bases[i:i + K] in kmers]
            if not hits:
                category = "unmapped"
            else:
                candidates = set.union(*(labels for _, labels in hits))
                if len(candidates) != 1:
                    continue
                # Keep the longest contiguous exact segment and its original qualities.
                # Excluding ambiguous assignments makes this a small integration fixture.
                positions = (position for position, _ in hits)
                segments = (list(group) for _, group in groupby(enumerate(positions), lambda x: x[1] - x[0]))
                segment = max(segments, key=len)
                if len(segment) < 16:
                    continue
                start, stop = segment[0][1], segment[-1][1] + K
                clipped = bases[start:stop]
                transcript = targets[next(iter(candidates))]
                if clipped not in transcript and clipped.translate(COMPLEMENT)[::-1] not in transcript:
                    continue
                sequence, quality = clipped + b"\n", quality[start:stop] + b"\n"
                category = "single_target"
            if selected[category] < READS_PER_CLASS:
                output.write(header + sequence + separator + quality)
                selected[category] += 1
            if all(count == READS_PER_CLASS for count in selected.values()):
                return
    raise ValueError(f"{source}: insufficient reads for the pinned panel: {selected}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Directory containing the four complete ENA FASTQs")
    parser.add_argument("output", type=Path, help="Fixture directory containing transcripts.fa")
    args = parser.parse_args()
    manifest = Path(__file__).resolve().parents[1] / "real-data-smoke/manifest.json"
    expected = json.loads(manifest.read_text())["samples"]
    targets = read_targets(args.output / "transcripts.fa")
    kmers = indexed_targets(targets)
    for sample in expected:
        name = sample["run"] + ".fastq.gz"
        source = args.input / name
        if hashlib.sha256(source.read_bytes()).hexdigest() != sample["downloaded_sha256"]:
            raise ValueError(f"{source}: source differs from the pinned ENA download")
        stage(source, args.output / name, targets, kmers)


if __name__ == "__main__":
    main()
