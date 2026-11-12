#!/usr/bin/env python3
"""Compare every normalized adapter sequence/quality record with ENA FASTQ."""
import argparse
import contextlib
import gzip
import hashlib
import json
from pathlib import Path

LINE_CAP = 1024 * 1024


def digest(path, algorithm):
    result = hashlib.new(algorithm)
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(65536), b""):
            result.update(chunk)
    return result.hexdigest()


def record(stream):
    rows = [stream.readline(LINE_CAP + 1) for _ in range(4)]
    if any(len(row) > LINE_CAP for row in rows):
        raise ValueError("comparison input exceeds the supported line limit")
    if not rows[0]:
        if any(rows):
            raise ValueError("incomplete comparison record")
        return None
    if any(not row.endswith(b"\n") for row in rows):
        raise ValueError("truncated comparison record")
    return rows


def compare(normalized, ena, md5, reads, role, paired):
    if digest(ena, "md5") != md5:
        raise ValueError(f"ENA publisher MD5 mismatch for {ena.name}")
    count = 0
    with contextlib.ExitStack() as stack:
        expected = stack.enter_context(gzip.open(ena, "rb"))
        actual = stack.enter_context(normalized.open("rb"))
        while True:
            left, right = record(expected), record(actual)
            if left is None or right is None:
                if left is not None or right is not None:
                    raise ValueError("different record counts")
                break
            count += 1
            if left[1].rstrip(b"\r\n") != right[1].rstrip(b"\r\n") or left[3].rstrip(b"\r\n") != right[3].rstrip(b"\r\n"):
                raise ValueError(f"sequence/quality mismatch at record {count}, mate {role}")
            suffix = f"/{role}" if paired else ""
            if right[0] != f"@RUN1.{count}{suffix}\n".encode():
                raise ValueError("unexpected normalized read ID/order")
            if right[2] != b"+\n":
                raise ValueError("unexpected normalized separator")
    if count != reads:
        raise ValueError(f"expected {reads} records per file, got {count}")
    return {"role": role, "reads": count, "normalized_sha256": digest(normalized, "sha256"),
            "ena_gzip_md5": md5, "sequence_quality_match": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--normalized", type=Path, nargs="+", required=True)
    parser.add_argument("--ena", type=Path, nargs="+", required=True)
    parser.add_argument("--md5", nargs="+", required=True)
    parser.add_argument("--reads", type=int, required=True, help="Expected reads per file")
    args = parser.parse_args()
    if len(args.normalized) not in (1, 2) or len(args.ena) != len(args.normalized) or len(args.md5) != len(args.normalized):
        parser.error("provide one single-end file or exactly two ordered mates with matching MD5s")
    rows = [compare(a, b, h, args.reads, role, len(args.normalized) == 2)
            for role, (a, b, h) in enumerate(zip(args.normalized, args.ena, args.md5), 1)]
    print(json.dumps({"files": rows}, indent=2))


if __name__ == "__main__":
    main()
