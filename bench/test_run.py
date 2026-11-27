"""Fast checks for the benchmark's input and counter gates."""

import gzip
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

import run


class CounterGate(unittest.TestCase):
    def test_requires_real_counters_and_compares_unrounded_ratios(self):
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            (root / "raw").mkdir()
            with (root / "raw/reads.fastq").open("wb") as stream:
                stream.truncate(1_000_000)
            limit = root / "limits.json"
            limit.write_text(json.dumps({"quant-only": {"hashed_bytes_per_fastq_input_byte": 1.0}}))
            counters = {}
            for digested, failure in (
                (None, "missing counter"),
                (1_000_000, None),
                (1_000_001, "exceeds"),
            ):
                if digested is not None:
                    counters["digest_bytes_fastq"] = digested
                totals = {"counters": counters}
                report = {"scenario": "quant-only", "totals": totals,
                          "derived": run.derived("quant-only", totals, 1.0, root, 1)}
                if failure:
                    with self.assertRaisesRegex(SystemExit, failure):
                        run.check_counters([report], limit)
                else:
                    run.check_counters([report], limit)
            report["scenario"] = "unguarded"
            with self.assertRaisesRegex(SystemExit, "no counter limits configured"):
                run.check_counters([report], limit)

    def test_hashes_the_cached_fastq_payload_against_its_manifest(self):
        with tempfile.TemporaryDirectory() as work:
            directory = Path(work)
            path = directory / "reads.fastq.gz"
            payload = b"@r1\nA\n+\nI\n"
            path.write_bytes(gzip.compress(payload))
            manifest = {"reads.fastq (uncompressed)": hashlib.sha256(payload).hexdigest()}
            run.verify_dataset_files(directory, manifest)
            path.write_bytes(gzip.compress(payload.replace(b"A", b"C")))
            with self.assertRaisesRegex(SystemExit, "dataset SHA-256 mismatch"):
                run.verify_dataset_files(directory, manifest)
