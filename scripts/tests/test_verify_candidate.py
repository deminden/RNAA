import argparse
import hashlib
from contextlib import ExitStack
import io
import json
from pathlib import Path
import sys
import tarfile
import tempfile
import unittest
from unittest import mock


sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import package_candidate as packager
import verify_candidate as verifier


class CandidateVerificationTests(unittest.TestCase):
    def test_git_dependency_license_is_bundled_from_the_crate_root(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            dependency = root / "checkouts/min-rust-corr/766f8d4"
            dependency.mkdir(parents=True)
            (root / "LICENSE").write_bytes(b"RNAA license")
            (dependency / "LICENSE").write_bytes(b"mincorr license")
            packages = [
                {"id": "rnaa", "name": "rnaa", "version": "0.3.1", "source": None,
                 "manifest_path": str(root / "Cargo.toml"), "license": "MIT",
                 "license_file": None, "repository": None},
                {"id": "mincorr", "name": "mincorr", "version": "0.4.0",
                 "source": "git+https://github.com/deminden/min-rust-corr",
                 "manifest_path": str(dependency / "Cargo.toml"), "license": "MIT",
                 "license_file": None, "repository": None},
            ]
            metadata = {
                "packages": packages, "workspace_members": ["rnaa"],
                "resolve": {"nodes": [
                    {"id": "rnaa", "deps": [{"pkg": "mincorr", "dep_kinds": [{"kind": None}]}]},
                    {"id": "mincorr", "deps": []},
                ]},
            }
            with mock.patch.object(packager, "command", return_value=json.dumps(metadata)):
                components, notices = packager.inventory("test-host", root)
            name = "licenses/mincorr-0.4.0/LICENSE"
            self.assertEqual(components[0]["license_files"], [name])
            self.assertEqual(notices[name], (b"mincorr license", 0o644))

    def test_build_caches_are_scoped_to_complete_snapshot_and_mode(self):
        sources = {"script": (b"original", 0o644)}
        key = packager.snapshot_key(sources)
        self.assertNotEqual(key, packager.snapshot_key({"script": (b"changed!", 0o644)}))
        self.assertNotEqual(key, packager.snapshot_key({"script": (b"original", 0o755)}))
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            packager.materialize_source(root, sources)
            hashes = {"script": hashlib.sha256(b"original").hexdigest()}
            self.assertEqual(key, verifier.source_snapshot_key(root, hashes))

    def test_install_target_is_fresh_and_preserves_existing_cache(self):
        with tempfile.TemporaryDirectory() as directory:
            parent = Path(directory)
            sentinel = parent / "previous-artifact"
            sentinel.write_bytes(b"keep")
            with ExitStack() as stack:
                first = verifier.fresh_install_target(parent, stack)
                second = verifier.fresh_install_target(parent, stack)
                self.assertNotEqual(first, second)
                self.assertFalse(list(first.iterdir()))
                self.assertTrue(sentinel.exists())
            self.assertFalse(first.exists())
            self.assertEqual(sentinel.read_bytes(), b"keep")

    def test_candidate_build_uses_and_checks_the_frozen_source(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "source"
            root.mkdir()
            target = Path(directory) / "target"
            sources = {"Cargo.toml": (b"frozen", 0o644)}
            packager.materialize_source(root, sources)

            def fake_build(command, cwd, check, env):
                self.assertEqual(cwd, root)
                self.assertTrue(check)
                self.assertIn("--all-features", command)
                self.assertIn("--locked", command)
                self.assertIn("--remap-path-prefix=", env["CARGO_ENCODED_RUSTFLAGS"])
                self.assertEqual((root / "Cargo.toml").read_bytes(), b"frozen")
                binary = target / "test-host/release/rnaa"
                binary.parent.mkdir(parents=True)
                binary.write_bytes(b"built")

            with mock.patch.object(packager.subprocess, "run", side_effect=fake_build):
                binary = packager.build_from_snapshot(root, sources, "test-host", target)
            self.assertEqual(binary.read_bytes(), b"built")
            (root / "Cargo.toml").write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "Frozen source changed"):
                packager.verify_frozen_source(root, sources)
            (root / "Cargo.toml").write_bytes(b"frozen")
            (root / "unexpected").write_bytes(b"new")
            with self.assertRaisesRegex(ValueError, "Frozen source inventory changed"):
                packager.verify_frozen_source(root, sources)

    def test_linux_builds_can_target_an_older_glibc(self):
        host = "x86_64-unknown-linux-gnu"
        self.assertEqual(packager.build_command(host, None), (["cargo", "build"], host))
        self.assertEqual(packager.build_command(host, "2.28"),
                         (["cargo", "zigbuild"], f"{host}.2.28"))
        with self.assertRaisesRegex(ValueError, "only to Linux"):
            packager.build_command("aarch64-apple-darwin", "2.28")
        for invalid in ["2", "2.28.1", "latest"]:
            with self.assertRaises(argparse.ArgumentTypeError):
                packager.glibc_version(invalid)

    def test_source_snapshot_omits_private_validation_logs_but_rejects_other_paths(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            contents = {
                "Cargo.lock": b"lock", "LICENSE": b"license",
                "crates/rnaa-analysis/licenses/nalgebra-LICENSE-Apache-2.0": b"license",
                "crates/rnaa-analysis/licenses/statrs-LICENSE-MIT.md": b"license",
                "validation/checks/run.txt": b"built in /" + b"Users/example/project/",
            }
            for name, data in contents.items():
                path = root / name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(data)
            names = ("\0".join(contents) + "\0").encode()
            with mock.patch.object(packager, "ROOT", root), mock.patch.object(
                packager.subprocess, "check_output", return_value=names
            ):
                omitted = []
                sources = packager.source_snapshot(omitted)
                self.assertEqual(omitted, ["validation/checks/run.txt"])
                self.assertNotIn(omitted[0], sources)
                (root / "LICENSE").write_bytes(b"/" + b"home/example/private/")
                with self.assertRaisesRegex(ValueError, "machine-specific path"):
                    packager.source_snapshot()

    def test_every_bundled_source_and_notice_is_checked(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            files = {
                "README.md": b"guide", "docs/other.md": b"more",
                "ROADMAP.md": b"roadmap", "CONTRIBUTING.md": b"contributing",
                "bench/README.md": b"benchmark guide",
                "bench/baselines/results.json": b"{}",
                "bench/datasets/yeast.tsv": b"accessions",
                "examples/other.py": b"example", "validation/scientific/reference": b"reference",
                "bin/rnaa": b"binary",
                "RELEASE-MANIFEST.json": b"{}", "DEPENDENCIES.json": b"{}",
                "licenses/lib/LICENSE": b"license",
            }
            for name, data in files.items():
                target = root / name
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(data)
            expected = {name: hashlib.sha256(files[name]).hexdigest() for name in
                        ("README.md", "docs/other.md", "examples/other.py", "validation/scientific/reference",
                         "ROADMAP.md", "CONTRIBUTING.md", "bench/README.md",
                         "bench/baselines/results.json", "bench/datasets/yeast.tsv")}
            dependencies = {"components": [{"license_files": ["licenses/lib/LICENSE"]}]}
            verifier.verify_binary_inventory(root, expected, dependencies)
            (root / "docs/other.md").write_bytes(b"modified")
            with self.assertRaisesRegex(ValueError, "Bundled source file hash mismatch"):
                verifier.verify_binary_inventory(root, expected, dependencies)
            (root / "docs/other.md").write_bytes(files["docs/other.md"])
            for name in ("licenses/lib/LICENSE", "ROADMAP.md", "CONTRIBUTING.md",
                         "bench/README.md", "bench/baselines/results.json", "bench/datasets/yeast.tsv"):
                with self.subTest(name=name):
                    path = root / name
                    path.unlink()
                    with self.assertRaisesRegex(ValueError, "Bundled file inventory"):
                        verifier.verify_binary_inventory(root, expected, dependencies)
                    path.write_bytes(files[name])

    def test_extract_rejects_duplicates_and_unexpected_roots(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for names, error in [(["expected/a", "expected/./a"], "Duplicate"),
                                 (["other/a"], "Unexpected archive root")]:
                archive = root / "candidate.tar"
                with tarfile.open(archive, "w") as tar:
                    for name in names:
                        info = tarfile.TarInfo(name)
                        info.size = 1
                        tar.addfile(info, io.BytesIO(b"x"))
                with self.assertRaisesRegex(ValueError, error):
                    verifier.extract(archive, root / "out", "expected")


if __name__ == "__main__":
    unittest.main()
