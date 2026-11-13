import importlib.util
from pathlib import Path
import subprocess
import tempfile
import unittest

spec = importlib.util.spec_from_file_location(
    "workflow", Path(__file__).resolve().parents[2] / "validation/cli/workflow.py")
workflow = importlib.util.module_from_spec(spec)
spec.loader.exec_module(workflow)


class WorkflowProvenanceTests(unittest.TestCase):
    def sources(self, root):
        files = {
            "Cargo.toml": b"[workspace]\n",
            "Cargo.lock": b"locked\n",
            "crates/core/src/lib.rs": b"pub fn original() {}\n",
            "vendor/fasterp/fixture.fastq": b"tracked fixture\n",
            "vendor/fasterp/.gitignore": b"generated.fq\nreports/\n",
            ".cargo/config.toml": b"[build]\n",
        }
        for name, data in files.items():
            path = root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
        return files

    def test_generated_vendor_outputs_do_not_change_inputs_but_real_sources_do(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            files = self.sources(root)
            subprocess.run(["git", "init", "--quiet", str(root)], check=True)
            subprocess.run(["git", "add", "."], cwd=root, check=True)
            initial = workflow.compiler_inputs(root)
            (root / "vendor/fasterp/generated.fq").write_bytes(b"generated FASTQ\n")
            reports = root / "vendor/fasterp/reports"
            reports.mkdir()
            (reports / "fasterp.json").write_bytes(b"{}")
            self.assertEqual(workflow.compiler_inputs(root), initial)
            self.assertEqual(set(initial), set(files))
            source = root / "crates/core/src/lib.rs"
            source.write_bytes(b"pub fn changed() {}\n")
            self.assertNotEqual(workflow.compiler_inputs(root)[str(source.relative_to(root))],
                                initial[str(source.relative_to(root))])
            extra = root / "crates/core/src/new.rs"
            extra.write_bytes(b"pub fn new() {}\n")
            self.assertIn("crates/core/src/new.rs", workflow.compiler_inputs(root))

    def test_git_discovery_uses_tracked_deletions_but_explicit_inventory_remains_strict(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            files = self.sources(root)
            subprocess.run(["git", "init", "--quiet", str(root)], check=True)
            subprocess.run(["git", "add", "."], cwd=root, check=True)
            self.assertEqual(set(workflow.compiler_inputs(root)), set(files))
            deleted = "vendor/fasterp/fixture.fastq"
            (root / deleted).unlink()
            self.assertEqual(set(workflow.compiler_inputs(root)), set(files) - {deleted})
            with self.assertRaises(ValueError):
                workflow.compiler_inputs(root, source_names=files)
            (root / "Cargo.lock").unlink()
            with self.assertRaises(ValueError):
                workflow.compiler_inputs(root)

    def test_explicit_frozen_inventory_works_without_git_and_rejects_missing_or_unsafe_files(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            files = self.sources(root)
            (root / "vendor/fasterp/generated.fq").write_bytes(b"runtime output\n")
            actual = workflow.compiler_inputs(root, source_names=files)
            self.assertEqual(set(actual), set(files))
            self.assertEqual(actual["vendor/fasterp/fixture.fastq"],
                             workflow.digest(root / "vendor/fasterp/fixture.fastq"))
            for invalid in ["crates/core/missing.rs", "crates/../outside.rs", "/crates/absolute.rs"]:
                with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                    workflow.compiler_inputs(root, source_names=[*files, invalid])
