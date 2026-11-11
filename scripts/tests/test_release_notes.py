import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
import tomllib
import unittest

spec = importlib.util.spec_from_file_location(
    "release_notes", Path(__file__).resolve().parents[1] / "release_notes.py")
notes = importlib.util.module_from_spec(spec)
spec.loader.exec_module(notes)


class ReleaseNotesTests(unittest.TestCase):
    changelog = """# Changelog

## 0.4.0 — unreleased

- A future change.

## 0.3.1 — 2026-11-05

- Updated engine. See [audit](validation/dependencies/audit.json).
- [Upstream](https://example.com/release) and [details](#details).

### Upgrade notes

Reprocessing needs original inputs.

## 0.3.0 — 2026-10-31

- An older change.
"""

    def test_selects_exact_entry_and_keeps_upgrade_notes(self):
        result = notes.render(self.changelog, "0.3.1", "0.3.1", ["aarch64-apple-darwin"])
        self.assertIn("Updated engine", result)
        self.assertIn("Reprocessing needs original inputs", result)
        self.assertNotIn("future change", result)
        self.assertNotIn("older change", result)
        self.assertIn("blob/0.3.1/validation/dependencies/audit.json", result)
        self.assertIn("[Upstream](https://example.com/release)", result)
        self.assertIn("[details](#details)", result)

    def test_prefixed_prerelease_uses_actual_tag_in_links_and_assets(self):
        result = notes.render("## 0.4.0-rc.1\n\n- Preview.\n", "0.4.0-rc.1",
                              "v0.4.0-rc.1", ["x86_64-unknown-linux-gnu"])
        self.assertIn("blob/v0.4.0-rc.1/CHANGELOG.md", result)
        self.assertIn("rnaa-v0.4.0-rc.1-x86_64-unknown-linux-gnu.tar.gz", result)

    def test_rejects_wrong_tag_missing_duplicate_or_empty_entries(self):
        for changelog, tag in [(self.changelog, "0.3.0"),
                               ("## 0.3.10\n\n- Other.\n", "0.3.1"),
                               ("## 0.3.1\n\n## 0.3.0\n\n- Older.\n", "0.3.1"),
                               ("## 0.3.1\n\n- One.\n\n## 0.3.1\n\n- Two.\n", "0.3.1")]:
            with self.subTest(changelog=changelog, tag=tag), self.assertRaises(ValueError):
                notes.render(changelog, "0.3.1", tag, [])

    def test_cli_renders_current_workspace_with_assembled_platform_names(self):
        root = Path(__file__).resolve().parents[2]
        version = tomllib.loads((root / "Cargo.toml").read_text())["workspace"]["package"]["version"]
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "notes.md"
            subprocess.run([sys.executable, str(root / "scripts/release_notes.py"),
                            version, str(output)], check=True)
            result = output.read_text()
        for target in ("aarch64-apple-darwin", "aarch64-unknown-linux-gnu", "x86_64-unknown-linux-gnu"):
            self.assertIn(f"rnaa-{version}-{target}.tar.gz", result)
