#!/usr/bin/env python3
"""Render the matching changelog entry as GitHub release notes."""
import argparse
from pathlib import Path
import re
import tomllib
from urllib.parse import quote

REPOSITORY = "https://github.com/deminden/RNAA"


def render(changelog, version, tag, targets):
    if tag not in (version, f"v{version}"):
        raise ValueError("Release tag must match the workspace version")
    headings = list(re.finditer(r"^## ([^\n]+)$", changelog, re.MULTILINE))
    matches = [(index, heading) for index, heading in enumerate(headings)
               if heading.group(1).split(" — ", 1)[0] == version]
    if len(matches) != 1:
        raise ValueError("Expected exactly one changelog entry for the release version")
    index, heading = matches[0]
    end = headings[index + 1].start() if index + 1 < len(headings) else len(changelog)
    entry = changelog[heading.end():end].strip()
    if not entry:
        raise ValueError("Release changelog entry is empty")
    source = f"{REPOSITORY}/blob/{quote(tag, safe='')}"
    # Changelog links resolve against its repository-root location, not /releases/.
    entry = re.sub(r"\]\((?![a-zA-Z][a-zA-Z0-9+.-]*:|/|#)([^\s)]+)\)",
                   lambda match: f"]({source}/{match.group(1)})", entry)
    downloads = "\n".join(f"- `rnaa-{tag}-{target}.tar.gz`" for target in sorted(targets))
    return (f"RNAA {version}\n\n{entry}\n\n## Downloads\n\n{downloads}\n\n"
            "Use `SHA256SUMS` to verify the downloaded platform archive. Each archive "
            "contains the executable bundle, source archive, dependency inventory, "
            "release manifests and their checksums. The Linux executables need "
            "glibc 2.28 or newer (RHEL 8, Debian 10, Ubuntu 20.04).\n\n"
            f"See the [installation and upgrade guide]({source}/docs/releasing.md) "
            f"and [Linux requirements]({source}/docs/linux-support.md).\n\n"
            "## Verification\n\n"
            "Publication requires passing CI for macOS ARM64, Linux x86-64, Linux "
            "ARM64 and the declared minimum Rust version, plus the coverage and "
            "benchmark counter jobs. The three stable-Rust platform jobs also verify "
            "the packaged archives, a fresh source installation and offline smoke tests.\n\n"
            f"[Changelog]({source}/CHANGELOG.md)\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tag")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    version = tomllib.loads((root / "Cargo.toml").read_text())["workspace"]["package"]["version"]
    # Use the same platform inventory as the asset assembler.
    from assemble_release import PLATFORMS
    notes = render((root / "CHANGELOG.md").read_text(), version, args.tag, PLATFORMS.values())
    args.output.write_text(notes)


if __name__ == "__main__":
    main()
