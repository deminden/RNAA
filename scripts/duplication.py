#!/usr/bin/env python3
"""Duplicated-window share of Rust sources (WP5.2 metric).

A line counts as duplicated when it lies inside a window of WINDOW consecutive
normalised lines (whitespace stripped, blank lines, comments and lone braces
dropped) that occurs more than once across all files given.

  python3 scripts/duplication.py crates/rnaa/tests            # share
  python3 scripts/duplication.py crates/rnaa/tests --top 15   # worst windows
"""
import argparse
import collections
import pathlib
import sys

TRIVIAL = {"", "{", "}", "};", "})", "});", ")", ");", "]", "],", "Ok(())", "}?;", "})?;", "?;"}


def lines(path):
    out = []
    for number, raw in enumerate(path.read_text(errors="replace").splitlines(), 1):
        text = raw.strip()
        if text in TRIVIAL or text.startswith("//") or text.startswith("use "):
            continue
        out.append((number, text))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("roots", nargs="+")
    parser.add_argument("--window", type=int, default=6)
    parser.add_argument("--top", type=int, default=0)
    parser.add_argument("--max", type=float, help="fail if the share exceeds this percentage")
    args = parser.parse_args()
    files = sorted(p for root in args.roots for p in pathlib.Path(root).rglob("*.rs"))
    content = {path: lines(path) for path in files}
    windows = collections.defaultdict(list)
    for path, body in content.items():
        for start in range(len(body) - args.window + 1):
            key = "\n".join(text for _, text in body[start:start + args.window])
            windows[key].append((path, start))
    duplicated = {path: set() for path in files}
    for places in windows.values():
        if len(places) > 1:
            for path, start in places:
                duplicated[path].update(range(start, start + args.window))
    total = sum(len(body) for body in content.values())
    dup = sum(len(lines_) for lines_ in duplicated.values())
    share = 100.0 * dup / max(total, 1)
    print(f"{len(files)} files, {total} lines, {dup} in repeated {args.window}-line windows: {share:.1f}%")
    if args.top:
        ranked = sorted(((len(p), k) for k, p in windows.items() if len(p) > 1), reverse=True)
        for count, key in ranked[:args.top]:
            print(f"--- x{count}\n{key}")
        per_file = sorted(((len(d), str(p)) for p, d in duplicated.items()), reverse=True)
        print("--- files with most duplicated lines")
        for count, name in per_file[:args.top]:
            print(f"{count:6} {name}")
    if args.max is not None and share > args.max:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
