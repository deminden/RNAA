"""Standard-library helpers for local, reproducible CLI qualification projects."""
import hashlib
import json
from pathlib import Path
import platform
import re
import sqlite3
import subprocess


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path, algorithm="sha256"):
    result = hashlib.new(algorithm)
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(65536), b""):
            result.update(chunk)
    return result.hexdigest()


def setting(text, section, key, value):
    pattern = r"(?ms)(^\[" + re.escape(section) + r"\]\n)(.*?)(?=^\[|\Z)"
    def replace(match):
        body, count = re.subn(r"(?m)^" + re.escape(key) + r"\s*=.*$",
                              key + " = " + json.dumps(value), match[2])
        require(count == 1, f"Generated config lacks a unique {section}.{key}")
        return match[1] + body
    result, count = re.subn(pattern, replace, text)
    require(count == 1, f"Generated config lacks section {section}")
    return result


def compiler_inputs(repo):
    """Bind the binary to workspace compiler inputs, separately from this report."""
    roots = [repo / "crates", repo / "vendor/fasterp", repo / "schemas", repo / "migrations"]
    names = {repo / "Cargo.toml", repo / "Cargo.lock"}
    for root in roots:
        names.update(path for path in root.rglob("*")
                     if path.is_file() and "target" not in path.relative_to(root).parts)
    return {path.relative_to(repo).as_posix(): digest(path) for path in sorted(names)}


def runtime(binary):
    return {"platform": platform.system(), "machine": platform.machine(),
            "binary_sha256": digest(binary)}


class Project:
    def __init__(self, binary, root):
        self.binary = Path(binary).resolve(strict=True)
        self.root = Path(root).resolve()
        require(not self.root.exists(), "Use a fresh project prefix; existing projects are preserved")
        self.logs = {}
        self.step("init", "init")

    def step(self, label, *arguments, ok=True, timeout=600):
        result = subprocess.run([str(self.binary), "--root", str(self.root), *map(str, arguments)],
                                capture_output=True, text=True, timeout=timeout)
        log = Path(str(self.root) + "." + label + ".log")
        log.write_text(result.stdout + result.stderr)
        self.logs[label] = digest(log)
        require((result.returncode == 0) == ok,
                f"{label}: unexpected exit {result.returncode}; inspect {log}")
        return result

    def configure(self, settings):
        path = self.root / "rnaa.toml"
        text = path.read_text()
        for section, key, value in settings:
            text = setting(text, section, key, value)
        path.write_text(text)

    def rows(self, sql, parameters=()):
        with sqlite3.connect(self.root / "state.sqlite", timeout=30) as db:
            db.execute("pragma query_only=on")
            return db.execute(sql, parameters).fetchall()

    def heads(self):
        return self.rows("select output_group,subject,generation_id from generation_heads "
                         "order by output_group,subject")

    def head(self, group, subject="RUN1"):
        rows = self.rows("select generation_id from generation_heads where output_group=? and subject=?",
                         (group, subject))
        require(len(rows) == 1, f"Missing {group} head for {subject}")
        return rows[0][0]

    def outputs(self, group, subject="RUN1"):
        rows = self.rows("select artifacts_json from artifact_generations where generation_id=?",
                         (self.head(group, subject),))
        return json.loads(rows[0][0])

    def lineage(self, label, group, subject="RUN1"):
        self.step(label, "lineage", "--group", group, "--subject", subject, "--verify")
