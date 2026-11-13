from contextlib import closing
import importlib.util
from pathlib import Path
import sqlite3
import tempfile
import unittest
from unittest.mock import patch

spec = importlib.util.spec_from_file_location(
    "retained_probe", Path(__file__).resolve().parents[2] / "validation/retained-views/probe.py")
probe = importlib.util.module_from_spec(spec)
spec.loader.exec_module(probe)


class RetainedViewQualificationTests(unittest.TestCase):
    def test_catalog_readers_close_on_success_and_error_before_the_next_writer(self):
        with tempfile.TemporaryDirectory() as temporary:
            project = object.__new__(probe.w.Project)
            project.root = Path(temporary)
            with closing(sqlite3.connect(project.root / "state.sqlite")) as db:
                db.execute("CREATE TABLE evidence(value TEXT)")
                db.execute("INSERT INTO evidence VALUES ('original')")
                db.commit()
            connect = sqlite3.connect
            readers = []

            def tracked(*args, **kwargs):
                reader = connect(*args, **kwargs)
                readers.append(reader)
                return reader

            with patch.object(probe.w.sqlite3, "connect", tracked):
                self.assertEqual(project.rows("SELECT value FROM evidence"), [("original",)])
                with self.assertRaises(sqlite3.OperationalError):
                    project.rows("SELECT value FROM missing_table")
            self.assertEqual(len(readers), 2)
            for reader in readers:
                with self.assertRaises(sqlite3.ProgrammingError):
                    reader.execute("SELECT 1")

    def test_project_backup_snapshots_committed_wal_without_copying_transient_sidecars(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary) / "project"
            root.mkdir()
            project = object.__new__(probe.w.Project)
            project.root = root
            backup = root.with_name("backup")
            (root / "payload.tsv").write_bytes(b"scientific\tbytes\n")
            with closing(sqlite3.connect(root / "state.sqlite")) as writer:
                writer.execute("PRAGMA journal_mode=WAL")
                writer.execute("PRAGMA wal_autocheckpoint=0")
                writer.execute("CREATE TABLE job_attempts(state TEXT)")
                writer.execute("CREATE TABLE evidence(value TEXT)")
                writer.execute("INSERT INTO evidence VALUES ('committed WAL data')")
                writer.commit()
                self.assertGreater((root / "state.sqlite-wal").stat().st_size, 0)
                probe.backup_project(project, backup)
                self.assertEqual(project.rows("SELECT value FROM evidence"), [("committed WAL data",)])
                with closing(sqlite3.connect(backup / "state.sqlite")) as copied:
                    self.assertEqual(copied.execute("SELECT value FROM evidence").fetchall(),
                                     [("committed WAL data",)])
                    self.assertEqual(copied.execute("PRAGMA integrity_check").fetchall(), [("ok",)])
                self.assertEqual((backup / "payload.tsv").read_bytes(), b"scientific\tbytes\n")
                for suffix in ("-wal", "-shm", "-journal"):
                    self.assertFalse((backup / ("state.sqlite" + suffix)).exists())
                with self.assertRaises(ValueError):
                    probe.backup_project(project, backup)
