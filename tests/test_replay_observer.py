"""The optional replay observer must see local opens and SQLite URI paths."""

import os
import shutil
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory


class ReplayGuardTest(unittest.TestCase):
    def test_scope(self):
        with TemporaryDirectory() as tmp:
            base = Path(tmp).resolve()
            work = base / "new"
            work.mkdir()
            shutil.copyfile(
                Path(__file__).resolve().parents[1] / "scripts" / "replay_observer.py",
                work / "sitecustomize.py",
            )
            (base / "old.dat").write_bytes(b"outside")
            (work / "link.bin").symlink_to(base / "old.dat")
            script = """
import pathlib,sqlite3
p=pathlib.Path("data.txt")
p.write_bytes(b"public")
assert p.read_bytes()==b"public"
with sqlite3.connect("bank.db") as db:assert db.execute("select 1").fetchone()==(1,)
for name in ("../old.dat","link.bin","reference/target.json","tune.json","prior-results.json"):
    try:
        pathlib.Path(name).read_bytes()
    except PermissionError:
        continue
    raise RuntimeError("unexpected read")
try:
    sqlite3.connect("file:..%2Fold.dat?mode=ro",uri=True)
except PermissionError:
    pass
else:raise RuntimeError("unexpected sqlite connection")
"""
            result = subprocess.run(
                [sys.executable, "-c", script],
                cwd=work,
                env=dict(
                    os.environ,
                    PYTHONPATH=str(work),
                    PYTHONSAFEPATH="1",
                    PXRD_AUDIT_SCOPE=str(base),
                    PXRD_AUDIT_ALLOW=str(work),
                ),
                capture_output=True,
                text=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stderr.count("PXRD_AUDIT_ACTIVE"), 1)
            self.assertEqual(result.stderr.count("PXRD_AUDIT_DENIED open"), 5)
            self.assertEqual(result.stderr.count("PXRD_AUDIT_DENIED sqlite3.connect"), 1)
