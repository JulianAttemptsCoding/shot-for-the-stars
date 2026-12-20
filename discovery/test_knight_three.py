"""Regression checks of the delivered no-dependency proof."""
import hashlib
from pathlib import Path
import subprocess
import sys
import unittest
import zipfile

ROOT = Path(__file__).resolve().parent/"knight_three"


class ThreeCellProof(unittest.TestCase):
    def test_census(self):
        actual=subprocess.check_output([sys.executable,"-B","verify.py","--full"],cwd=ROOT)
        self.assertEqual(actual.replace(b"\r\n",b"\n"),(ROOT/"expected.txt").read_bytes().replace(b"\r\n",b"\n"))
        self.assertIn(b"exact six-tick rules 17179869184",actual)

    def test_package(self):
        with zipfile.ZipFile(ROOT.with_suffix(".zip")) as z:
            for record in z.read("SHA256SUMS").decode().splitlines():
                digest,name=record.split()
                raw=z.read(name)
                self.assertEqual(digest,hashlib.sha256(raw).hexdigest())
                self.assertEqual(raw.replace(b"\r\n",b"\n"),(ROOT/name).read_bytes().replace(b"\r\n",b"\n"))
            for tick in (6,7,11):
                rule=z.read(f"tick{tick}.rle").split(b"MAP")[1].splitlines()[0]
                self.assertIn(rule,z.read("replay.html"))
