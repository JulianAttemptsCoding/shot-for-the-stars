import csv
import shutil
import subprocess
import sys
import tempfile
import unittest
from contextlib import closing
from pathlib import Path

import field


class FieldTest(unittest.TestCase):
    def test_archived_counts_and_perturbations(self):
        rows = list(field.compare())
        self.assertEqual(len(rows), 32)
        self.assertEqual(len({r[:5] for r in rows}), 32)
        with (field.ROOT / "triples/review.csv").open() as f:
            original = next(r for r in csv.DictReader(f) if r["id1"] == "3033874742246494848")
        with (field.ROOT / "doubles/pairs.csv").open() as f:
            wide = next(r for r in csv.DictReader(f) if r["wds"] == "07351-1212")
        self.assertEqual(rows[0][5:7], (float(original["usable_n"]), float(original["similar_n"])))
        self.assertEqual(rows[-1][6], int(wide["n_like"]))
        self.assertEqual(rows[2][5:7], (2122, 2))
        self.assertEqual(max(r[6] for r in rows), 6)
        self.assertEqual(set(rows[-1][-1].split()), {"3033866324113410560", "3033877456665716352"})


class CycleTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        (self.folder / "log").mkdir()
        shutil.copy(Path(__file__).with_name("cycle.py"), self.folder)
        (self.folder / "queue.json").write_text(
            '{"first":["study","search"],"second":["local","measure"],"review":["local","audit"]}')

    def cli(self, *args, success=True):
        run = subprocess.run([sys.executable, "cycle.py", *map(str,args)], cwd=self.folder,
                             text=True, capture_output=True, timeout=15)
        self.assertEqual(run.returncode == 0, success, run.stderr)
        return run.stdout.strip() if success else run.stderr

    def start(self, five=20, week=10, reset=4102444800):
        return self.cli("start", "--five", five, "--week", week, "--reset", reset)

    def finish(self, index, task, result, week=11):
        (self.folder / "log" / f"{index}-{task}.md").write_text(
            "Question | test\nEvidence | file\nCheck | count\nDecision | weak\nNext | compare")
        return self.cli("finish", "--run", index, "--result", result,
                        "--week", week, "--reset", 4102444800)

    def test_usage(self):
        self.assertIn("WAIT", self.cli("start"))
        for values in [(50, 0), (0, 75), (50, 75), (80, 0), (0, 80), (23, "nan"), (1, -2), (10, 5, 1)]:
            self.assertIn("WAIT", self.start(*values))
        self.assertIn("No runs", self.cli("status"))
        self.assertIn("5 min max", self.start(49,74))
        self.finish(1, "first", "verified",week=75)
        self.assertIn("WAIT", self.start(0,75))
        self.assertIn("WAIT", self.start(50,0))
        self.assertIn("second local", self.start(0,0,4103049600))

    def test_full_allowance(self):
        def preview(five,week,reset=4102444800):
            return self.cli("preview","--full-allowance","--five",five,"--week",week,"--reset",reset)
        self.assertIn("15 min max", preview(50,75))
        self.assertIn("5 min max", preview(99,75))
        self.assertIn("5 min max", preview(20,95))
        for data in [(100,0),(0,100),(99,101),(0,"nan"),(0,0,1)]:
            self.assertIn("WAIT",preview(*data))
        self.assertIn("No runs",self.cli("status"))

    def test_preview_prerequisites_and_review(self):
        (self.folder / "queue.json").write_text(
            '{"predict":["local","freeze"],"compare":["study","data",["predict"]],'
            '"review":["local","audit"],"other":["local","independent"]}')
        args = ("preview", "--five", 20, "--week", 10, "--reset", 4102444800)
        self.assertIn("PREVIEW RUN 1 predict", self.cli(*args))
        self.assertIn("No runs", self.cli("status"))
        self.assertIn("RUN 1 predict", self.start())
        self.finish(1, "predict", "blocked")
        self.assertIn("RUN 2 other", self.cli(*args))
        self.assertIn("RUN 2 other", self.start())
        self.finish(2, "other", "verified")
        self.assertIn("RUN 3 review", self.start())

    def test_verified_dependency_and_light_budget(self):
        (self.folder / "queue.json").write_text(
            '{"first":["local","calibrate"],"second":["study","apply",["first"]],'
            '"third":["local","other"]}')
        self.assertIn("15 min max", self.start())
        self.finish(1, "first", "verified", week=32)
        msg = self.start(40, 32)
        self.assertIn("second study", msg)
        self.assertIn("5 min max", msg)
        self.finish(2, "second", "verified", week=32)
        self.assertIn("5 min max", self.start(0, 73))

    def test_resume_and_retry(self):
        self.assertIn("RUN 1 first", self.start())
        self.assertIn("WAIT", self.start())
        (self.folder / "log/1-first.md").write_text("Question | test")
        self.assertIn("Missing checkpoint", self.cli("finish", "--run", 1, "--result", "verified", success=False))
        self.assertIn("SAVED", self.finish(1, "first", "retry"))
        self.assertIn("attempt 2", self.start())
        self.finish(2, "first", "retry")
        self.assertIn("RUN 3 second", self.start())
        self.finish(3, "second", "ruled-out")
        self.assertIn("RUN 4 review", self.start())
        self.finish(4, "review", "blocked")
        self.assertIn("REVIEW", self.start())

    def test_expired_run_and_reset(self):
        import sqlite3
        self.start()
        with closing(sqlite3.connect(self.folder / "runs.sqlite")) as db, db:
            db.execute("UPDATE runs SET started=0")
        self.assertIn("attempt 2", self.start())
        self.assertIn("expired", self.cli("status"))
        self.assertIn("closed", self.cli("finish", "--run", 1, "--result", "verified", success=False))
        self.finish(2, "first", "verified", week=35)
        self.assertIn("RUN 3 second", self.start(30, 35))

    def test_missing_history_and_fallback_meter(self):
        saved = self.folder / "log/1-first.md"
        saved.write_text("earlier work")
        self.assertIn("Missing run history", self.cli("start", success=False))
        saved.rename(saved.with_suffix(".bak"))
        self.assertIn("RUN 1", self.start())
        saved.write_text("Question | q\nEvidence | e\nCheck | c\nDecision | d\nNext | n")
        self.assertIn("charge 2", self.cli("finish", "--run", 1, "--result", "blocked"))
