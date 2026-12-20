"""A local, serial checkpoint for one research question per scheduled run."""
import argparse
import json
import math
import sqlite3
import time
from contextlib import closing
from pathlib import Path


ROOT = Path(__file__).resolve().parent
LEASE = 3600


def valid(value):
    return value is not None and math.isfinite(value) and 0 <= value <= 100


def start(db, queue, now, five, week, reset, full_allowance=False):
    if not (valid(five) and valid(week) and reset and reset > now):
        return "WAIT missing or stale usage"
    # These are USED percentages. The caller also checks ordinaryUsageAllowed.
    if five >= 100 or week >= 100:
        return "WAIT ordinary allowance exhausted"
    if not full_allowance and (five >= 50 or week >= 75):
        return f"WAIT account reserve | remaining: five-hour {100-five:g}%, weekly {100-week:g}%"
    active = db.execute("SELECT id, started FROM runs WHERE outcome IS NULL").fetchone()
    if active:
        if now - active[1] < LEASE:
            return "WAIT another run is active"
        db.execute("UPDATE runs SET outcome='expired' WHERE id=?", (active[0],))
    light = max(five, week) >= 95 if full_allowance else five >= 40 or week >= 73
    choices = []
    verified = {task for task, in db.execute("SELECT task FROM runs WHERE outcome='verified'")}
    earlier = set()
    for key, entry in queue.items():
        kind, question, *extra = entry
        if kind not in ("study", "local") or not key.replace("-", "").isalnum() or len(extra) > 1:
            raise ValueError("Invalid queue entry " + key)
        requires = extra[0] if extra else []
        if not isinstance(requires, list) or not earlier.issuperset(requires):
            raise ValueError("Prerequisites must appear earlier in queue for " + key)
        earlier.add(key)
        if not verified.issuperset(requires):
            continue
        history = db.execute("SELECT outcome FROM runs WHERE task=?", (key,)).fetchall()
        if any(row[0] in ("verified", "ruled-out", "blocked") for row in history):
            continue
        if len(history) < 2:
            choices.append((key, kind, question, len(history)))
    if not choices:
        return "REVIEW queue exhausted or retry limit reached"
    for key, kind, question, attempts in choices:
        if key == "review" and len(choices) > 1:
            continue
        cursor = db.execute(
            "INSERT INTO runs(task,started,five,week,reset) VALUES(?,?,?,?,?)",
            (key, now, five, week, reset))
        minutes = 5 if light else 15
        return (f"RUN {cursor.lastrowid} {key} {kind} attempt {attempts+1} | "
                f"{minutes} min max | remaining: five-hour {100-five:g}%, weekly {100-week:g}% | {question}")


def finish(db, folder, now, run, result, week, reset):
    row = db.execute("SELECT task,week,reset,started FROM runs WHERE id=? AND outcome IS NULL",
                     (run,)).fetchone()
    if not row or now - row[3] >= LEASE:
        raise ValueError("Run is closed or expired")
    note = folder / f"{run}-{row[0]}.md"
    lines = note.read_text(encoding="utf-8-sig").splitlines()
    for label in ("Question", "Evidence", "Check", "Decision", "Next"):
        if not any(line.startswith(label + " | ") and line.split("|", 1)[1].strip() for line in lines):
            raise ValueError("Missing checkpoint section " + label)
    # Account-wide deltas are noisy. Charge two points for an interrupted run
    # or unavailable end reading, at least one even if the meter rounds down.
    cost = max(1, week-row[1]) if valid(week) and reset == row[2] and reset > now and week >= row[1] else 2
    db.execute("UPDATE runs SET outcome=?,cost=? WHERE id=?", (result, cost, run))
    return f"SAVED {note.name} {result} | budget charge {cost:g}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["start", "preview", "finish", "status"])
    parser.add_argument("--five", type=float)
    parser.add_argument("--week", type=float)
    parser.add_argument("--reset", type=int, help="Weekly reset as Unix seconds")
    parser.add_argument("--full-allowance", action="store_true",
                        help="Use the remaining included allowance without the optional reserve")
    parser.add_argument("--run", type=int)
    parser.add_argument("--result", choices=["verified", "ruled-out", "blocked", "retry"])
    args = parser.parse_args()
    with closing(sqlite3.connect(ROOT / "runs.sqlite")) as db, db:
        db.execute("BEGIN IMMEDIATE")
        db.execute("""CREATE TABLE IF NOT EXISTS runs(
            id INTEGER PRIMARY KEY, task TEXT, started INTEGER, five REAL,
            week REAL, reset INTEGER, outcome TEXT, cost REAL DEFAULT 2)""")
        now = int(time.time())
        if args.action in ("start", "preview"):
            queue = json.loads((ROOT / "queue.json").read_text(encoding="utf-8-sig"))
            if not db.execute("SELECT 1 FROM runs LIMIT 1").fetchone() and any((ROOT / "log").glob("[0-9]*-*.md")):
                raise ValueError("Missing run history. Reconcile existing checkpoints first.")
            msg = start(db, queue, now, args.five, args.week, args.reset, args.full_allowance)
            if args.action == "preview":
                db.rollback()
                msg = "PREVIEW " + msg
        elif args.action == "finish":
            if not args.run or not args.result:
                parser.error("finish needs --run and --result")
            msg = finish(db, ROOT / "log", now, args.run, args.result, args.week, args.reset)
        else:
            rows = db.execute("""SELECT id,task,datetime(started,'unixepoch'),outcome,cost
                                 FROM runs ORDER BY id DESC LIMIT 12""").fetchall()
            msg = "\n".join(map(str,rows)) or "No runs yet"
    print(msg)


if __name__ == "__main__":
    main()
