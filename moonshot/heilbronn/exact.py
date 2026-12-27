"""Integer-only check on the exported decimals. Circle scores omit 1/pi."""
from decimal import Decimal
from fractions import Fraction
from itertools import combinations
import json
from math import isqrt
from pathlib import Path
import re
import sys
import zipfile


def cross(a, b, c):
    return (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])


def chain(points):
    hull = []
    for p in points:
        while len(hull) >= 2 and cross(hull[-2], hull[-1], p) <= 0:
            hull.pop()
        hull.append(p)
    return hull[:-1]


def measure(rows, kind):
    if any(len(row) != 2 or any(not re.fullmatch(r"-?\d{1,6}(?:\.\d{1,200})?", x)
                                for x in row) for row in rows):
        raise ValueError("invalid coordinate format")
    unit = 10**max(len(x.partition(".")[2]) for row in rows for x in row)
    points = [tuple(int(Fraction(x)*unit) for x in row) for row in rows]
    if len(points) < 3 or len(set(points)) != len(points):
        raise ValueError("point count or duplicate")
    for x, y in points:
        if kind in ("square", "triangle") and not (0 <= x <= unit and 0 <= y <= unit):
            raise ValueError("outside square")
        if kind == "triangle" and x+y > unit:
            raise ValueError("outside triangle")
        if kind == "circle" and x*x + y*y > unit*unit:
            raise ValueError("outside disk")
    bottom = min(abs(cross(*tri)) for tri in combinations(points, 3))
    if bottom == 0:
        raise ValueError("collinear")
    if kind == "convex":
        pts = sorted(points)
        hull = chain(pts) + chain(reversed(pts))
        norm = sum(cross(hull[0], a, b) for a, b in zip(hull[1:], hull[2:]))
    else:
        norm = {"triangle": 1, "square": 2, "circle": 2}[kind]*unit*unit
    return Fraction(bottom, norm)


def export(points, kind):
    unit = 10**30
    def fixed(i):
        return ("-" if i < 0 else "") + str(abs(i)//unit) + "." + f"{abs(i)%unit:030d}"
    rows = []
    for point in points:
        x, y = (int(Fraction(Decimal.from_float(v))*unit) for v in point)
        if kind == "circle" and x*x+y*y > unit*unit:
            r = isqrt(x*x+y*y)+1
            x, y = (int(Fraction(t*unit, r)) for t in (x, y))
        if kind == "triangle" and x+y > unit:
            x, y = (int(Fraction(t*unit, x+y)) for t in (x, y))
        rows.append([fixed(x), fixed(y)])
    return rows


def selftest():
    p = [["0", "0"], ["1", "0"], ["0", "1"]]
    for kind in ("triangle", "convex", "square", "circle"):
        assert measure(p, kind) == (1 if kind in ("triangle", "convex") else Fraction(1, 2))
    for kind, bad in [("circle", ["1", "0.00000000000000001"]),
                      ("triangle", ["1", "0.01"]), ("square", ["-0.1", "1"]),
                      ("convex", ["0", "0"]), ("convex", ["0.5", "0"])]:
        try:
            measure(p+[bad], kind)
        except ValueError:
            continue
        raise AssertionError("corruption accepted")
    print("exact controls passed")


def prepare(folder, dest, archive):
    with zipfile.ZipFile(archive) as z:
        db = {(d["variant"], d["n"]): d for name in z.namelist()
              if "/data/canonical/" in name and name.endswith(".json")
              for d in [json.loads(z.read(name))]}
    chosen = {}
    for path in sorted((folder/"trials").glob("*.json")):
        t = json.loads(path.read_text())
        key = t["kind"], len(t["points"])
        if t["value"] > max(t["base"], t["start"])*1.000001:
            if key not in chosen or t["value"] > chosen[key][1]["value"]:
                chosen[key] = path.stem, t
    for (kind, n), (seed, t) in sorted(chosen.items()):
        ref = db[kind, n]
        base = Fraction(ref["verify"]["value_fraction"])
        assert measure(ref["points"], kind) == base
        with zipfile.ZipFile(folder/"sources.zip") as z:
            suffix = f"/data/canonical/{t['src']}/n{t['n']:02}.json"
            src = json.loads(z.read(next(x for x in z.namelist() if x.endswith(suffix))))
        raw = src["points"].copy()
        if t["remove"] >= 0:
            raw.pop(t["remove"])
        elif t["remove"] < -1:
            raw.extend(export([t["added"]], kind))
        start = measure(raw, kind)
        rows = export(t["points"], kind)
        result = measure(rows, kind)
        if result <= max(base, start):
            print("skip", seed)
            continue
        target = dest/f"{kind}-n{n:02}"
        target.mkdir(parents=True, exist_ok=True)
        name = src["credit"]["found"]["name"]
        method = f"I started from the {t['src']} n={t['n']} configuration by {name}"
        if t["remove"] >= 0:
            method += f", removed point {t['remove']+1} (one-based)"
        elif t["remove"] < -1:
            method += ", added a point away from lines through existing pairs"
        method += " and refined the coordinates by sequential linear programming."
        meta = {"ref": f"Local refinement of heilbronn-site 498c58b, {t['src']}/n{t['n']} by {name}.",
                "credit": "Julian, December 2026", "note": method}
        (target/"meta.json").write_text(json.dumps(meta, indent=2)+"\n", encoding="utf8")
        out = target/"coordinates.txt"
        out.write_text("".join(" ".join(r)+"\n" for r in rows), encoding="ascii")
        written = [line.split() for line in out.read_text().splitlines()]
        assert len(written) == n and measure(written, kind) == result
        print(seed, "exact", result, "gain %", float((result/base-1)*100),
              "over seed %", float((result/start-1)*100), flush=True)


if __name__ == "__main__":
    selftest()
    if len(sys.argv) > 1:
        prepare(*map(Path, sys.argv[1:]))
