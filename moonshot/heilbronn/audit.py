"""Independent decimal audit of circle and convex submissions. No optimizer imports."""
from decimal import Decimal, localcontext, Inexact
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import re
import sys
from zipfile import ZipFile


def value(rows, region):
    # At most 206 digits per coordinate. Allow for products and hull summation.
    with localcontext() as ctx:
        ctx.prec = 430
        ctx.traps[Inexact] = True
        p = [(Decimal(x), Decimal(y)) for x, y in rows]
        if len(p) < 3 or len(set(p)) != len(p):
            raise ValueError("too few or repeated points")
        if region == "circle" and any(x*x+y*y > 1 for x, y in p):
            raise ValueError("outside disk")
        # Precompute oriented contributions to the shoelace formula.
        edge = [[x*v-y*u for u, v in p] for x, y in p]
        indices = range(len(p))

        def area(i, j, k):
            return edge[i][j] + edge[j][k] + edge[k][i]

        small = min(abs(area(*t)) for t in combinations(indices, 3))
        if not small:
            raise ValueError("collinear triple")
        if region == "circle":
            return Fraction(small)/2
        if region != "convex":
            raise ValueError(region)
        # Gift wrapping. Collinearity has already been ruled out.
        start = i = min(indices, key=p.__getitem__)
        total = Decimal(0)
        for _ in indices:
            j = (i+1) % len(p)
            for k in indices:
                if area(i, j, k) < 0:
                    j = k
            total += edge[i][j]
            i = j
            if i == start:
                return Fraction(small)/Fraction(total)
        raise ValueError("hull failed to close")


def controls():
    diamond = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    assert value(diamond, "circle") == 1
    assert value(diamond, "convex") == Fraction(1, 2)
    assert value(diamond + [("0.2", "0.3")], "convex") == Fraction(1, 10)
    for point in [(1, 0), (0, 0), (1, "1e-30")]:
        try:
            value(diamond + [point], "circle")
        except ValueError:
            continue
        raise AssertionError(point)


def audit(dest, archive):
    controls()
    with ZipFile(archive) as z:
        root = z.namelist()[0]
        print(root)
        for folder in sorted(dest.iterdir()):
            key = folder.name
            region, n = re.fullmatch(r"(circle|convex)-n(\d+)", key).groups()
            ref = json.loads(z.read(root+f"data/canonical/{region}/n{n}.json"))
            listed = value(ref["points"], region)
            assert listed == Fraction(ref["verify"]["value_fraction"])
            old = root+f"data/sources/external/{key}/coordinates.txt"
            if old in z.namelist():
                rows = [s.split() for line in z.read(old).decode().splitlines()
                        if (s := line.partition("#")[0].strip())]
                assert len(rows) == int(n) and value(rows, region) <= listed
            lines = (folder/"coordinates.txt").read_text("ascii").splitlines()
            assert len(lines) == int(n)
            assert all(re.fullmatch(r"-?\d{1,6}\.\d{30} -?\d{1,6}\.\d{30}", x) for x in lines)
            result = value([x.split() for x in lines], region)
            assert result > listed
            meta = json.loads((folder/"meta.json").read_bytes())
            assert 0 < len(meta["ref"]) <= 300 and 0 < len(meta["credit"]) <= 300
            assert len(meta["note"]) <= 2000
            print(key, result, f"{float((result/listed-1)*100):.8f}%", flush=True)


if __name__ == "__main__":
    audit(*map(Path, sys.argv[1:]))

