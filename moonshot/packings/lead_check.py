"""Third check of the .pck files, written separately by the lead: the polygon is built from its corners (not from side normals), all tests in exact
fractions, with pi taken to 60 digits from mpmath. A circle fits if the centre is at least r inside each side; circles do not overlap if d^2 >= (2r)^2.
usage: python lead_check.py DIR_WITH_RADIUS_TABLES file.pck ..."""
import sys, re, pathlib, mpmath as mp
from fractions import Fraction as F
mp.mp.dps = 60; K = dict(chp=7, coc=8, cno=9, cdc=10, chd=11, cdd=12); good = 0; E = mp.mpf(10) ** -45
for f in map(pathlib.Path, sys.argv[2:]):
    kind, n = re.match(r'([a-z]+)(\d+)', f.stem).groups(); n = int(n); k = K[kind]; L = f.read_text().split('\n'); r = F(L[0].strip()); C = [tuple(map(F, l.split()[:2])) for l in L[2:] if l.strip()]
    V = [(mp.cos(-mp.pi / 2 + mp.pi * (2 * i + 1) / k), mp.sin(-mp.pi / 2 + mp.pi * (2 * i + 1) / k)) for i in range(k)]; q = lambda z: mp.mpf(z.numerator) / z.denominator; wall = mp.inf
    for i in range(k):
        (ax, ay), (bx, by) = V[i], V[(i + 1) % k]; s = mp.hypot(bx - ax, by - ay); wall = min(wall, min(((bx - ax) * (q(y) - ay) - (by - ay) * (q(x) - ax)) / s for x, y in C))
    pair = min((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 for i, a in enumerate(C) for b in C[:i]); T = {int(l.split()[0]): F(l.split()[1]) for l in pathlib.Path(sys.argv[1], kind + '_radius.txt').read_text(errors='replace').splitlines() if len(l.split()) > 1 and l.split()[0].isdigit()}
    ok = len(C) == n and wall >= q(r) - E and pair >= 4 * r * r; up = r > T[n] + F(1, 10 ** 11); good += ok and up
    if not (ok and up): print('PROBLEM', f.name, 'valid', ok, 'better than listed', up)
print(good, 'of', len(sys.argv) - 2, 'valid and better than the listed radius')
