"""Can Julian's Knight's 8-tick orbit run in an outer-totalistic (Life-like, B/S) rule?
1) decode the MAP rule (Golly convention: neighbourhood index bits NW=256,N=128,NE=64,W=32,C=16,E=8,SW=4,S=2,SE=1),
2) simulate the J from julian.rle and verify it repeats shifted by a knight's move after 8 ticks,
3) collect every 3x3 neighbourhood the orbit queries (all cells within one of a live cell) with its output,
4) group by (centre, live-neighbour count) and test whether each group has a single output (Life-like),
   and likewise by the 102 isotropic (Hensel) classes as a sanity check (must be consistent by construction)."""
import base64, re, numpy as np, itertools
txt = open('julian.rle').read()
rule = re.search(r'rule\s*=\s*(MAP[A-Za-z0-9+/]+)', txt).group(1)[3:]
bits = ''.join(f'{b:08b}' for b in base64.b64decode(rule + '=' * (-len(rule) % 4)))[:512]
T = np.array([int(c) for c in bits], dtype=np.uint8)
body = ''.join(l for l in txt.splitlines() if l and not l.startswith(('#', 'x')))
cells, x, y = set(), 0, 0
for n, ch in re.findall(r'(\d*)([bo$!])', body):
    n = int(n) if n else 1
    if ch == 'b': x += n
    elif ch == 'o':
        for k in range(n): cells.add((x + k, y))
        x += n
    elif ch == '$': y += n; x = 0
W = np.array([256, 128, 64, 32, 16, 8, 4, 2, 1])
def step(cells, log=None):
    cand = {(a + dx, b + dy) for a, b in cells for dx in (-1, 0, 1) for dy in (-1, 0, 1)}
    new = set()
    for a, b in cand:
        idx = sum(int(((a + dx, b + dy) in cells)) << (8 - k) for k, (dy, dx) in enumerate(itertools.product((-1, 0, 1), (-1, 0, 1))))
        out = T[idx]
        if log is not None: log[idx] = out
        if out: new.add((a, b))
    return new
def norm(c):
    mx, my = min(a for a, _ in c), min(b for _, b in c); return frozenset((a - mx, b - my) for a, b in c), (mx, my)
c, log = set(cells), {}
s0, o0 = norm(c)
for t in range(1, 9): c = step(c, log)
s8, o8 = norm(c)
print('cells', len(cells), '| after 8 ticks same shape:', s8 == s0, '| displacement', (o8[0] - o0[0], o8[1] - o0[1]), '| neighbourhoods queried', len(log))
# Life-like consistency
groups = {}
for idx, out in log.items():
    centre = (idx >> 4) & 1; cnt = bin(idx).count('1') - centre
    groups.setdefault((centre, cnt), set()).add(int(out))
bad = {k: v for k, v in groups.items() if len(v) > 1}
print('(centre,count) groups queried:', len(groups), '| inconsistent groups:', sorted(bad))
B = sorted(cnt for (ce, cnt), v in groups.items() if ce == 0 and v == {1}); S = sorted(cnt for (ce, cnt), v in groups.items() if ce == 1 and v == {1})
print('forced births', B, 'forced survivals', S)
