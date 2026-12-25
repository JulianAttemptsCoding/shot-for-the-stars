"""Separate check of .pck files with exact decimal input and 50-digit arithmetic. Shares no code with the search or the refiner.
Every centre must lie at least r inside every side of the regular polygon (circumradius 1, centre 0, flat side down) and all
centres at least 2r apart, with r and the coordinates exactly as printed in the file.
usage: python check50.py <file.pck> ...            prints slack; exit code 1 if any file fails
       python check50.py --csv records.csv --live DIR <file.pck> ...   also compares with the listed radius (DIR/<kind>_radius.txt)"""
import re, sys, pathlib
from decimal import Decimal as D, getcontext
getcontext().prec = 60
SIDES = dict(cpt=5, chx=6, chp=7, coc=8, cno=9, cdc=10, chd=11, cdd=12, ctd=13, crd=14, cpd=15, cxd=16, ced=17)

def pi():                                    # Machin
    def atan_inv(k):
        s, t, n = D(0), D(1)/k, 0
        while abs(t) > D(10)**-58: s += (t if n % 2 == 0 else -t)/(2*n+1); t /= k*k; n += 1
        return s
    return 4*(4*atan_inv(5)-atan_inv(239))
PI = pi()
def cs(a):                                   # cos and sin by series after halving
    a = a/2**10; c = s = D(0); t = D(1); n = 0
    while abs(t) > D(10)**-59 or n < 4:
        if n % 4 == 0: c += t
        elif n % 4 == 1: s += t
        elif n % 4 == 2: c -= t
        else: s -= t
        n += 1; t = t*a/n
    for _ in range(10): c, s = c*c-s*s, 2*c*s
    return c, s

def check(f):
    L = pathlib.Path(f).read_text().split('\n'); r = D(L[0].strip()); P = [tuple(map(D, l.split()[:2])) for l in L[2:] if l.strip()]
    m = re.fullmatch(r'([a-z]+)(\d+)', pathlib.Path(f).stem); kind, n = m[1], int(m[2]); k = SIDES[kind]; ap = cs(PI/k)[0]
    nm = [cs(-PI/2+2*PI*i/k) for i in range(k)]
    wall = min(ap-a*x-b*y for x, y in P for a, b in nm)-r
    q = min((P[i][0]-P[j][0])**2+(P[i][1]-P[j][1])**2 for i in range(len(P)) for j in range(i)); pair = q.sqrt()-2*r
    return kind, n, r, len(P) == n and wall >= 0 and q >= 4*r*r, wall, pair, len(P)

if __name__ == '__main__':
    v = sys.argv[1:]; csv = live = None
    if '--csv' in v: i = v.index('--csv'); csv = v[i+1]; del v[i:i+2]
    if '--live' in v: i = v.index('--live'); live = pathlib.Path(v[i+1]); del v[i:i+2]
    bad = 0; rows = []; T = {}
    for f in v:
        kind, n, r, ok, wall, pair, m = check(f); bad += not ok; g = ''
        if live:
            if kind not in T:
                T[kind] = {}
                for what in ('radius', 'author'):
                    for l in (live/f'{kind}_{what}.txt').read_bytes().decode('latin-1').splitlines():
                        q = l.split(None, 1)
                        if len(q) == 2 and q[0].isdigit(): T[kind].setdefault(int(q[0]), {})[what] = q[1].strip()
            old = T[kind].get(n, {}).get('radius'); g = r/D(old)-1 if old else None
            rows.append((kind, n, old or '', T[kind].get(n, {}).get('author', ''), str(r), f'{g:.4e}' if old else '', 'pass' if ok else 'FAIL', f'{wall:.1e}', f'{pair:.1e}'))
        if not csv: print(pathlib.Path(f).name, 'pass' if ok else 'FAIL', 'circles', m, 'wall slack', f'{wall:.2e}', 'pair slack', f'{pair:.2e}', f'gain {g:.4e}' if g else '')
    if csv:
        rows.sort(); pathlib.Path(csv).write_text('container,N,listed_radius,listed_holder,new_radius,relative_gain,check_50_digits,wall_slack,pair_slack\n'+'\n'.join(','.join(f'"{c}"' if ',' in str(c) else str(c) for c in q) for q in rows)+'\n')
        print(len(rows), 'files,', len(rows)-bad, 'pass,', sum(1 for q in rows if q[5] and D(q[5]) > D('1e-9') and q[6] == 'pass'), 'pass and beat the listed value by more than 1e-9')
    sys.exit(bool(bad))
