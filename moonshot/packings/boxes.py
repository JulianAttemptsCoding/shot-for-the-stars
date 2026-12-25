"""Containers used on packomania.com, in the site's own scaling, and reading of its tables. No network access here."""
import math, os, pathlib
SCRATCH = pathlib.Path(os.environ.get('PACK_SCRATCH', __import__('os').path.expanduser('~') + r'/AppData/Local/Temp/claude/s/229317986143/scratchpad/packings'))
WEB = SCRATCH/'web'
POLY = dict(cpt=5, chx=6, chp=7, coc=8, cno=9, cdc=10, chd=11, cdd=12, ctd=13, crd=14, cpd=15, cxd=16, ced=17)
CRC = {f'crc_{k}00': k/10 for k in range(1, 9)}

def box(kind):
    """dict(planes=[(nx, ny, a)], arc=R or 0, verts=[(x, y)]): nx*x + ny*y <= a, |p| <= R"""
    if kind in POLY:                       # circumradius 1, flat side at the bottom
        k = POLY[kind]; ap = math.cos(math.pi/k)
        pl = [(math.cos(-math.pi/2+2*math.pi*i/k), math.sin(-math.pi/2+2*math.pi*i/k), ap) for i in range(k)]
        v = [(math.cos(-math.pi/2+math.pi/k+2*math.pi*i/k), math.sin(-math.pi/2+math.pi/k+2*math.pi*i/k)) for i in range(k)]
        return dict(planes=pl, arc=0, verts=v)
    if kind == 'csq' or kind[:4] == 'csqx' or kind in ('csqn', 'csqr', 'csqs'):   # unit square centred at 0
        return dict(planes=[(1, 0, .5), (-1, 0, .5), (0, 1, .5), (0, -1, .5)], arc=0, verts=[(-.5, -.5), (.5, .5), (.5, -.5), (-.5, .5)])
    if kind in ('cci', 'ccin', 'ccir', 'ccis', 'ccic', 'ccib'):
        return dict(planes=[], arc=1, verts=[(-1, -1), (1, 1)])
    if kind in CRC:                        # 1 x h, centred
        h = CRC[kind]
        return dict(planes=[(1, 0, .5), (-1, 0, .5), (0, 1, h/2), (0, -1, h/2)], arc=0, verts=[(-.5, -h/2), (.5, h/2)])
    if kind == 'csc':                      # half disc of radius 1, y >= 0 (origin on the flat side)
        return dict(planes=[(0, -1, 0)], arc=1, verts=[(-1, 0), (1, 1)])
    if kind == 'ccq':
        return dict(planes=[(-1, 0, 0), (0, -1, 0)], arc=1, verts=[(0, 0), (1, 1)])
    if kind == 'crt':                      # legs of length 1 on the axes
        q = math.sqrt(.5)
        return dict(planes=[(-1, 0, 0), (0, -1, 0), (q, q, q)], arc=0, verts=[(0, 0), (1, 1)])
    raise KeyError(kind)

def radii(kind, n):
    """relative radii in the site's order (smallest first); None = equal"""
    p = dict(ccin=1, csqn=1, ccir=.5, csqr=.5, ccis=-.5, csqs=-.5, ccic=-2/3, ccib=-.2).get(kind)
    if p is None: return None
    r = sorted(i**p for i in range(1, n+1)); return [v/r[-1] for v in r]

def table(kind, what='radius'):
    """last copy read from the site (live/ first)"""
    d = {}
    f = SCRATCH/'live'/f'{kind}_{what}.txt'
    if not f.exists(): f = WEB/'txt'/f'{kind}_{what}.txt'
    for line in f.read_bytes().decode('latin-1').splitlines():
        q = line.split(None, 1)
        if len(q) == 2 and q[0].isdigit(): d[int(q[0])] = q[1].strip()
    return d

def job(kind, n, out, rref, seconds, seed, path, **kw):
    b = box(kind); L = [f'N {n}']
    L += [f'plane {a!r} {c!r} {d!r}' for a, c, d in b['planes']]
    if b['arc']: L.append(f'arc {b["arc"]}')
    L += [f'vert {a!r} {c!r}' for a, c in b['verts']]
    r = radii(kind, n)
    if r: L.append('radii ' + ' '.join(repr(v) for v in r))
    L += [f'out {out}', f'time {seconds}', f'seed {seed}', f'rref {rref!r}'] + [f'{k} {v}' for k, v in kw.items()]
    pathlib.Path(path).write_text('\n'.join(L)+'\n')
