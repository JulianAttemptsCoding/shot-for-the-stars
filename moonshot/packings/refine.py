"""Exact refinement of a found packing: sequential linear programs, then Newton steps on the contact equations with 50-digit
residuals, then rounding to 20 decimals with a radius that is safe for the rounded centres. Writes pck/<kind><N>.pck
usage: python refine.py [--min-gain 1e-9] [--out DIR] kind:N[,N..] | all"""
import sys, pathlib, numpy as np, mpmath as mp
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import boxes, run_batch
mp.mp.dps = 50
HERE = pathlib.Path(__file__).resolve().parent

def planes_mp(kind):
    if kind in boxes.POLY:
        k = boxes.POLY[kind]; ap = mp.cos(mp.pi/k)
        return [(mp.cos(-mp.pi/2+2*mp.pi*i/k), mp.sin(-mp.pi/2+2*mp.pi*i/k), ap) for i in range(k)]
    return [tuple(mp.mpf(repr(float(v))) for v in p) for p in boxes.box(kind)['planes']]

def slp(x, r, P, it=40):
    n = len(x); tr = 0.05*r; nx, ny, a = P.T
    for _ in range(it):
        d = x[:, None]-x[None]; q = np.hypot(d[..., 0], d[..., 1]); i, j = np.nonzero(np.triu(q < 2*r*1.25, 1)); q = q[i, j]; u = d[i, j]/q[:, None]; m = len(i)
        rr = np.repeat(np.arange(m), 5); cc = np.c_[2*i, 2*i+1, 2*j, 2*j+1, np.full(m, 2*n)].ravel(); vv = np.c_[-u, u, np.full(m, 2.)].ravel()
        w = a[None]-x@np.vstack([nx, ny]); I, E = np.nonzero(w < 1.8*r); k = len(I)
        r2 = np.repeat(np.arange(k), 3)+m; c2 = np.c_[2*I, 2*I+1, np.full(k, 2*n)].ravel(); v2 = np.c_[nx[E], ny[E], np.ones(k)].ravel()
        A = csr_matrix((np.r_[vv, v2], (np.r_[rr, r2], np.r_[cc, c2])), (m+k, 2*n+1)); b = np.r_[q, w[I, E]]; c = np.zeros(2*n+1); c[-1] = -1
        s = linprog(c, A_ub=A, b_ub=b, bounds=[(-tr, tr)]*(2*n)+[(0, None)], method='highs')
        if s.status: break
        y = x+s.x[:-1].reshape(-1, 2); rn = min(pd(y).min()/2, (a[None]-y@np.vstack([nx, ny])).min())
        if rn > r+1e-16: gain = rn-r; x, r = y, rn; tr = tr if gain > 1e-13 else tr/4
        else: tr /= 4
        if tr < 1e-13: break
    return x, r

def pd(x):
    i, j = np.triu_indices(len(x), 1); return np.hypot(*(x[i]-x[j]).T)

def newton(x, r, kind, tol=3e-11, steps=6):
    """min-norm Newton on all contacts closer than tol; residuals with 50 digits, linear algebra in double precision"""
    PM = planes_mp(kind); n = len(x); X = [[mp.mpf(float(a)), mp.mpf(float(b))] for a, b in x]; rm = mp.mpf(float(r))
    i, j = np.triu_indices(n, 1); d = np.hypot(*(x[i]-x[j]).T); m = d-2*r < tol; pr = list(zip(i[m], j[m]))
    P = np.array([[float(v) for v in p] for p in PM]); w = P[:, 2][None]-x@P[:, :2].T-r; wl = list(zip(*np.nonzero(w < tol)))
    for _ in range(steps):
        F, J = [], np.zeros((len(pr)+len(wl), 2*n+1))
        for t, (a, b) in enumerate(pr):
            dx, dy = X[a][0]-X[b][0], X[a][1]-X[b][1]; q = mp.sqrt(dx*dx+dy*dy); F.append(q-2*rm); ux, uy = float(dx/q), float(dy/q)
            J[t, [2*a, 2*a+1, 2*b, 2*b+1, 2*n]] = ux, uy, -ux, -uy, -2
        for t, (a, e) in enumerate(wl, len(pr)):
            F.append(PM[e][2]-PM[e][0]*X[a][0]-PM[e][1]*X[a][1]-rm); J[t, [2*a, 2*a+1, 2*n]] = -P[e, 0], -P[e, 1], -1
        big = max(abs(f) for f in F)
        if big < mp.mpf(10)**-35: break
        s = np.linalg.lstsq(J, -np.array([float(f/big) for f in F]), rcond=1e-9)[0]
        for a in range(n): X[a][0] += big*mp.mpf(s[2*a]); X[a][1] += big*mp.mpf(s[2*a+1])
        rm += big*mp.mpf(s[-1])
    return X, rm, len(pr)+len(wl), float(big)

def safe(X, kind, dec=20):
    """round the centres, then the largest radius that fits them, rounded down"""
    PM = planes_mp(kind); X = [[mp.nint(v*mp.mpf(10)**dec)/mp.mpf(10)**dec for v in p] for p in X]; n = len(X)
    q = min((X[a][0]-X[b][0])**2+(X[a][1]-X[b][1])**2 for a in range(n) for b in range(a))
    r = min(mp.sqrt(q)/2, min(p[2]-p[0]*x-p[1]*y for x, y in X for p in PM))
    return X, mp.floor(r*mp.mpf(10)**dec)/mp.mpf(10)**dec

def load(f):
    t = [l.split() for l in pathlib.Path(f).read_text().splitlines()]; r = float(t[0][0]); return np.array([[float(v) for v in q[:2]] for q in t[1:]]), r

def refine(kind, n, src=None):
    x, r = load(src or run_batch.BEST/kind/f'{kind}{n}.txt'); P = np.array(boxes.box(kind)['planes'])
    x = x*(1-1e-9); r = min(pd(x).min()/2, (P[:, 2][None]-x@P[:, :2].T).min()); x, r = slp(x, r, P)
    best = None
    for tol in (3e-11, 1e-9, 1e-12):
        X, rm, nc, res = newton(x, r, kind, tol); Y, rs = safe(X, kind)
        if best is None or rs > best[1]: best = (Y, rs, nc, res)
        if res < 1e-25: break
    Y, rs = safe([[mp.mpf(float(a)), mp.mpf(float(b))] for a, b in x], kind)
    return best if best[1] >= rs else (Y, rs, -1, 0.)

def main():
    v = sys.argv[1:]; mg = 1e-9; out = HERE/'pck'
    if '--min-gain' in v: i = v.index('--min-gain'); mg = float(v[i+1]); v = v[:i]+v[i+2:]
    if '--out' in v: i = v.index('--out'); out = pathlib.Path(v[i+1]); v = v[:i]+v[i+2:]
    if v == ['all']: v = [f'{d.name}:{",".join(sorted((f.stem[len(d.name):] for f in d.glob("*.txt")), key=int))}' for d in sorted(run_batch.BEST.iterdir())]
    out.mkdir(exist_ok=True)
    for s in v:
        kind, ns = s.split(':'); T = boxes.table(kind)
        for n in map(int, ns.split(',')):
            old = mp.mpf(T[n]) if n in T else mp.mpf(0); f = out/f'{kind}{n}.pck'
            if run_batch.best_r(kind, n) < float(old)*(1+mg/2): continue
            if f.exists() and f.stat().st_mtime > (run_batch.BEST/kind/f'{kind}{n}.txt').stat().st_mtime: continue
            X, r, nc, res = refine(kind, n); g = float(r/old-1) if old else 0
            if old and g <= mg: continue
            f.write_text('\n'.join([mp.nstr(r, 20, strip_zeros=False), 'NAME']+[f'{mp.nstr(a, 22, min_fixed=-30, max_fixed=30):>28s} {mp.nstr(b, 22, min_fixed=-30, max_fixed=30):>28s}' for a, b in X])+'\n')
            print(f'{kind}{n} r {mp.nstr(r, 18)} listed {mp.nstr(old, 13)} gain {g:.3e} contacts {nc} residual {res:.0e}', flush=True)
if __name__ == '__main__': main()
