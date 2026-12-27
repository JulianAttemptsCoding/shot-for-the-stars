"""Improve a published configuration by sequential linear programming."""
import argparse
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
import zipfile

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from scipy.spatial import ConvexHull


def load(folder):
    with zipfile.ZipFile(folder / "sources.zip") as z:
        return {(r["variant"], r["n"]): r for name in z.namelist()
                if "/data/canonical/" in name and name.endswith(".json")
                for r in [json.loads(z.read(name))]}


@lru_cache(3)
def triples(n):
    return np.fromiter((i for t in combinations(range(n), 3) for i in t),
                       dtype=np.int32).reshape(-1, 3).T.copy()


def dets(p):
    a, b, c = triples(len(p))
    x, y = p.T
    return (x[b]-x[a])*(y[c]-y[a]) - (x[c]-x[a])*(y[b]-y[a])


def frame(p, kind):
    # Normalizer for twice-area, and its derivative.
    g = np.zeros_like(p)
    if kind == "convex":
        hull = ConvexHull(p)
        h = hull.vertices
        u = p[np.roll(h, -1)] - p[np.roll(h, 1)]
        g[h] = u[:, ::-1] * [1, -1]
        return 2*hull.volume, g
    return {"square": 2., "triangle": 1., "circle": 2*np.pi}[kind], g


def score(p, kind):
    return np.min(abs(dets(p))) / frame(p, kind)[0]


def step(p, kind, radius, area):
    # Linearize the signed determinants in the current orientation.
    # The extra variable is the change in the smallest determinant.
    n = len(p)
    low = np.min(abs(area))
    scale, grad = frame(p, kind)
    keep = abs(area) <= low + 5*radius*np.ptp(p, axis=0).max() + 8*radius**2
    ids = triples(n)[:, keep].T
    edges = p[ids[:, [1, 2, 0]]] - p[ids[:, [2, 0, 1]]]
    vals = edges[:, :, ::-1] * [-1, 1] * np.sign(area[keep])[:, None, None]
    m = len(ids)
    rows = np.repeat(np.arange(m), 7)
    cols = np.column_stack(((2*ids[:, :, None]+np.arange(2)).reshape(m, 6),
                            np.full(m, 2*n))).ravel()
    data = np.column_stack((vals.reshape(m, 6), np.ones(m))).ravel()
    A = coo_matrix((data, (rows, cols)), shape=(m, 2*n+1)).tocsr()
    b = abs(area[keep])-low
    bounds = np.tile([-radius, radius], (2*n+1, 1))
    bounds[-1] = [-np.inf, np.inf]
    if kind in ("square", "triangle"):
        bounds[:-1, 0] = np.maximum(-radius, -p.ravel())
        bounds[:-1, 1] = np.minimum(radius, 1-p.ravel())
    if kind in ("circle", "triangle"):
        from scipy.sparse import vstack
        normal = 2*p if kind == "circle" else np.ones_like(p)
        room = 1 - (np.sum(p*p, axis=1) if kind == "circle" else p.sum(axis=1))
        sides = coo_matrix((normal.ravel(), (np.repeat(np.arange(n), 2),
                                              np.arange(2*n))), shape=(n, 2*n+1))
        A = vstack([A, sides], format="csr")
        b = np.r_[b, room]
    obj = np.r_[grad.ravel()*(low/scale), -1.]
    result = linprog(obj, A_ub=A, b_ub=b, bounds=bounds, method="highs-ds",
                     options={"primal_feasibility_tolerance": 1e-10,
                              "dual_feasibility_tolerance": 1e-10})
    if not result.success:
        raise RuntimeError(result.message)
    q = p + result.x[:-1].reshape(n, 2)
    if kind == "circle":
        q /= np.maximum(1., np.linalg.norm(q, axis=1))[:, None]
    if kind == "triangle":
        q = np.maximum(q, 0.)
        q /= np.maximum(1., q.sum(axis=1))[:, None]
    if kind == "square":
        q = q.clip(0., 1.)
    return q, -result.fun / scale


def improve(p, kind, stop, iterations):
    radius = 0.00035
    best = score(p, kind)
    area = dets(p)
    for _ in range(iterations):
        if stop() or radius < 2e-9:
            break
        q, predicted = step(p, kind, radius, area)
        raw = dets(q)
        value = np.min(abs(raw)) / frame(q, kind)[0]
        gain = value - best
        if gain > 0:
            p, best, area = q, value, raw
        if gain < 0.2*predicted or gain <= 0:
            radius *= 0.35
        elif gain > 0.8*predicted:
            radius = min(radius*1.4, 0.001)
    return p, float(best)


def control():
    for kind, exact in [("square", 0.5), ("triangle", 1.), ("convex", 1.)]:
        p = np.array([[0., 0.], [1., 0.], [0., 1.]])
        assert abs(score(p, kind)-exact) < 1e-12
    p = np.array([[0., 0.], [1., 0.], [0., .998]])
    assert abs(improve(p, "square", lambda: False, 8)[1]-.5) < 1e-10
    p = np.array([[1., 0.], [-.5, np.sqrt(.75)], [-.5, -np.sqrt(.75)]])
    assert abs(score(p, "circle")-3*np.sqrt(3)/(4*np.pi)) < 1e-12
    assert score(p[[0, 0, 2]], "circle") == 0.
    print("controls passed", flush=True)


def insertions(p, kind, seed):
    """Keep separated points with good clearance from all lines through pairs."""
    rng = np.random.default_rng(seed)
    u = rng.random((32000, 2))
    if kind == "circle":
        a = 2*np.pi*u[:, 0]
        u = np.column_stack((np.cos(a), np.sin(a))) * np.sqrt(u[:, 1:])
        u[:6000] /= np.linalg.norm(u[:6000], axis=1)[:, None]
    elif kind == "triangle":
        mask = u.sum(axis=1) > 1
        u[mask] = 1-u[mask]
        u[:2000, 0] = u[2000:4000, 1] = 0
        u[4000:6000, 0] = 1-u[4000:6000, 1]
    elif kind == "square":
        for side in range(4):
            u[1500*side:1500*(side+1), side%2] = side//2
    else:
        u = p.min(axis=0) + u*np.ptp(p, axis=0)
        hull = ConvexHull(p).equations
        u = u[np.all(u @ hull[:, :2].T + hull[:, 2] < .01, axis=1)]
    i, j = np.triu_indices(len(p), 1)
    x, y = p.T
    lines = np.column_stack((y[i]-y[j], x[j]-x[i], x[i]*y[j]-y[i]*x[j]))
    rng.shuffle(lines)
    samples = np.column_stack((u, np.ones(len(u))))
    clearance = np.full(len(u), np.inf)
    for k in range(0, len(lines), 96):
        d = abs(samples @ lines[k:k+96].T).min(axis=1)
        clearance = np.minimum(clearance, d)
        if len(samples) > 2000:
            ids = np.argpartition(clearance, len(samples)//4)[len(samples)//4:]
            samples, clearance = samples[ids], clearance[ids]
    chosen = []
    for idx in np.argsort(-clearance):
        z = samples[idx, :2]
        if all(np.linalg.norm(z-v) > .025 for v in chosen):
            chosen.append(z)
            if len(chosen) == 6:
                break
    return chosen


def seeds(db):
    # A subset is a lower bound, not a research result. Track it separately.
    for kind, src, n in [("convex", "circle", 96), ("convex", "circle", 93)]:
        yield kind, src, n, -1
    # First try one deletion per promising source before exploring alternatives.
    extras = []
    for src, n in [("circle", 93), ("circle", 96), ("triangle", 91),
                   ("triangle", 75), ("circle", 99), ("square", 60),
                   ("triangle", 89), ("square", 64), ("convex", 60)]:
        p = np.array(db[src, n]["points"], float)
        a = abs(dets(p))
        touched = np.bincount(triples(n)[:, a < a.min()*1.00001].ravel(), minlength=n)
        order = list(np.argsort(-touched, kind="stable"))
        yield src, src, n, int(order[0])
        extras.extend((src, src, n, int(i)) for i in order[1:8])
        if src == "circle":
            cuts = sorted(ConvexHull(p).vertices,
                          key=lambda i: ConvexHull(np.delete(p, i, axis=0)).volume)
            yield "convex", src, n, int(cuts[0])
            extras.extend(("convex", src, n, int(i)) for i in cuts[1:6])
    adds = [("square", 64), ("triangle", 91), ("circle", 96), ("circle", 77),
            ("triangle", 58), ("circle", 87), ("triangle", 72), ("convex", 77)]
    for src, n in adds:
        yield src, src, n, -2
    yield from extras
    for j in range(3, 8):
        for src, n in adds:
            yield src, src, n, -j
    for n in range(100, 57, -1):
        for src in ("square", "triangle", "circle"):
            p = np.array(db[src, n]["points"], float)
            if score(p, "convex") > .99*float(db["convex", n]["value"]["decimal"]):
                yield "convex", src, n, -1


def run(folder, limit, iterations):
    db = load(folder)
    stop = lambda: (folder/"STOP").exists() or Path(".moonshot-local/team/STOP").exists()
    out = folder/"trials"
    out.mkdir(exist_ok=True)
    seen = set()
    extra = {}
    for kind, src, n, remove in seeds(db):
        key = f"{kind}_{src}_{n}_{remove}"
        if key in seen:
            continue
        seen.add(key)
        if stop() or len(seen) > limit:
            break
        path = out/(key+".json")
        if path.exists():
            continue
        p = np.array(db[src, n]["points"], float)
        if remove >= 0:
            p = np.delete(p, remove, axis=0)
        elif remove < -1:
            if (src, n) not in extra:
                extra[src, n] = insertions(p, src, n)
            p = np.vstack([p, extra[src, n][-remove-2]])
        base = float(db[kind, len(p)]["value"]["decimal"])
        start = float(score(p, kind))
        q, end = improve(p, kind, stop, iterations)
        if stop():
            break
        record = dict(kind=kind, src=src, n=n, remove=remove, base=base,
                      start=start, value=end, points=q.tolist(),
                      added=p[-1].tolist() if remove < -1 else None)
        path.with_suffix(".tmp").write_text(json.dumps(record))
        path.with_suffix(".tmp").replace(path)
        print(key, f"vs listed {100*(end/base-1):+.6f}% vs input {100*(end/start-1):+.6f}%", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    ap.add_argument("--limit", type=int, default=200)
    ap.add_argument("--iterations", type=int, default=50)
    args = ap.parse_args()
    control()
    if args.limit:
        run(args.folder, args.limit, args.iterations)
