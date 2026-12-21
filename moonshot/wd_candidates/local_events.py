"""Per-event box depth with a local linear baseline, at a given phase, vs the same at random phases (null).
usage: local_events.py lc.npy T0 P T14_h phase sectors:exptime,..."""
import sys, numpy as np
t, f, sec, exp = np.load(sys.argv[1]); T0, P, T14, ph0 = float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]) / 24, float(sys.argv[5])
use = [tuple(map(int, x.split(':'))) for x in sys.argv[6].split(',')]
m = np.zeros_like(t, bool)
for s, e in use: m |= (sec == s) & (exp == e)
t, f = t[m], f[m]; t = t + 2457000.0 if t.max() < 2.4e6 else t
def events(phase):
    out = []
    for n in range(int(np.floor((t.min() - T0) / P)) - 1, int(np.ceil((t.max() - T0) / P)) + 1):
        tc = T0 + (n + phase) * P; dx = t - tc
        i = np.abs(dx) < T14 / 2 * 0.8; o = (np.abs(dx) > T14 / 2 + 0.05) & (np.abs(dx) < T14 / 2 + 0.45)
        if i.sum() < 10 or (o & (dx < 0)).sum() < 10 or (o & (dx > 0)).sum() < 10: continue
        c = np.polyfit(dx[o], f[o], 1); r = f[o] - np.polyval(c, dx[o])
        out.append((1e6 * (np.polyval(c, 0) - np.mean(f[i])), 1e6 * np.std(r) / np.sqrt(i.sum())))
    return np.array(out)
def summary(ev):
    d, e = ev[:, 0], ev[:, 1]; w = 1 / e**2; mu = np.sum(w * d) / np.sum(w)
    return mu, np.median(d), 1.2533 * 1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(len(d)), len(d)
ev = events(ph0); mu, med, emed, n = summary(ev)
rng = np.random.default_rng(5); null = []
for p in rng.uniform(0.1, 0.9, 300):
    if abs(p - ph0) < 0.03 or abs(p) < 0.03: continue
    e_ = events(p)
    if len(e_) >= max(3, n - 2): null.append(np.median(e_[:, 0]))
null = np.array(null)
print(f'phase {ph0}: {n} events, weighted mean {mu:+.0f} ppm, median {med:+.0f} ± {emed:.0f} ppm (positive = dip)')
print('  per event:', np.round(ev[:, 0]).astype(int).tolist())
print(f'  null (median over events at {len(null)} random phases): mean {null.mean():+.0f}, sd {null.std():.0f} -> z {(med - null.mean())/null.std():+.1f}')
