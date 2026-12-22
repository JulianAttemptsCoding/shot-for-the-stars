"""Per-event robustness check of a dip at a Gaia-predicted conjunction. For each event with coverage: box depth vs local
out-of-box median. Reports the weighted mean, the leave-largest-out mean and the fraction of events > 0.
usage: event_check.py targets.csv cache_dir sid1,sid2,... [--phase 0|0.5]"""
import sys, os, numpy as np, pandas as pd
T = pd.read_csv(sys.argv[1]).set_index('source_id'); C = sys.argv[2]; ph0 = float(sys.argv[sys.argv.index('--phase') + 1]) if '--phase' in sys.argv else 0.0
for sid in map(int, sys.argv[3].split(',')):
    r = T.loc[sid]; P = r.period; e = 0 if np.isnan(r.eccentricity) else r.eccentricity; om = 90.0 if np.isnan(r.arg_periastron) else r.arg_periastron
    f = np.radians(90 - om); E = 2 * np.arctan(np.sqrt((1 - e) / (1 + e)) * np.tan(f / 2)); M = (E - e * np.sin(E)) % (2 * np.pi)
    Tc = 2457936.875 + r.t_periastron + M / (2 * np.pi) * P + ph0 * P
    R = r.radius_flame if np.isfinite(r.radius_flame) else 1.0; M1 = r.mass_flame if np.isfinite(r.mass_flame) else 1.0
    m2 = r.m2 / 1047.6 if 'm2' in r and np.isfinite(r.m2) else (r.m2min if 'm2min' in r else 0.05)
    w = P / np.pi / (215.03 * ((M1 + m2) * (P / 365.25) ** 2) ** (1 / 3) / R)
    fn = f'{C}/{sid}.npy'
    if not os.path.exists(fn): print(sid, 'no cache'); continue
    t, F = np.load(fn); ok = np.isfinite(F); t, F = t[ok] + 2457000, F[ok]
    ev = np.round((t - Tc) / P); out = []
    for j in np.unique(ev):
        m = ev == j; x = t[m] - (Tc + j * P); ff = F[m]; i = np.abs(x) < w / 2; o = (np.abs(x) > w) & (np.abs(x) < 4 * w)
        if i.sum() > 10 and o.sum() > 30: out.append((1e6 * (np.median(ff[o]) - np.mean(ff[i])), 1e6 * np.std(ff[o]) / np.sqrt(i.sum())))
    if len(out) < 2: print(sid, 'events', len(out)); continue
    d = np.array(out); wt = 1 / d[:, 1] ** 2; k = np.argmax(d[:, 0])
    mean = np.sum(d[:, 0] * wt) / wt.sum(); err = wt.sum() ** -0.5; loo = np.sum(np.delete(d[:, 0] * wt, k)) / np.delete(wt, k).sum(); looe = np.delete(wt, k).sum() ** -0.5
    print(f'{sid}: P {P:.4f} T14 {w * 24:.1f} h | events {len(d)} | mean {mean:.0f} +- {err:.0f} ppm | leave-largest-out {loo:.0f} +- {looe:.0f} | events > 0: {np.mean(d[:, 0] > 0):.0%} | largest {d[k, 0]:.0f}')
