"""Second, separately written version of the tidal phase test in VERDICT.md (24 Dec 2026): own detrending and own noise estimate.
Per half-sector a cubic is projected out of the PDCSAP flux and of the harmonics; the noise is the scatter of the fitted amplitudes at 60 nearby frequencies,
so slow stellar variability counts as noise. A tidal signal is -A cos(4 pi (t - tc) / P), so its angle is 180 degrees.
usage: lead_check_phase.py res_targets.csv res_controls.csv lc_dir [star_table.csv]
With star_table.csv: only the paper's stars, at any sensitivity, written to lead_check_phase.csv.      (the res files supply period, tc, sens and m2sini only)"""
import sys, os, re, collections, numpy as np, pandas as pd
C = ['source_id', 'period', 'tc', 'sens', 'm2sini']; A = pd.concat([pd.read_csv(f, usecols=C).assign(src=k) for k, f in zip('tc', sys.argv[1:3])]); ONLY = len(sys.argv) > 4
A = A[(A.period < 2) & ((A.sens >= 30) | ONLY)].drop_duplicates('source_id')
if ONLY: A = A[A.source_id.isin(pd.read_csv(sys.argv[4]).source_id)]
A['grp'] = np.where((A.m2sini >= 13) & (A.m2sini < 80) & (A.src == 't'), '13-80 (paper)', np.where(A.m2sini > 300, '> 300 (control)', np.where((A.m2sini >= 150), '150-300', np.where(A.m2sini >= 80, '80-150', 'other')))); A = A[A.grp != 'other']
F = collections.defaultdict(list); [F[int(m[1])].append(m[0]) for m in (re.fullmatch(r'(\d+)_(\d+)\.npz', e.name) for e in os.scandir(sys.argv[3])) if m]; rng = np.random.default_rng(5)
def segments(s):
    out = []
    for f in F[s]:
        z = np.load(os.path.join(sys.argv[3], f)); t, y = z['t'], z['b'][:, 1].astype(float); k = np.isfinite(t) & np.isfinite(y); t, y = t[k], y[k]
        if len(t) < 100: continue
        y = y / np.median(y) - 1; cut = np.r_[0, np.where(np.diff(t) > .75)[0] + 1, len(t)]
        for a, b in zip(cut[:-1], cut[1:]):
            if b - a < 60: continue
            u, v = t[a:b], y[a:b]; x = (u - u.mean()) / (np.ptp(u) / 2); B = np.linalg.qr(np.vander(x, 4))[0]
            for _ in range(3): r = v - B @ (B.T @ v); m = np.abs(r - np.median(r)) < 5 * 1.4826 * np.median(np.abs(r - np.median(r))); u, v, x = u[m], v[m], x[m]; B = np.linalg.qr(np.vander(x, 4))[0]
            out.append((u, v - B @ (B.T @ v), B))
    return out
def fit(S, f, t0):                                      # amplitudes of cos and sin at frequency f, baseline projected out
    H, Y = [], []
    for u, v, B in S: h = np.c_[np.cos(2 * np.pi * f * (u - t0)), np.sin(2 * np.pi * f * (u - t0))]; H.append(h - B @ (B.T @ h)); Y.append(v)
    return np.linalg.lstsq(np.vstack(H), np.concatenate(Y), rcond=None)[0]
rows = []
for g in A.itertuples():
    S = segments(g.source_id)
    if not S: continue
    t0 = g.tc - 2457000; f0 = 2 / g.period; off = rng.uniform(.04, .45, 60) * rng.choice([-1, 1], 60); n = np.array([fit(S, f0 + o, t0) for o in off if f0 + o > .25]); sd = np.sqrt(np.median((n ** 2).sum(1)) / (2 * np.log(2)))
    for lab, pf in (('true', 1.), ('wrong 1.0371', 1.0371), ('wrong 0.9643', .9643), ('wrong 1.0813', 1.0813)): a, b = fit(S, f0 / pf, t0); snr = np.hypot(a, b) / sd; rows.append((g.source_id, g.grp, lab, snr, abs(np.degrees(np.arctan2(b, a)) % 360 - 180)))
R = pd.DataFrame(rows, columns='source_id grp trial snr dang'.split()); R['ok'] = (R.snr > 4) & (R.dang < 45); R['any'] = R.snr > 4
if ONLY: R.to_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'lead_check_phase.csv'), index=False, float_format='%.4g')
P = R.groupby(['grp', 'trial']).agg(stars=('ok', 'size'), any_signal=('any', 'sum'), right_phase=('ok', 'sum')); print(P.to_string())
r0 = pd.concat([pd.read_csv(f, usecols=['source_id', 'real']) for f in sys.argv[1:3]]).drop_duplicates('source_id').set_index('source_id').real; q = R[R.trial == 'true'].set_index('source_id'); j = q.join(r0); print('same answer as the first program:', int((j.ok == j.real).sum()), 'of', len(j), '| paper stars confirmed here:', sorted(j[(j.grp == '13-80 (paper)') & j.ok].index.tolist()))
