"""Own linear ephemeris (T0, P with errors) for the shallow dip of each system, from the cached light curves (data only, no project code).
Method: every event window is given a local linear baseline fitted outside the dip; the summed profile likelihood of a fixed-duration box
(smoothed by the exposure time) is mapped in (T0, P); errors from 400 bootstrap resamplings of the EVENTS (so event-to-event scatter counts).
Output: rv_ephem.csv with T0 at the cycle nearest the mean Gaia RV epoch, its error there, and the comparison with the ephemeris used in the note."""
import numpy as np, pandas as pd, pathlib
from rv_data import SYS, load
R = pathlib.Path(__file__).resolve().parents[3]; L = R / '.moonshot-local/single'
LC = {'Kepler-1541': ('k1541_lc.npy', 2454833., 1.866), 'TOI-5761': ('toi5761_lc.npy', 0., 3.6), 'TOI-5307': ('toi5307_lc.npy', 2457000., 1.53), 'TOI-6493': ('toi6493_lc.npy', 2457000., 1.49),
      'CTOI-290048573': ('ctoi290048573_lc.npy', 2457000., 0.53), 'TIC-238067278': ('tic238067278_lc.npy', 2457000., 2.9)}
rng = np.random.default_rng(1); out = []
for k, (fn, off, dur) in LC.items():
    a = np.load(L / fn); a = a[np.isfinite(a).all(1)]; a = a[np.argsort(a[:, 0])]; t, f = a[:, 0] + off, a[:, 1]; P0, T0 = SYS[k][1], SYS[k][2]
    D = dur / 24; tref = load(k).bjd.mean(); n0 = round((t.mean() - T0) / P0); Tm = T0 + n0 * P0   # epoch at the photometric centre
    sh = np.arange(-0.20, 0.2001, 0.004) if k != 'CTOI-290048573' else np.arange(-0.06, 0.0601, 0.001)   # shifts tested (d)
    if k == 'TOI-5307' or k == 'TOI-6493': sh = np.arange(-0.12, 0.1201, 0.002)
    N = np.arange(np.floor((t[0] - Tm) / P0), np.ceil((t[-1] - Tm) / P0) + 1); ev = []
    for n in N:
        c = Tm + n * P0; m = np.abs(t - c) < 1.5 * D + 0.12 + abs(sh[0]); x, y = t[m] - c, f[m]
        if m.sum() < 12: continue
        core = np.abs(x) < D / 2; dt = np.median(np.diff(x))      # cadence of THIS event (sectors have 30 min, 10 min, 200 s or 2 min)
        if core.sum() < max(1, 0.6 * D / dt) or ((x < -0.6 * D).sum() < 3) or ((x > 0.6 * D).sum() < 3): continue
        prof = np.empty((len(sh), 2))
        for j, s in enumerate(sh):    # linear baseline + depth*box: store the depth estimate and its weight at every shift
            b = np.clip((D / 2 + dt / 2 - np.abs(x - s)) / dt, 0, 1); A = np.c_[np.ones_like(x), x, -b]
            G_ = A.T @ A
            if b.sum() < 0.5 or b.sum() > len(x) - 4 or np.linalg.cond(G_ / np.sqrt(np.outer(np.diag(G_), np.diag(G_)))) > 1e8: prof[j] = 0, 0; continue
            iv = np.linalg.inv(G_); q = iv @ (A.T @ y); r = y - A @ q; prof[j] = q[2], 1 / iv[2, 2]
        sig = 1.4826 * np.median(np.abs(np.diff(y))) / np.sqrt(2); ev.append((n, prof, sig, r.std()))
    ev = [e for e in ev if e[3] < 4 * np.median([x[3] for x in ev])]; n = np.array([e[0] for e in ev]); d = np.array([e[1][:, 0] for e in ev]); w = np.array([e[1][:, 1] / e[2] ** 2 for e in ev])
    span = (n.max() - n.min()) * P0; dP = np.linspace(-1, 1, 121) * 0.12 * P0 / span * (2.5 if k != 'CTOI-290048573' else 1.0); dT = sh[(np.abs(sh) <= 0.06)]
    def lnL(idx):   # ln L gain of a common depth: (sum w d)^2 / (2 sum w), on the (dT, dP) grid
        G = np.empty((len(dT), len(dP)))
        for i, a_ in enumerate(dT):
            s = a_ + n[idx][None, :] * dP[:, None]; j = np.clip(np.rint((s - sh[0]) / (sh[1] - sh[0])).astype(int), 0, len(sh) - 1); bad = np.abs(s) > sh[-1] + 1e-9
            ww = np.where(bad, 0, w[idx][np.arange(len(idx))[None, :], j]); dd = d[idx][np.arange(len(idx))[None, :], j]
            G[i] = np.sum(ww * dd, 1).clip(0) ** 2 / np.maximum(np.sum(ww, 1), 1e-9) / 2
        return G
    def best(idx):
        G = lnL(idx); p = np.exp((G - G.max()) / 4.0); p /= p.sum(); return (p.sum(1) @ dT, p.sum(0) @ dP)   # tempered mean (red noise ~2x white), avoids grid snapping
    b0 = best(np.arange(len(n))); B = np.array([best(rng.integers(0, len(n), len(n))) for _ in range(400)])
    nr = round((tref - (Tm + b0[0])) / (P0 + b0[1])); Tr = Tm + b0[0] + nr * (P0 + b0[1]); eTr = np.std(B[:, 0] + nr * B[:, 1]); note = T0 + round((tref - T0) / P0) * P0
    out.append(dict(system=k, events=len(n), P=P0 + b0[1], eP=B[:, 1].std(), T0_phot=Tm + b0[0], eT0=B[:, 0].std(), cycles_to_RV=nr, T_dip_at_RV_epoch=Tr, e_T=eTr, e_phase=eTr / P0, note_minus_own_d=note - Tr, note_minus_own_phase=(note - Tr) / P0))
    print({a: (round(b, 7) if isinstance(b, float) else b) for a, b in out[-1].items()}, flush=True)
pd.DataFrame(out).to_csv('rv_ephem.csv', index=False)
