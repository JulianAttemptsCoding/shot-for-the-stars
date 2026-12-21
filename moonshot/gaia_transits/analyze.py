"""Test each Gaia DR4 transit candidate in its TESS light curve.

For every lc/<source_id>.npz: flatten (wotan biweight), then
 1. targeted BLS around the Gaia period times r in RATIOS (fine local grid, all sectors);
 2. a blind BLS on the longest contiguous ~60 d block (independent of Gaia);
 3. vetting at the best targeted period: odd/even depths, phase-0.5 secondary, TESS/Gaia depth ratio,
    and whether the Gaia reference epoch lands on the TESS transit (phase offset).
Writes data/results.csv and, with --plots, plots/<source_id>.png for detections.
Gaia times are BJD(TCB) - 2455197.5, so BTJD = t_gaia - 1802.5 (TCB-TDB < 0.001 d, ignored).
"""
import argparse, glob, os, warnings
import numpy as np, pandas as pd
from astropy.timeseries import BoxLeastSquares
from wotan import flatten
warnings.filterwarnings('ignore')

RATIOS = [1, 0.5, 2, 1 / 3, 3, 2 / 3, 1.5]
ap = argparse.ArgumentParser()
ap.add_argument('--plots', action='store_true')
ap.add_argument('--only', default='')
a = ap.parse_args()
g = pd.read_csv('data/xmatch.csv', dtype={'source_id': str}).set_index('source_id')
roles = pd.read_csv('data/fetch_roles.csv', dtype={'source_id': str}).set_index('source_id').role


def robust_std(x):
    return 1.4826 * np.nanmedian(np.abs(x - np.nanmedian(x)))


def box_depth(ph, f, half):
    """Mean depth (1 - flux) inside |phase| < half (phase in days around 0) and its error."""
    m = np.abs(ph) < half
    if m.sum() < 3:
        return np.nan, np.nan, int(m.sum())
    return 1 - np.mean(f[m]), robust_std(f) / np.sqrt(m.sum()), int(m.sum())


def phase_days(t, P, t0):
    return ((t - t0 + 0.5 * P) % P) - 0.5 * P


def local_bls(t, f, e, P0, dur0, frac=0.004):
    bls = BoxLeastSquares(t, f, e)
    base = t.max() - t.min()
    dP = P0 * P0 / base / 8  # oversampled period step
    n = int(min(4000, max(50, 2 * frac * P0 / dP)))
    periods = np.linspace(P0 * (1 - frac), P0 * (1 + frac), n)
    durs = np.unique(np.clip(np.array([0.5, 0.75, 1, 1.5, 2]) * dur0, 0.02, 0.4 * P0))
    r = bls.power(periods, durs, objective='snr')
    i = int(np.nanargmax(r.power))
    return periods[i], r.transit_time[i], r.duration[i], r.depth[i], r.power[i]


def blocks(t, gap=5.0, minlen=8.0):
    edges = np.r_[0, np.where(np.diff(t) > gap)[0] + 1, len(t)]
    return [slice(edges[k], edges[k + 1]) for k in range(len(edges) - 1)
            if t[edges[k + 1] - 1] - t[edges[k]] >= minlen]


def binned(t, f, e, dt=10 / 1440):
    k = np.floor((t - t[0]) / dt).astype(int)
    n = np.bincount(k)
    good = n > 0
    tb = (np.bincount(k, t) )[good] / n[good]
    fb = (np.bincount(k, f))[good] / n[good]
    eb = np.sqrt(np.bincount(k, e * e)[good]) / n[good]
    return tb, fb, eb


def stacked_bls(t, f, e, pmin=0.3, pmax=20.0):
    """Incoherently stacked BLS SNR periodogram over contiguous blocks; returns (P, SDE, power, periods)."""
    tb, fb, eb = binned(t, f, e)
    bl = blocks(tb)
    if not bl:
        return np.nan, np.nan, None, None
    L = min(80.0, max(tb[s][-1] - tb[s][0] for s in bl))
    pmax = min(pmax, L / 2)
    freqs = np.arange(1 / pmax, 1 / pmin, 0.25 / (3 * L))
    periods = 1 / freqs
    tot = np.zeros_like(freqs)
    for s in bl:
        r = BoxLeastSquares(tb[s], fb[s], eb[s]).power(periods, [0.03, 0.06, 0.1, 0.16, 0.25], objective='snr')
        p = np.nan_to_num(r.power)
        tot += p
    sde = (tot - np.median(tot)) / robust_std(tot)
    i = int(np.argmax(sde))
    return periods[i], sde[i], sde, periods


def ratio_label(x, maxn=4, tol=0.003):
    for den in range(1, maxn + 1):
        for num in range(1, maxn + 1):
            if abs(x - num / den) < tol * num / den:
                return f'{num}/{den}'
    return ''


rows = []
files = sorted(glob.glob('lc/*.npz'))
if a.only:
    files = [f for f in files if os.path.basename(f)[:-4] in a.only.split(',')]
os.makedirs('plots', exist_ok=True)
for fn in files:
    sid = os.path.basename(fn)[:-4]
    d = np.load(fn, allow_pickle=True)
    rec = dict(source_id=sid, role=roles.get(sid, '?'))
    if 'none' in d:
        rec['status'] = 'no-tess-lc'
        rows.append(rec); continue
    t, f, e = d['time'], d['flux'], d['flux_err']
    ok = np.isfinite(t) & np.isfinite(f) & np.isfinite(e) & (e > 0)
    t, f, e = t[ok], f[ok], e[ok]
    o = np.argsort(t); t, f, e = t[o], f[o], e[o]
    c = g.loc[sid]
    P_g, dur_g = float(c.transit_period), float(c.transit_duration)
    t0_g = float(c.transit_reference_time) - 1802.5
    depth_g = 1 - 10 ** (-0.4 * float(c.transit_depth) / 1000)
    win = max(0.5, 3 * dur_g)
    try:
        flat = flatten(t, f, method='biweight', window_length=win, break_tolerance=0.5)
    except Exception:
        rec['status'] = 'flatten-failed'; rows.append(rec); continue
    m = np.isfinite(flat)
    sd = robust_std(flat[m])
    m &= flat < 1 + 5 * sd  # clip upward outliers only
    t, flat, e = t[m], flat[m], e[m]
    t, flat, e = binned(t, flat, e)  # 10-min bins for all period searches
    rec.update(tic=str(d['tic']), author=str(d['author']), dist=float(d['dist']), npts=len(t),
               nsect=len(np.unique(d['sector'])), base=t.max() - t.min(), sigma=robust_std(flat),
               P_gaia=P_g, depth_gaia=depth_g, dur_gaia=dur_g, G=float(c.phot_g_mean_mag))
    best = None
    for r in RATIOS:
        P0 = P_g * r
        if P0 < 0.25 or P0 > 0.9 * rec['base'] + 1e-9:
            continue
        try:
            P, T0, D, dep, pw = local_bls(t, flat, e, P0, dur_g)
        except Exception:
            continue
        ph = phase_days(t, P, T0)
        dd, de, nin = box_depth(ph, flat, D / 2)
        snr = dd / de if de > 0 else np.nan
        rec[f'snr_r{r:.3f}'] = snr
        if best is None or snr > best[0] * 1.15:  # prefer simpler ratios unless clearly better
            best = (snr, r, P, T0, D, dd, nin)
    if best is None:
        rec['status'] = 'no-period-fit'; rows.append(rec); continue
    snr, r, P, T0, D, dd, nin = best
    ph = phase_days(t, P, T0)
    cyc = np.floor((t - T0) / P + 0.5).astype(int)
    od = box_depth(ph[cyc % 2 == 1], flat[cyc % 2 == 1], D / 2)
    ev = box_depth(ph[cyc % 2 == 0], flat[cyc % 2 == 0], D / 2)
    ph2 = phase_days(t, P, T0 + P / 2)
    sec = box_depth(ph2, flat, D / 2)
    # Gaia epoch consistency: where does the Gaia mid-time fall relative to the TESS ephemeris?
    n_g = np.round((t0_g - T0) / P)
    dt_g = (t0_g - (T0 + n_g * P))
    rec.update(status='ok', best_ratio=r, P_tess=P, T0_tess=T0, dur_tess=D, depth_tess=dd, n_in=nin, snr=snr,
               depth_odd=od[0], depth_even=ev[0],
               oe_sig=abs(od[0] - ev[0]) / np.hypot(od[1], ev[1]) if np.isfinite(od[1] * ev[1]) else np.nan,
               depth_sec=sec[0], sec_sig=sec[0] / sec[1] if sec[1] > 0 else np.nan,
               depth_ratio=dd / depth_g, gaia_epoch_offset_d=dt_g, gaia_epoch_offset_dur=dt_g / D)
    try:
        bP, bsde, sde, pers = stacked_bls(t, flat, e)
        rec.update(blind_P=bP, blind_sde=bsde)
        if np.isfinite(bP):
            Pb, T0b, Db, depb, _ = local_bls(t, flat, e, bP, 0.08, frac=0.003)
            phb = phase_days(t, Pb, T0b)
            ddb, deb, nb = box_depth(phb, flat, Db / 2)
            rec.update(blind_P_refined=Pb, blind_T0=T0b, blind_dur=Db, blind_depth=ddb,
                       blind_over_gaia=Pb / P_g, blind_ratio=ratio_label(Pb / P_g))
            # Gaia-period SDE from the same stacked periodogram (best within 0.3% of each ratio)
            zs = {}
            for r in RATIOS:
                w = np.abs(pers / (P_g * r) - 1) < 0.003
                if w.any():
                    zs[r] = float(np.max(sde[w]))
            if zs:
                rbest = max(zs, key=zs.get)
                rec.update(gaia_family_sde=zs[rbest], gaia_family_ratio=rbest)
    except Exception as ex:
        rec['blind_error'] = str(ex)[:80]
    rows.append(rec)
    if a.plots and snr >= 7:
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(2, 2, figsize=(10, 6))
        ax[0, 0].plot(t, flat, ',k'); ax[0, 0].set_title(f'Gaia DR4 {sid}  TIC {rec["tic"]}  {rec["author"]}', fontsize=8)
        for axx, (pp, lab) in zip([ax[0, 1], ax[1, 0], ax[1, 1]], [(ph, 'primary'), (ph2, 'phase 0.5'), (None, 'odd/even')]):
            if pp is not None:
                w = np.abs(pp) < 3 * D
                axx.plot(pp[w] * 24, flat[w], '.', ms=1, color='0.6')
                bins = np.linspace(-3 * D, 3 * D, 40)
                idx = np.digitize(pp[w], bins)
                bm = [np.median(flat[w][idx == k]) if (idx == k).sum() > 2 else np.nan for k in range(1, len(bins))]
                axx.plot((bins[:-1] + bins[1:]) / 2 * 24, bm, 'r-')
                axx.set_title(f'{lab}: P={P:.5f} d (Gaia x {r:.2f}) depth={dd*1e3:.2f} ppt SNR={snr:.1f}', fontsize=8)
            else:
                for par, col in [(1, 'b'), (0, 'm')]:
                    w = (np.abs(ph) < 3 * D) & (cyc % 2 == par)
                    axx.plot(ph[w] * 24, flat[w], '.', ms=1, color=col, alpha=0.4)
                axx.set_title(f'odd {od[0]*1e3:.2f} even {ev[0]*1e3:.2f} ppt ({rec["oe_sig"]:.1f} sig); sec {sec[0]*1e3:.2f} ppt', fontsize=8)
            axx.set_xlabel('hours from mid-transit')
        fig.tight_layout(); fig.savefig(f'plots/{sid}.png', dpi=80); plt.close(fig)

res = pd.DataFrame(rows)
out = 'data/results.csv' if not a.only else 'data/results_only.csv'
res.to_csv(out, index=False)
print(res.status.value_counts().to_dict())
if 'snr' in res:
    for role in ['control', 'target']:
        x = res[(res.role == role) & (res.status == 'ok')]
        print(role, 'n', len(x), 'snr>=7', int((x.snr >= 7).sum()), 'ratio1', int(((x.snr >= 7) & (x.best_ratio == 1)).sum()))
