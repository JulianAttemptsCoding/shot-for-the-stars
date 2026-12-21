"""RV-first transit search: for each Gaia DR4 SB1 brown-dwarf-mass target with a TESS light curve, a fixed-period box
search over all phases (durations 1-5 h) at the Gaia period. Reports the best dip, its phase relative to the
Gaia-predicted companion-in-front conjunction, and the best dip within +-0.05 of the prediction, each as a robust SNR
(depth / MAD-based sigma of all box depths at that duration, so red noise is included)."""
import os, glob, warnings, numpy as np, pandas as pd
from wotan import flatten
warnings.filterwarnings('ignore')
LC = os.path.abspath('../../.moonshot-local/rvfirst_lc')
T = pd.read_csv('targets_dwarfs.csv').set_index('source_id')
def conj(r):
    e = 0 if np.isnan(r.eccentricity) else r.eccentricity; om = 90.0 if np.isnan(r.arg_periastron) else r.arg_periastron
    f = np.radians(90.0 - om); E = 2 * np.arctan(np.sqrt((1 - e) / (1 + e)) * np.tan(f / 2)); M = (E - e * np.sin(E)) % (2 * np.pi)
    return 2457936.875 + r.t_periastron + M / (2 * np.pi) * r.period
rows = []
for fn in glob.glob(f'{LC}/*.npz'):
    sid = int(os.path.basename(fn)[:-4]); z = np.load(fn)
    if len(z['t']) < 500 or sid not in T.index: continue
    r = T.loc[sid]; P = r.period; t = z['t'] + 2457000.0; f = z['f'].astype(float); s = z['s']
    F = np.concatenate([flatten(t[s == q], f[s == q], method='biweight', window_length=0.75, break_tolerance=0.3) for q in np.unique(s)])
    t = np.concatenate([t[s == q] for q in np.unique(s)]); ok = np.isfinite(F); t, F = t[ok], F[ok]
    mad = 1.4826 * np.median(np.abs(F - np.median(F))); keep = np.abs(F - np.median(F)) < 6 * mad; t, F = t[keep], F[keep]
    ph = ((t - conj(r)) / P) % 1                       # 0 = predicted companion-in-front conjunction
    nb = int(np.clip(P * 24 * 4, 50, 2000)); idx = (ph * nb).astype(int) % nb   # 15-min phase bins
    S = np.bincount(idx, F - 1, nb); N = np.bincount(idx, minlength=nb).astype(float)
    best = None; atpred = None
    for dur in (1, 2, 3.5, 5):
        w = max(1, int(round(dur * 4)))
        Sc = np.convolve(np.r_[S, S[:w]], np.ones(w), 'valid')[:nb]; Nc = np.convolve(np.r_[N, N[:w]], np.ones(w), 'valid')[:nb]
        dep = np.where(Nc > 3, -Sc / np.maximum(Nc, 1), np.nan)
        z_ = dep / (1.4826 * np.nanmedian(np.abs(dep - np.nanmedian(dep))))
        cen = ((np.arange(nb) + w / 2) / nb) % 1; dphi = (cen + 0.5) % 1 - 0.5
        k = np.nanargmax(z_)
        if best is None or z_[k] > best[0]: best = (z_[k], dphi[k], dep[k], dur, Nc[k])
        m = np.abs(dphi) < 0.05
        if m.any() and np.isfinite(z_[m]).any():
            j = np.nanargmax(np.where(m, z_, -np.inf))
            if atpred is None or z_[j] > atpred[0]: atpred = (z_[j], dphi[j], dep[j], dur)
    rows.append(dict(source_id=sid, G=r.phot_g_mean_mag, P=P, k1=r.k1, m2=r.m2, e=r.eccentricity, is_toi=r.is_toi, n=len(t), nsec=len(np.unique(s)),
                     best_snr=best[0], best_dphi=best[1], best_depth_ppm=best[2] * 1e6, best_dur=best[3], pred_snr=atpred[0] if atpred else np.nan,
                     pred_dphi=atpred[1] if atpred else np.nan, pred_depth_ppm=atpred[2] * 1e6 if atpred else np.nan, pred_dur=atpred[3] if atpred else np.nan))
d = pd.DataFrame(rows); d.to_csv('search_results.csv', index=False)
print('searched', len(d), '| TOI controls:', d.is_toi.sum())
pd.set_option('display.width', 230)
print(d[d.is_toi][['source_id', 'G', 'P', 'm2', 'best_snr', 'best_dphi', 'best_depth_ppm', 'pred_snr', 'pred_depth_ppm']].round(2).to_string(index=False))
c = d[(~d.is_toi) & ((d.pred_snr > 7) | (d.best_snr > 10))].sort_values('pred_snr', ascending=False)
print('candidates:', len(c)); print(c[['source_id', 'G', 'P', 'k1', 'm2', 'e', 'nsec', 'best_snr', 'best_dphi', 'best_depth_ppm', 'pred_snr', 'pred_dphi', 'pred_depth_ppm', 'pred_dur']].round(3).head(40).to_string(index=False))
