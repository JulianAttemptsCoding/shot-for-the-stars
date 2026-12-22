"""RV-first search for occulted white dwarfs. For Gaia DR4 SB1 orbits with a dark-companion mass function
(m2 min 0.45-1.4 Msun, e < 0.05, P 1-8 d, FGK dwarfs), measure box dips in TESS within +-0.06 in phase of the two
Gaia-predicted conjunctions: 'front' (companion in front, f + w = 90 deg) and 'behind' (f + w = 270 deg).
- Main-sequence companion: deep dip at FRONT (its eclipse by... it blocks the primary), usually a weaker one behind.
- White dwarf: shallow dip at BEHIND (the WD is occulted); nothing at FRONT, where the WD transit is tiny and
  self-lensing partly cancels it.
SNR is calibrated empirically: the same window statistic at 60 random phase centres (same star)."""
import os, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
C = os.path.abspath(os.environ.get('CACHE', '../../.moonshot-local/wdrv_tess'))
T = pd.read_csv(os.environ.get('TARGETS', 'targets_sel.csv')).set_index('source_id')
rng = np.random.default_rng(5)
def conj(r, nu_target):
    e = 0.0 if np.isnan(r.eccentricity) else r.eccentricity; om = 90.0 if np.isnan(r.arg_periastron) else r.arg_periastron
    f = np.radians(nu_target - om); E = 2 * np.arctan(np.sqrt((1 - e) / (1 + e)) * np.tan(f / 2)); M = (E - e * np.sin(E)) % (2 * np.pi)
    return 2457936.875 + r.t_periastron + M / (2 * np.pi) * r.period
INJ = float(os.environ.get('INJECT', 0)); rows = []
LIM = int(os.environ.get('LIMIT', 10**9))   # LIMIT: stop after this many stars (fixed subset for tests)
for sid, r in T.iterrows():
    if len(rows) >= LIM: break
    fn = f'{C}/{sid}.npy'
    if not os.path.exists(fn): continue
    t, F = np.load(fn)
    if t.size < 500: continue
    ok = np.isfinite(F); t, F = t[ok] + 2457000.0, F[ok]
    mad = 1.4826 * np.median(np.abs(F - np.median(F))); keep = (F - np.median(F)) < 5 * mad; t, F = t[keep], F[keep]   # clip brightenings only: clipping dips deletes deep eclipses
    P = r.period; R = r.radius_flame if np.isfinite(r.radius_flame) else 1.0; M1 = r.mass_flame if np.isfinite(r.mass_flame) else 1.0
    a_rs = 215.03 * ((M1 + r.m2min) * (P / 365.25) ** 2) ** (1 / 3) / R; w = max(1 / (np.pi * a_rs), 0.01)     # T14/P, b = 0
    Tf = conj(r, 90.0); ph = ((t - Tf) / P) % 1
    if INJ: xb = ((t - conj(r, float(os.environ.get('INJPHASE', 270)))) / P + 0.5) % 1 - 0.5; F = F - INJ * 1e-6 * (np.abs(xb) < w / 2)   # injected WD occultation (after detrending)
    nb = 400; idx = (ph * nb).astype(int) % nb; S = np.bincount(idx, F - 1, nb); N = np.bincount(idx, minlength=nb).astype(float)
    k = max(1, int(round(w * nb))); Sc = np.convolve(np.r_[S, S[:k]], np.ones(k), 'valid')[:nb]; Nc = np.convolve(np.r_[N, N[:k]], np.ones(k), 'valid')[:nb]
    dep = np.where(Nc > 5, -Sc / np.maximum(Nc, 1), np.nan); cen = ((np.arange(nb) + k / 2) / nb) % 1
    def win(c0, half=0.06):
        dd = np.abs((cen - c0 + 0.5) % 1 - 0.5) < half
        return np.nanmax(np.where(dd, dep, -np.inf)) if np.isfinite(dep[dd]).any() else np.nan
    Tb_phase = ((conj(r, 270.0) - Tf) / P) % 1
    d_front, d_behind = win(0.0), win(Tb_phase)
    null = np.array([win(c) for c in rng.uniform(0, 1, 60) if min(abs((c - 0 + .5) % 1 - .5), abs((c - Tb_phase + .5) % 1 - .5)) > 0.12])
    mu, sd = np.nanmedian(null), 1.4826 * np.nanmedian(np.abs(null - np.nanmedian(null)))
    kbest = np.nanargmax(dep)
    def events(c0):
        """deepest box within +-0.06 of c0, then per-event depth vs local baseline: mean and z without the largest event"""
        dd = np.abs((cen - c0 + 0.5) % 1 - 0.5) < 0.06
        if not np.isfinite(dep[dd]).any(): return np.nan, np.nan, 0
        y = (t - Tf) / P - cen[np.nanargmax(np.where(dd, dep, -np.inf))]; ev = np.round(y).astype(int); x = np.abs(y - ev); ev -= ev.min(); de = []
        near = x < 3 * w; y1, e1, x1 = F[near], ev[near], x[near]
        for q in np.unique(e1):
            m = e1 == q; i_ = m & (x1 < w / 2); o_ = m & (x1 > w * 0.75)
            if i_.sum() > 5 and o_.sum() > 10: de.append(1e6 * (np.median(y1[o_]) - np.mean(y1[i_])))
        if len(de) < 4: return np.nan, np.nan, len(de)
        de = np.sort(de)[:-1]; return de.mean(), de.mean() / (de.std(ddof=1) / np.sqrt(len(de))), len(de) + 1
    loo, loo_z, nev = events(Tb_phase); floo, floo_z, _ = events(0.0); q1, q1z, _ = events(0.25); q3, q3z, _ = events(0.75)
    rows.append(dict(source_id=sid, G=r.phot_g_mean_mag, P=P, m2min=r.m2min, M1=M1, e=r.eccentricity, w=w, n=len(t), rms_ppm=np.std(F) * 1e6,
                     front_ppm=d_front * 1e6, behind_ppm=d_behind * 1e6, z_front=(d_front - mu) / sd, z_behind=(d_behind - mu) / sd,
                     best_ppm=dep[kbest] * 1e6, nev=nev, loo_ppm=loo, loo_z=loo_z, floo_ppm=floo, floo_z=floo_z, q1_ppm=q1, q1_z=q1z, q3_ppm=q3, q3_z=q3z, best_phase=((cen[kbest] + 0.5) % 1) - 0.5, ptr=r.ptr))
d = pd.DataFrame(rows); d.to_csv(os.environ.get('OUT', 'search_results.csv'), index=False)
pd.set_option('display.width', 220)
print('searched', len(d))
for lo in (3000, 10000, 30000):
    q = d[d.best_ppm > lo]; print(f'  > {lo} ppm: N {len(q)}, front {(np.abs(q.best_phase) < 0.08).mean():.0%}, behind {(np.abs(np.abs(q.best_phase) - 0.5) < 0.08).mean():.0%}')
eb = d[(d.best_ppm > 3000)]
near_front = (np.abs(eb.best_phase) < 0.08).mean(); near_behind = (np.abs(np.abs(eb.best_phase) - 0.5) < 0.08).mean()
print(f'control: {len(eb)} stars with a > 3 ppt dip; deepest dip at FRONT conjunction for {near_front:.0%}, at BEHIND for {near_behind:.0%}')
def sel(a, az, b): return d[(az > 5) & (a > 100) & (a < 5000) & (b < 0.35 * a) & (d.best_ppm < 10000)]
wd = sel(d.loo_ppm, d.loo_z, d.floo_ppm).sort_values('loo_z', ascending=False)
fa = [len(sel(d.q1_ppm, d.q1_z, d.q3_ppm)), len(sel(d.q3_ppm, d.q3_z, d.q1_ppm))]
print('WD candidates (behind z > 5, 100-5000 ppm, front < 35% of behind):', len(wd), '| same test at phase 0.25 / 0.75 (false alarms):', fa)
print(wd[['source_id', 'G', 'P', 'm2min', 'M1', 'e', 'rms_ppm', 'nev', 'loo_ppm', 'loo_z', 'floo_ppm', 'floo_z', 'best_ppm', 'best_phase']].round(2).head(30).to_string(index=False))
