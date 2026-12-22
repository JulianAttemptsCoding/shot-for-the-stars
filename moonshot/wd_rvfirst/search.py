"""RV-first search for occulted white dwarfs. For Gaia DR4 SB1 orbits with a dark-companion mass function
(m2 min 0.45-1.4 Msun, e < 0.05, P 1-8 d, FGK dwarfs), measure box dips in TESS within +-0.06 in phase of the two
Gaia-predicted conjunctions: 'front' (companion in front, f + w = 90 deg) and 'behind' (f + w = 270 deg).
- Main-sequence companion: deep dip at FRONT (its eclipse by... it blocks the primary), usually a weaker one behind.
- White dwarf: shallow dip at BEHIND (the WD is occulted); nothing at FRONT, where the WD transit is tiny and
  self-lensing partly cancels it.
SNR is calibrated empirically: the same window statistic at 60 random phase centres (same star)."""
import os, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
C = os.path.abspath('../../.moonshot-local/wdrv_tess')
T = pd.read_csv('targets_sel.csv').set_index('source_id')
rng = np.random.default_rng(5)
def conj(r, nu_target):
    e = 0.0 if np.isnan(r.eccentricity) else r.eccentricity; om = 90.0 if np.isnan(r.arg_periastron) else r.arg_periastron
    f = np.radians(nu_target - om); E = 2 * np.arctan(np.sqrt((1 - e) / (1 + e)) * np.tan(f / 2)); M = (E - e * np.sin(E)) % (2 * np.pi)
    return 2457936.875 + r.t_periastron + M / (2 * np.pi) * r.period
rows = []
for sid, r in T.iterrows():
    fn = f'{C}/{sid}.npy'
    if not os.path.exists(fn): continue
    t, F = np.load(fn)
    if t.size < 500: continue
    ok = np.isfinite(F); t, F = t[ok] + 2457000.0, F[ok]
    mad = 1.4826 * np.median(np.abs(F - np.median(F))); keep = np.abs(F - np.median(F)) < 8 * mad; t, F = t[keep], F[keep]
    P = r.period; R = r.radius_flame if np.isfinite(r.radius_flame) else 1.0; M1 = r.mass_flame if np.isfinite(r.mass_flame) else 1.0
    a_rs = 215.03 * ((M1 + r.m2min) * (P / 365.25) ** 2) ** (1 / 3) / R; w = max(1 / (np.pi * a_rs), 0.01)     # T14/P, b = 0
    Tf = conj(r, 90.0); ph = ((t - Tf) / P) % 1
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
    rows.append(dict(source_id=sid, G=r.phot_g_mean_mag, P=P, m2min=r.m2min, M1=M1, e=r.eccentricity, w=w, n=len(t), rms_ppm=np.std(F) * 1e6,
                     front_ppm=d_front * 1e6, behind_ppm=d_behind * 1e6, z_front=(d_front - mu) / sd, z_behind=(d_behind - mu) / sd,
                     best_ppm=dep[kbest] * 1e6, best_phase=((cen[kbest] + 0.5) % 1) - 0.5, ptr=r.ptr))
d = pd.DataFrame(rows); d.to_csv('search_results.csv', index=False)
pd.set_option('display.width', 220)
print('searched', len(d))
eb = d[(d.best_ppm > 3000)]
near_front = (np.abs(eb.best_phase) < 0.08).mean(); near_behind = (np.abs(np.abs(eb.best_phase) - 0.5) < 0.08).mean()
print(f'control: {len(eb)} stars with a > 3 ppt dip; deepest dip at FRONT conjunction for {near_front:.0%}, at BEHIND for {near_behind:.0%}')
wd = d[(d.z_behind > 5) & (d.z_front < 2) & (d.behind_ppm < 5000) & (d.behind_ppm > 3 * np.maximum(d.front_ppm, 0))].sort_values('z_behind', ascending=False)
print('WD-occultation candidates (z_behind > 5, z_front < 2, depth < 0.5%):', len(wd))
print(wd[['source_id', 'G', 'P', 'm2min', 'M1', 'e', 'n', 'rms_ppm', 'front_ppm', 'behind_ppm', 'z_front', 'z_behind', 'best_ppm', 'best_phase']].round(2).head(30).to_string(index=False))
