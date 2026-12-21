"""RV-first transit search in Gaia DR4 G-band epoch photometry. For each target: fold at the Gaia SB1 period, phase 0 =
predicted companion-in-front conjunction; box width = predicted central-transit duration (FLAME R, M); take the deepest
box within +-0.05 of phase 0 and compare it with the same statistic (deepest box in a 0.1-wide window) at 300 random
window centres -> empirical z and false-alarm fraction. Also the single deepest box anywhere."""
import os, io, glob, zipfile, warnings, numpy as np, pandas as pd
warnings.filterwarnings('ignore')
T = pd.read_csv('targets_dwarfs.csv').set_index('source_id')
def conj(r):
    e = 0 if np.isnan(r.eccentricity) else r.eccentricity; om = 90.0 if np.isnan(r.arg_periastron) else r.arg_periastron
    f = np.radians(90.0 - om); E = 2 * np.arctan(np.sqrt((1 - e) / (1 + e)) * np.tan(f / 2)); M = (E - e * np.sin(E)) % (2 * np.pi)
    return 2457936.875 + r.t_periastron + M / (2 * np.pi) * r.period
rng = np.random.default_rng(11); rows = []
for zf in sorted(glob.glob(os.path.abspath('../../.moonshot-local/rvfirst_gphot') + '/*.zip')):
    z = zipfile.ZipFile(zf)
    for nm in z.namelist():
        sid = int(nm.split('_')[-1][:-4])
        if sid not in T.index: continue
        d = pd.read_csv(io.BytesIO(z.read(nm)), comment='#')
        if 'g_flux' not in d: continue
        d = d[d.g_flux.notna() & d.g_obs_time.notna() & (d.g_flux > 0)]
        d = d.groupby(d.g_obs_time.round(4)).g_flux.median().reset_index()        # one value per observation time
        if len(d) < 30: continue
        r = T.loc[sid]; P = r.period; t = d.g_obs_time.values + 2455197.5; f = d.g_flux.values / np.median(d.g_flux.values)
        mad = 1.4826 * np.median(np.abs(f - 1)); f = np.where(f - 1 > 6 * mad, np.nan, f)      # clip only brightenings
        ph = ((t - conj(r)) / P) % 1
        R = r.radius_flame if np.isfinite(r.radius_flame) else 1.0; M = r.mass_flame if np.isfinite(r.mass_flame) else 1.0
        a_rs = 215.03 * (M * (P / 365.25) ** 2) ** (1 / 3) / R; wf = max(1 / (np.pi * a_rs), 0.008)    # T14/P for b = 0
        def window_stat(c0, half=0.05):
            best = (0.0, 0, 0.0)
            for c in np.linspace(c0 - half, c0 + half, 21):
                x = (ph - c + 0.5) % 1 - 0.5; i = (np.abs(x) < wf / 2) & np.isfinite(f); o = (np.abs(x) > wf) & np.isfinite(f)
                if i.sum() >= 2:
                    dep = np.nanmedian(f[o]) - np.nanmean(f[i]); sn = dep / (mad / np.sqrt(i.sum()))
                    if sn > best[0]: best = (sn, int(i.sum()), dep)
            return best
        sn0, n0, d0 = window_stat(0.0)
        null = np.array([window_stat(c)[0] for c in rng.uniform(0.1, 0.9, 120)])
        zemp = (sn0 - np.median(null)) / (1.4826 * np.median(np.abs(null - np.median(null))) + 1e-9)
        rows.append(dict(source_id=sid, G=r.phot_g_mean_mag, P=P, k1=r.k1, m2=r.m2, e=r.eccentricity, is_toi=r.is_toi, n=int(np.isfinite(f).sum()), mad_ppm=mad * 1e6,
                         wf=wf, sn_pred=sn0, n_in=n0, depth_ppm=d0 * 1e6, z_emp=zemp, fap=float(np.mean(null >= sn0))))
out = pd.DataFrame(rows)
if out.empty: raise SystemExit('no data parsed')
out.to_csv('gaia_search_results.csv', index=False)
print('searched', len(out), '| TOI controls', out.is_toi.sum())
pd.set_option('display.width', 230)
print(out[out.is_toi][['source_id', 'G', 'P', 'm2', 'n', 'mad_ppm', 'sn_pred', 'n_in', 'depth_ppm', 'z_emp', 'fap']].round(3).to_string(index=False))
c = out[(~out.is_toi) & (out.fap <= 0.01) & (out.n_in >= 4) & (out.mad_ppm < 5000)].sort_values('z_emp', ascending=False)
print('candidates (fap <= 1/120, >= 4 in-transit epochs, MAD < 5 ppt):', len(c), '| expected false alarms ~', round(len(out) / 120, 1))
print(c[['source_id', 'G', 'P', 'k1', 'm2', 'e', 'n', 'mad_ppm', 'sn_pred', 'n_in', 'depth_ppm', 'z_emp']].round(2).head(40).to_string(index=False))
