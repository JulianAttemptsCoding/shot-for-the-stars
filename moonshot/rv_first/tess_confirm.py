"""TESS check of RV-first candidates, one star at a time (cached .npy per star): fold on the Gaia SB1 ephemeris,
dip at the predicted conjunction, the best phase anywhere, and a blind BLS. usage: tess_confirm.py sid1,sid2,..."""
import os, sys, warnings, numpy as np, pandas as pd, lightkurve as lk
from wotan import flatten
from astropy.timeseries import BoxLeastSquares
warnings.filterwarnings('ignore')
T = pd.read_csv('targets_dwarfs.csv').set_index('source_id'); C = os.path.abspath('../../.moonshot-local/rvfirst_tess'); os.makedirs(C, exist_ok=True)
def conj(r):
    e = 0 if np.isnan(r.eccentricity) else r.eccentricity; om = 90.0 if np.isnan(r.arg_periastron) else r.arg_periastron
    f = np.radians(90.0 - om); E = 2 * np.arctan(np.sqrt((1 - e) / (1 + e)) * np.tan(f / 2)); M = (E - e * np.sin(E)) % (2 * np.pi)
    return 2457936.875 + r.t_periastron + M / (2 * np.pi) * r.period
for sid in map(int, sys.argv[1].split(',')):
    r = T.loc[sid]; fn = f'{C}/{sid}.npy'
    if not os.path.exists(fn):
        try:
            sr = lk.search_lightcurve(f'{r.ra} {r.dec}', radius=5); tt, ff = [], []
            pick = [i for i in range(len(sr)) if sr.table['author'][i] in ('SPOC', 'TESS-SPOC', 'QLP')]
            seen = set()
            for i in pick:
                sec = str(sr.table['mission'][i]).split()[-1]
                if sec in seen: continue
                lc = sr[i].download(quality_bitmask='hard'); seen.add(sec)
                col = 'pdcsap_flux' if 'pdcsap_flux' in lc.colnames and np.isfinite(lc.pdcsap_flux.value).sum() > 100 else 'flux'
                t = np.asarray(lc.time.value, float); f = np.asarray(lc[col].value, float); ok = np.isfinite(t) & np.isfinite(f)
                tt.append(t[ok]); ff.append(flatten(t[ok], f[ok] / np.nanmedian(f[ok]), method='biweight', window_length=0.5))
                if len(seen) >= 4: break
            np.save(fn, np.vstack([np.concatenate(tt), np.concatenate(ff)]) if tt else np.zeros((2, 0)))
        except Exception as ex: print(sid, 'fetch failed', str(ex)[:80], flush=True); continue
    t, F = np.load(fn)
    if t.size < 100: print(sid, 'no TESS data', flush=True); continue
    ok = np.isfinite(F); t, F = t[ok] + 2457000, F[ok]; P = r.period
    ph = ((t - conj(r)) / P + 0.5) % 1 - 0.5; rms = np.std(F)
    prof = np.array([[c, 1e6 * (1 - np.mean(F[np.abs(((ph - c) + 0.5) % 1 - 0.5) < 0.01]))] for c in np.arange(-0.5, 0.5, 0.01)])
    k = np.argmax(prof[:, 1]); pred = prof[np.abs(prof[:, 0]) <= 0.05, 1].max()
    bls = BoxLeastSquares(t, F).power(np.linspace(0.4, 12, 15000), [0.03, 0.06, 0.1]); j = np.argmax(bls.power)
    print(f'{sid}: G {r.phot_g_mean_mag:.2f} P {P:.4f} m2 {r.m2:.0f} | TESS N {len(t)} rms {rms*1e6:.0f} ppm | max dip within +-0.05 of prediction {pred:.0f} ppm; '
          f'deepest 0.02-wide box anywhere {prof[k,1]:.0f} ppm at phase {prof[k,0]:+.2f} | blind BLS P {bls.period[j]:.4f} d depth {bls.depth[j]*1e6:.0f} ppm', flush=True)
