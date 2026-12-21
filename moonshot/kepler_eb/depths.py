"""Primary (phase 0) and secondary (phase 0.5) eclipse depths from Kepler PDCSAP (first 3 long-cadence quarters available)."""
import sys, warnings, numpy as np, pandas as pd, lightkurve as lk
warnings.filterwarnings('ignore')
c = pd.read_csv('data/antiphase_dwarfs.csv')
for r in c.itertuples():
    try:
        sr = lk.search_lightcurve(r.name.replace('KIC', 'KIC '), author='Kepler', exptime=1800)
        lcs = [x.download(quality_bitmask='hard') for x in sr[:3]]
        t = np.concatenate([np.asarray(l.time.value, float) for l in lcs]); f = np.concatenate([np.asarray((l.pdcsap_flux / np.nanmedian(l.pdcsap_flux)).value, float) for l in lcs])
    except Exception as e:
        print(r.name, 'failed', str(e)[:60]); continue
    ok = np.isfinite(f); t, f = t[ok], f[ok]; ph = ((t + 2454833 - (r.BJD0 + 2400000)) / r.Per) % 1
    w = max(0.01, 0.6 * 0.1 / r.Per)   # ~1.5 h half-window or 1% of phase
    base = np.median(f[(np.abs(ph - 0.25) < 0.1) | (np.abs(ph - 0.75) < 0.1)])
    d0 = base - np.min(pd.Series(f[(ph < w) | (ph > 1 - w)]).rolling(3, center=True).median().dropna()) if ((ph < w) | (ph > 1 - w)).sum() > 5 else np.nan
    d5 = base - np.min(pd.Series(f[np.abs(ph - 0.5) < w]).rolling(3, center=True).median().dropna()) if (np.abs(ph - 0.5) < w).sum() > 5 else np.nan
    print(f'{r.name}: P {r.Per:.3f} d  primary depth {d0*100:.2f}%  secondary depth {d5*100:.2f}%  (N {len(t)}, quarters {len(lcs)})')
