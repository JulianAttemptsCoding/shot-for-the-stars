"""Kepler long-cadence PDCSAP photometry of Kepler-1541 (KIC 10714072): fold on the Kepler ephemeris and
measure the dip at phase 0 (KOI event) and at phase 0.5 (the other conjunction), each with a box of the
KOI duration against a local out-of-event baseline. Errors from 200 random-phase boxes (empirical noise)."""
import numpy as np, lightkurve as lk, warnings; warnings.filterwarnings('ignore')
from wotan import flatten
P, T0, dur = 8.4069941, 2457934.0865 - 2454833, 1.866 / 24     # Gajdos+2019 ephemeris (BKJD), KOI duration
sr = lk.search_lightcurve('KIC 10714072', mission='Kepler', cadence='long', author='Kepler')
print('quarters', len(sr))
t, f = [], []
for r in sr:
    lc = r.download(flux_column='pdcsap_flux', quality_bitmask='hard').remove_nans().normalize()
    t.append(lc.time.value); f.append(lc.flux.value)
t = np.concatenate(t); f = np.concatenate(f)
ff = flatten(t, f, method='biweight', window_length=0.75)
m = np.isfinite(ff); t, ff = t[m], ff[m]
ff = ff[(clip := np.abs(ff - np.median(ff)) < 6 * 1.4826 * np.median(np.abs(ff - np.median(ff))))]; t = t[clip]
ph = ((t - T0) / P + 0.5) % 1 - 0.5          # phase of KOI event = 0
def depth(c):
    d = (((ph - c) + 0.5) % 1 - 0.5) * P
    inn = np.abs(d) < 0.4 * dur; out = (np.abs(d) > 0.75 * dur) & (np.abs(d) < 3 * dur)
    return 1e6 * (np.median(ff[out]) - np.mean(ff[inn])), inn.sum()
rng = np.random.default_rng(0)
null = np.array([depth(c)[0] for c in rng.uniform(0.05, 0.45, 200) * rng.choice([-1, 1], 200)])
sig = 1.4826 * np.median(np.abs(null - np.median(null)))
for name, c in [('KOI event (phase 0)', 0.0), ('other conjunction (phase 0.5)', 0.5)]:
    d, n = depth(c); print(f'{name}: depth {d:.0f} ± {sig:.0f} ppm (n_in={n})')
np.save('../../.moonshot-local/single/k1541_lc.npy', np.c_[t, ff])
