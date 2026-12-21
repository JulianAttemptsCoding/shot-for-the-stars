"""Is the RV companion the transiting object? Fit a Keplerian to the Gaia DR4 epoch RVs with the period fixed
to the TOI period (free gamma, K, e, omega, phase of periastron). Then predict the time of the companion's
inferior conjunction (true anomaly f = pi/2 - omega for the star's orbit, as transit happens at that phase) and
compare it with the TESS mid-transit time. A real transiting companion gives dphi ~ 0. dphi ~ 0.5 means the
TOI epoch marks the other eclipse (EB) or the RV star is not the one transited.
Uncertainty: refit on 100 bootstrap resamples of the epochs (median and 68% interval of dphi).
Usage: python conjunction_check.py TOI [TOI ...]   (needs data/epoch_rv.csv.gz and data/toi_gaia_rvs.csv)
"""
import sys, numpy as np, pandas as pd
from scipy.optimize import least_squares

toi = pd.read_csv('../gaia_transits/data/toi.txt', sep='|', dtype=str).set_index('TOI')
ids = pd.read_csv('data/toi_gaia_rvs.csv', dtype={'tic': str, 'gaia': str}).set_index('tic')
e = pd.read_csv('data/epoch_rv.csv.gz', dtype={'source_id': str}, low_memory=False)
e = e[(e.rv_validity_flag.astype(str).str.lower() == 'true') & np.isfinite(e.radial_velocity) & np.isfinite(e.radial_velocity_error) & (e.radial_velocity_error > 0) & (e.rv_outlier_condition.fillna(0) == 0)]

def kepler_E(M, ecc):
    E = M.copy()
    for _ in range(50):
        E = E - (E - ecc * np.sin(E) - M) / (1 - ecc * np.cos(E))
    return E

def rv(p, t, P):
    g, K, sq_c, sq_s, M0 = p          # sqrt(e) cos w, sqrt(e) sin w parametrisation
    ecc = min(sq_c ** 2 + sq_s ** 2, 0.95); w = np.arctan2(sq_s, sq_c)
    M = 2 * np.pi * t / P + M0
    E = kepler_E(np.mod(M, 2 * np.pi), ecc)
    f = 2 * np.arctan2(np.sqrt(1 + ecc) * np.sin(E / 2), np.sqrt(1 - ecc) * np.cos(E / 2))
    return g + K * (np.cos(f + w) + ecc * np.cos(w))

def conj_phase(p, P):
    _, K, sq_c, sq_s, M0 = p
    ecc = min(sq_c ** 2 + sq_s ** 2, 0.95); w = np.arctan2(sq_s, sq_c)
    if K < 0: w = w + np.pi              # negative K is the same orbit with omega + pi
    f = np.pi / 2 - w                    # transit of the companion in front of the star
    E = 2 * np.arctan2(np.sqrt(1 - ecc) * np.sin(f / 2), np.sqrt(1 + ecc) * np.cos(f / 2))
    M = E - ecc * np.sin(E)
    return np.mod((M - M0) / (2 * np.pi), 1.0)  # phase (t/P mod 1) of the conjunction

def fit(t, v, s, P, start=None):
    best = None
    starts = [start] if start is not None else [[np.median(v), min(np.ptp(v) / 2, 400), sc, ss, M0] for M0 in np.linspace(0, 2 * np.pi, 8, endpoint=False) for sc, ss in [(0, 0), (0.4, 0), (0, 0.4), (-0.4, 0), (0, -0.4)]]
    for x0 in starts:
            r = least_squares(lambda p: (rv(p, t, P) - v) / s, x0,
                              bounds=([-1e3, 0, -0.97, -0.97, -50], [1e3, 500, 0.97, 0.97, 50]))
            if best is None or r.cost < best.cost: best = r
    return best.x, 2 * best.cost / max(len(t) - 5, 1)

for name in sys.argv[1:]:
    name = name if '.' in name else name + '.01'
    r = toi.loc[name]; P = float(r['Period (days)']); T0 = float(r['Epoch (BJD)'])
    gid = ids.loc[r['TIC ID'], 'gaia'] if r['TIC ID'] in ids.index else None
    g = e[e.source_id == gid]
    if len(g) < 8:
        print(f'TOI-{name}: {len(g)} usable epochs, skipped'); continue
    t = g.obs_time_rv.values + 2455197.5 - T0; v = g.radial_velocity.values; s = g.radial_velocity_error.values
    p, chi = fit(t, v, s, P); s2 = s * np.sqrt(max(chi, 1))
    ph0 = conj_phase(p, P); dphi = ((ph0 + 0.5) % 1) - 0.5
    rng = np.random.default_rng(1); bs = []
    for _ in range(100):
        k = rng.integers(0, len(t), len(t))
        if len(np.unique(k)) < 6: continue
        q, _ = fit(t[k], v[k], s2[k], P, start=p); d = ((conj_phase(q, P) - ph0 + 0.5) % 1) - 0.5 + dphi; bs.append(d)
    lo, hi = np.percentile(bs, [16, 84])
    ecc = p[2] ** 2 + p[3] ** 2
    print(f'TOI-{name}: n={len(t)} K={abs(p[1]):.2f} km/s e={ecc:.2f} chi2r={chi:.2f} | predicted conjunction - TESS transit: '
          f'dphi = {dphi:+.3f} (68%: {lo:+.3f} .. {hi:+.3f}) = {dphi * P * 24:+.1f} h')
