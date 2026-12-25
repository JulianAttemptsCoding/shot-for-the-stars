"""Shared sample: every Gaia DR4 SB1 orbit of a dwarf (same cuts as the draft: G < 13.5, 0.4 < BP-RP < 1.6, M_G > 3, R_FLAME < 1.6,
parallax > 1 mas), 0.25 < P < 10 d. Adds:
  m2sini   minimum companion mass (M_J), from K, P, e and the FLAME mass (1 Msun if missing)
  chi2r    reduced chi-square of the Gaia fit, recovered from goodness_of_fit (Halbwachs et al. 2023, Eq. 2; dof = N - 6)
  sig0     significance before the Gaia covariance rescaling: K / sigma_K(raw) = significance * sqrt(chi2r)   (Damerdji et al. 2026, Sect. on rescaling)
  tc       time of conjunction, companion in front (BJD), nearest to J2017.5, for the catalogue orbit; stc its error (Monte Carlo with correlations)
usage: python sample.py <dir with sb1_[a-d].csv> -> writes <dir>/sample.csv"""
import sys, glob, numpy as np, pandas as pd
MJ = 1047.57; REF = 2457936.875                       # M_J per Msun; J2017.5 (BJD)
def m2sini(K, P, e, M1):
    f = 1.0361e-7 * K ** 3 * P * (1 - e ** 2) ** 1.5; m = np.cbrt(f * M1 ** 2)
    for _ in range(60): m = np.cbrt(f * (M1 + m) ** 2)
    return m * MJ
def conj_phase(e, om_deg):                             # mean-anomaly fraction at true anomaly 90 deg - omega
    f = np.radians(90 - om_deg); E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(f / 2), np.sqrt(1 + e) * np.cos(f / 2)); return ((E - e * np.sin(E)) / (2 * np.pi)) % 1
if __name__ == '__main__':
    D = sys.argv[1]; G = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(D + '/sb1_?.csv'))], ignore_index=True).drop_duplicates('source_id')
    G['MG'] = G.phot_g_mean_mag + 5 * np.log10(G.parallax / 100); n0 = len(G)
    G = G[(G.MG > 3) & (G.radius_flame.fillna(1) < 1.6)].copy()
    G['m1'] = G.mass_flame.fillna(1.0); G['r1'] = G.radius_flame.fillna(1.0)
    G = G.rename(columns=dict(semi_amplitude_primary='K', semi_amplitude_primary_error='eK', rv_n_good_obs_primary='n'))
    G['m2sini'] = m2sini(G.K.values, G.period.values, G.eccentricity.fillna(0).values, G.m1.values)
    nu = (G.n - 6).clip(lower=1); x = 2 / (9 * nu); G['chi2r'] = (G.gof * np.sqrt(x) + 1 - x).clip(lower=1e-3) ** 3; G['sig0'] = G.significance * np.sqrt(G.chi2r)
    G['a_r'] = 4.2083 * np.cbrt((G.m1 + G.m2sini / MJ) * G.period ** 2) / G.r1                                  # a/R* for M2 = m2 sin i
    rng = np.random.default_rng(1); tc, st = [], []
    cor = G.correlations.str.strip('()').str.split(',')
    for r, c in zip(G.itertuples(), cor):
        ph = conj_phase(r.eccentricity if r.eccentricity == r.eccentricity else 0.0, r.arg_periastron if r.arg_periastron == r.arg_periastron else 90.0); t = r.t_periastron + ph * r.period
        tc.append(REF + t - round(t / r.period) * r.period)
        if not (r.eccentricity_error > 0 and r.arg_periastron_error > 0 and r.t_periastron_error > 0): st.append(np.nan); continue
        # upper triangle, column-major, parameter order (P, gamma, K, e, omega, T0) as in the DR3/DR4 NSS convention: corr(omega, T0) is the last element
        try: rho = float(c[-1]); re = float(c[-2]); rw = float(c[-5 - 1]) if len(c) == 15 else 0.0
        except Exception: rho, re = 0.95, 0.0
        z = rng.normal(size=(400, 3)); w = r.arg_periastron + r.arg_periastron_error * z[:, 0]; T = r.t_periastron + r.t_periastron_error * (rho * z[:, 0] + np.sqrt(max(0, 1 - rho ** 2)) * z[:, 1])
        e = np.clip(r.eccentricity + r.eccentricity_error * z[:, 2], 0, 0.95); tt = T + conj_phase(e, w) * r.period; d = (tt - t + r.period / 2) % r.period - r.period / 2
        st.append(1.4826 * np.median(np.abs(d - np.median(d))))
    G['tc'] = tc; G['stc'] = st; G.drop(columns=['correlations']).to_csv(D + '/sample.csv', index=False); print('rows', n0, '-> dwarfs', len(G)); print(G.solution_type.value_counts().to_dict())
