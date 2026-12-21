"""Cross-match all Gaia DR4 planetary-transit candidates with Gaia DR4 non-single-star orbits and RV
variability. A spectroscopic (SB1) orbit at the transit period gives the companion's minimum mass:
transiting at i~90 deg, m2 follows from the mass function with M1 from Gaia FLAME (else 1 Msun).
Writes data/nss.csv. Usage: python nss_check.py
"""
import io, numpy as np, pandas as pd, requests
TAP = 'https://gea.esac.esa.int/tap-server/tap/sync'
def q(adql):
    r = requests.post(TAP, data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=adql), timeout=300)
    return pd.read_csv(io.StringIO(r.text))
g = pd.read_csv('data/gaia_dr4_transits.csv', dtype={'source_id': str})
pcol = [c for c in g.columns if 'period' in c.lower()][0]
ids = ','.join(g.source_id)
nss = q(f"SELECT source_id, solution_type, period, period_error, eccentricity, semi_amplitude_primary AS K1, semi_amplitude_primary_error AS K1_err, significance FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({ids})")
gs = q(f"SELECT source_id, radial_velocity_error, rv_nb_transits, rv_renormalised_gof, ruwe FROM gaiadr4.gaia_source WHERE source_id IN ({ids})")
ap = q(f"SELECT source_id, mass_flame, radius_flame, teff_gspphot FROM gaiadr4.ap_xp WHERE source_id IN ({ids})")
for d in (nss, gs, ap): d['source_id'] = d.source_id.astype(str)
m = g[['source_id', pcol]].rename(columns={pcol: 'P_transit'}).merge(gs, on='source_id', how='left').merge(ap, on='source_id', how='left').merge(nss, on='source_id', how='left')
ratio = m.period / m.P_transit
m['nss_ratio'] = ratio
m['nss_match'] = np.isfinite(ratio) & (np.min([np.abs(ratio - r) / r for r in (0.5, 1, 2)], axis=0) < 0.01)
M1 = m.mass_flame.fillna(1.0)
f = 1.0361e-7 * m.k1 ** 3 * m.period * (1 - m.eccentricity.fillna(0) ** 2) ** 1.5  # Msun
m2 = np.cbrt(f * M1 ** 2)
for _ in range(20):
    m2 = np.cbrt(f * (M1 + m2) ** 2)
m['m2_msun'] = m2; m['m2_mjup'] = m2 * 1047.6
m.to_csv('data/nss.csv', index=False)
print('candidates', len(g), '| with NSS orbit', m.solution_type.notna().sum(), '| period match', m.nss_match.sum(),
      '| RV gof>4', (m.rv_renormalised_gof > 4).sum(), 'of', m.rv_renormalised_gof.notna().sum())
print(m[m.nss_match][['source_id', 'solution_type', 'P_transit', 'period', 'k1', 'k1_err', 'eccentricity', 'mass_flame', 'm2_mjup', 'significance']].sort_values('m2_mjup').to_string(index=False))
print('\nnon-matching NSS solutions by type:', m[m.solution_type.notna() & ~m.nss_match].solution_type.value_counts().to_dict())
