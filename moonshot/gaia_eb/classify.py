"""Gaia DR4 EBs with a matching SB1 orbit: phase of the companion-in-front conjunction on the Gaia EB ephemeris
(primary = geometrically deepest eclipse in G). Antiphase + main-sequence primary + shallow primary eclipse + circular
-> hot compact companion candidates (Kepler-1541 / TOI-5761 configuration)."""
import numpy as np, pandas as pd
d = pd.read_csv('eb_sb1.csv')
def conj(r):
    e = 0 if np.isnan(r.eccentricity) else r.eccentricity; om = 90.0 if np.isnan(r.arg_periastron) else r.arg_periastron
    f = np.radians(90.0 - om); E = 2 * np.arctan(np.sqrt((1 - e) / (1 + e)) * np.tan(f / 2)); M = (E - e * np.sin(E)) % (2 * np.pi)
    return 2457936.875 + r.t_periastron + M / (2 * np.pi) * r.period
Tprim = d.reference_time + 2455197.5 + d.derived_primary_ecl_phase / d.frequency
d['phi_front'] = ((d.apply(conj, axis=1) - Tprim) * d.frequency) % 1
d['dphi'] = (d.phi_front + 0.5) % 1 - 0.5                       # 0 = in phase, +-0.5 = antiphase
d['MG'] = d.phot_g_mean_mag + 5 * np.log10(d.parallax / 100)
d['ms'] = (d.parallax_over_error > 5) & d.bp_rp.between(0.45, 1.6) & (d.MG > 3.75 * d.bp_rp + 2.0 - 0.75)
d['cls'] = np.select([np.abs(d.dphi) < 0.1, np.abs(d.dphi) > 0.4], ['in-phase', 'ANTIPHASE'], 'other')
print('all:', len(d), d.cls.value_counts().to_dict())
for lab, m in [('circular e<0.05', d.eccentricity.fillna(0) < 0.05), ('MS primaries', d.ms), ('MS & circular', d.ms & (d.eccentricity.fillna(0) < 0.05))]:
    print(f'{lab}: {m.sum()}', d[m].cls.value_counts().to_dict())
c = d[d.ms & (d.eccentricity.fillna(0) < 0.05) & (d.cls == 'ANTIPHASE')].copy()
c['fm'] = 1.0361e-7 * c.k1 ** 3 * c.period
c = c.sort_values('derived_primary_ecl_depth')
pd.set_option('display.width', 250)
print(c[['source_id', 'period', 'k1', 'fm', 'eccentricity', 'phot_g_mean_mag', 'bp_rp', 'MG', 'derived_primary_ecl_depth', 'derived_secondary_ecl_depth', 'dphi', 'global_ranking', 'solution_type']].round(3).head(30).to_string(index=False))
c.to_csv('antiphase_ms_circular.csv', index=False); d.to_csv('eb_sb1_classified.csv', index=False)
