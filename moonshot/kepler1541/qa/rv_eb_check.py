"""Own re-derivation of the eclipsing-binary sign check from a fresh archive query (rv_eb.adql). usage: python rv_eb_check.py eb_own.csv
Conjunction from the published orbital elements (t_periastron is relative to J2017.5 = JD 2457936.875, verified below on the six systems' SB1 rows)."""
import sys, numpy as np, pandas as pd
from rv_kepler import t_to_mean_anomaly, TWOPI
d = pd.read_csv(sys.argv[1]); e = d.eccentricity.fillna(0).values; w = np.radians(d.arg_periastron.fillna(90).values)
Tf = 2457936.875 + d.t_periastron + (t_to_mean_anomaly(e, w, +1) % TWOPI) / TWOPI * d.period          # companion in front
Tp = 2455197.5 + d.reference_time + d.derived_primary_ecl_phase / d.frequency                           # deepest eclipse in G
d['dphi'] = ((Tf - Tp) * d.frequency + 0.5) % 1 - 0.5; d['MG'] = d.phot_g_mean_mag + 5 * np.log10(d.parallax / 100); d['h'] = d.MG - (3.75 * d.bp_rp + 1.6)
d['front'] = d.dphi.abs() < 0.1; d['behind'] = d.dphi.abs() > 0.4; d['fluxdepth'] = 1 - 10 ** (-0.4 * d.derived_primary_ecl_depth)
base = np.isfinite(d.dphi) & (d.parallax_over_error > 5) & d.bp_rp.between(0.45, 1.6)
lone = d.derived_secondary_ecl_depth.isna() | (d.derived_secondary_ecl_depth < 0.3 * d.derived_primary_ecl_depth)
def line(lab, m): x = d[m]; print(f'{lab:86s} N={len(x):5d} front={x.front.sum():5d} ({100 * x.front.mean():5.1f}%) behind={x.behind.sum():4d} other={(~x.front & ~x.behind).sum():3d} | eclipse < 3.5%: {(x.fluxdepth < 0.035).sum():3d}, of which front {(x.front & (x.fluxdepth < 0.035)).sum():3d}')
m0 = base & (e < 0.05) & (d.h > -1.25) & lone
line('all joined rows', np.isfinite(d.dphi)); line('note sample (e<0.05, within 1.25 mag above MS line, secondary <0.3 primary or none)', m0)
for s in ('SB1', 'AstroSpectroSB1', 'EclipsingSpectroSB1'): line('   ... ' + s, m0 & (d.solution_type == s))
line('   ... SB1 only, K1/err > 10', m0 & (d.solution_type == 'SB1') & (d.semi_amplitude_primary > 10 * d.semi_amplitude_primary_error))
line('   ... SB1 only, all eccentricities', base & (d.h > -1.25) & lone & (d.solution_type == 'SB1'))
line('   ... SB1 only, primary within 0.75 mag of the MS line', m0 & (d.solution_type == 'SB1') & (d.h > -0.75)); line('   ... SB1 only, 1.25-3 mag above the MS line (evolved)', base & (e < 0.05) & lone & (d.solution_type == 'SB1') & d.h.between(-3, -1.25))
x = d[m0 & (d.solution_type == 'SB1') & ~d.front]; print(x[['source_id', 'period', 'semi_amplitude_primary', 'eccentricity', 'h', 'fluxdepth', 'derived_secondary_ecl_depth', 'dphi']].round(4).to_string(index=False))
x = d[m0 & ~d.front]; print('exceptions in the note sample:', len(x), ' shallowest', round(x.fluxdepth.min(), 4), ' K1 < 10 km/s:', (x.semi_amplitude_primary < 10).sum(), ' |dphi| of EclipsingSpectro within 0.02 of 0 or 0.5:', round(((d[m0 & (d.solution_type == "EclipsingSpectroSB1")].dphi.abs() < 0.02) | (d[m0 & (d.solution_type == "EclipsingSpectroSB1")].dphi.abs() > 0.48)).mean(), 3), ' SB1:', round(((d[m0 & (d.solution_type == "SB1")].dphi.abs() < 0.02) | (d[m0 & (d.solution_type == "SB1")].dphi.abs() > 0.48)).mean(), 3))
