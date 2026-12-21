"""Which conjunction is Kepler's primary (deeper) eclipse? From the Gaia DR4 SB1 elements (omega of the visible star,
t_periastron relative to J2017.5 = BJD 2457936.875), the companion is in front at f + omega = 90 deg.
phi_front = phase of that conjunction on the Kepler ephemeris (BJD0, Per).
  phi_front ~ 0   -> primary eclipse = companion transits the visible star (normal: companion cooler / dimmer per area)
  phi_front ~ 0.5 -> primary eclipse = companion is occulted -> companion has the higher surface brightness although
                     it adds little light (SB1): hot compact companion (WD / hot subdwarf) or mis-assigned primary.
Phase error: Gaia t_periastron and omega errors (uncorrelated, conservative) plus Kepler period propagation."""
import numpy as np, pandas as pd
d = pd.read_csv('data/eb_gaia_orbits.csv'); d = d[d.solution_type.str.contains('SB1')].copy()
d['ratio'] = d.period / d.Per
d = d[(d.ratio - 1).abs() < 0.01].copy()                          # Gaia and Kepler periods agree
def conj(r, target=90.0):
    e = 0 if np.isnan(r.eccentricity) else r.eccentricity; f = np.radians(target - r.arg_periastron)
    E = 2 * np.arctan(np.sqrt((1 - e) / (1 + e)) * np.tan(f / 2)); M = (E - e * np.sin(E)) % (2 * np.pi)
    return 2457936.875 + r.t_periastron + M / (2 * np.pi) * r.period
d['Tfront'] = d.apply(conj, axis=1)
N = (d.Tfront - (d.BJD0 + 2400000)) / d.Per
d['phi_front'] = N % 1
d['phi_err'] = np.sqrt((d.t_periastron_error / d.period) ** 2 + (d.arg_periastron_error / 360) ** 2 + (pd.to_numeric(d.e_Per, errors='coerce').fillna(0) * N.abs() / d.Per) ** 2)
d['cls'] = np.select([np.abs((d.phi_front + 0.5) % 1 - 0.5) < 0.1, np.abs(d.phi_front - 0.5) < 0.1], ['in-phase', 'ANTIPHASE'], 'other')
d['fm'] = 1.0361e-7 * d.k1 ** 3 * d.period * (1 - d.eccentricity.fillna(0) ** 2) ** 1.5
d.to_csv('data/eb_classified.csv', index=False)
print('SB1 with matching period', len(d), d.cls.value_counts().to_dict())
ctrl = {'KIC6889235': 'KOI-74', 'KIC8823868': 'KOI-81', 'KIC10657664': 'KIC 10657664', 'KIC6606653': 'KOI-1224', 'KIC4169521': 'KIC 4169521'}
pd.set_option('display.width', 230)
cols = ['name', 'Per', 'Kpmag', 'Teff', 'Morph', 'k1', 'eccentricity', 'significance', 'fm', 'phi_front', 'phi_err', 'cls']
print('positive controls:'); print(d[d.name.isin(ctrl)][cols].round(3).to_string(index=False) or 'none have Gaia SB1')
print('antiphase:'); print(d[d.cls == 'ANTIPHASE'].sort_values('significance', ascending=False)[cols].round(3).to_string(index=False))
