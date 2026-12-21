"""Match Gaia DR4 spectroscopic orbits (P < 100 d, downloaded by toi_orbits/fetch_orbits.py) to Kepler KOI and
K2 candidate hosts by Gaia source_id (hosts_gaia.csv) and compare periods (ratio 0.5, 1, 2 within 0.2%).
Chance control: the same match with KOI/K2 periods shuffled among hosts. Writes data/kepler_orbits.csv."""
import glob, numpy as np, pandas as pd
orb = pd.concat([pd.read_csv(f, dtype={'source_id': 'int64'}) for f in glob.glob('../toi_orbits/data/orb_*.csv')])
h = pd.read_csv('data/hosts_gaia.csv')
koi = pd.read_csv('data/koi.csv'); k2 = pd.read_csv('data/k2.csv'); k2 = k2[k2.default_flag == 1]
pl = pd.concat([pd.DataFrame(dict(name=koi.kepoi_name, disp=koi.koi_disposition, P=koi.koi_period, mstar=koi.koi_smass, rp_re=koi.koi_prad)),
                pd.DataFrame(dict(name=k2.pl_name, disp=k2.disposition, P=k2.pl_orbper, mstar=k2.st_mass, rp_re=k2.pl_rade))])
pl = pl.merge(h[['name', 'source_id', 'phot_g_mean_mag']], on='name')
def match(pl):
    m = pl.merge(orb, on='source_id')
    m['ratio'] = m.period / m.P
    m['ratio_q'] = [min((0.5, 1, 2), key=lambda q: abs(r - q) / q) for r in m.ratio]
    m['match'] = np.abs(m.ratio - m.ratio_q) / m.ratio_q < 0.002
    return m
m = match(pl)
rng = np.random.default_rng(1); ctrl = []
for _ in range(20):
    s = pl.copy(); s['P'] = rng.permutation(s.P.values); ctrl.append(match(s).match.sum())
M1 = m.mstar.where(m.mstar > 0, 1.0)
def solve(f):
    m2 = np.cbrt(f * M1 ** 2)
    for _ in range(30): m2 = np.cbrt(f * (M1 + m2) ** 2)
    return m2
ecc = (1 - m.eccentricity.fillna(0) ** 2) ** 1.5
m['m2_mjup'] = solve(1.0361e-7 * m.k1 ** 3 * m.period * ecc) * 1047.6
m['m2_err_mjup'] = solve(1.0361e-7 * (m.k1 + m.k1_err) ** 3 * m.period * ecc) * 1047.6 - m.m2_mjup
m['cls'] = np.select([m.solution_type.str.contains('SB2'), m.m2_mjup < 13, m.m2_mjup < 80], ['SB2', 'planet-mass', 'brown-dwarf-mass'], 'stellar-mass')
m = m.sort_values(['match', 'm2_mjup'], ascending=[False, True]); m.to_csv('data/kepler_orbits.csv', index=False)
mm = m[m.match]
print(f'hosts with any P<100 d SB orbit: {m.source_id.nunique()} | period matches {len(mm)} | shuffled control {np.mean(ctrl):.1f} ± {np.std(ctrl):.1f}')
print(pd.crosstab(mm.cls, mm.disp))
pd.set_option('display.width', 250)
print(mm[['name', 'disp', 'P', 'ratio_q', 'solution_type', 'k1', 'k1_err', 'eccentricity', 'significance', 'mstar', 'rp_re', 'm2_mjup', 'm2_err_mjup', 'cls']].round(3).to_string(index=False))
