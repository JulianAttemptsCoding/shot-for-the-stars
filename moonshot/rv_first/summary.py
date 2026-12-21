"""Table for the note: per period bin, G<13.5 FGK dwarfs with Gaia DR4 SB1 m2 sin i = 13-80 M_J (significance > 10)."""
import numpy as np, pandas as pd, warnings
from scipy.stats import poisson
warnings.filterwarnings('ignore')
exec(open('purity.py').read().split('PUR = {}')[0]); PUR = {}
for lab, m in [('0.5-2', d.period < 2), ('2-3', (d.period >= 2) & (d.period < 3)), ('3-10', d.period >= 3)]: PUR[lab] = purity(d[m], lab)
S = pd.read_csv('transit_rate.csv'); D = S[S.dwarf & (S.n_sectors > 0)]
rows = []
for lab, lo, hi in [('0.5-2', 0.5, 2), ('2-3', 2, 3), ('3-10', 3, 10)]:
    x = D[(D.period >= lo) & (D.period < hi)]; a = d[(d.period >= lo) & (d.period < hi)]
    bd, st = a[a.m2sini.between(13, 80)], a[a.m2sini > 150]
    exp = x.ptr.sum() * PUR[lab]; obs = int(x.tess_pmatch.sum())
    rows.append({'P (d)': lab, 'N (TESS-observed)': len(x), 'sum R*/a': round(x.ptr.sum(), 1), 'purity': round(PUR[lab], 2), 'expected': round(exp, 1), 'observed': obs,
                 'P(<=obs)': f'{poisson.cdf(obs, exp):.0e}' if exp > 0 else '-', 'e<0.05 BD-range': f'{(bd.eccentricity < 0.05).mean():.0%}', 'e<0.05 stellar (>150 MJ)': f'{(st.eccentricity < 0.05).mean():.0%}'})
t = pd.DataFrame(rows); t.to_csv('summary.csv', index=False); print(t.to_string(index=False))
