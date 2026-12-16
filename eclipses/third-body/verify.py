"""Offline checks of every number quoted in README.md (uses the frozen CSVs only)."""
import numpy as np, pandas as pd
T=pd.read_csv('primary_times.csv'); S=pd.read_csv('season_offsets.csv')
C=pd.read_csv('control_times.csv'); G=pd.read_csv('gaia_offsets.csv',dtype={'season':str}).set_index('season')
def chis(g):
    n,t,w=g.cycle.values,g.t.values,1/g.err.values; out=[]
    for k in (2,3):
        A=np.vstack([n**i for i in range(k)]).T; c=np.linalg.lstsq(A*w[:,None],t*w,rcond=None)[0]
        out.append(((t-A@c)*w)**2); 
    return out,c
for src in ('cut','qlp'):
    (l,q),c=chis(T[T.source==src])
    print(f'{src}: N={len(l)} linear chi2={l.sum():.0f} quadratic chi2={q.sum():.0f}')
    assert l.sum()>10*q.sum()
    assert abs(2*c[2]/c[1]*86400*365.25-0.65)<0.05            # dP/dt ~0.65 s/yr
# Gaia 2017 timing agrees with the TESS-only quadratic prediction (+13.2 min)
g=G.loc['2017']; assert g.lo_min<13.2<g.hi_min, g
assert G.loc['2015'].lo_min>9                               # 2015: lower limit only
# secondary eclipses: season B early relative to A and C, like the primaries
for src in ('cut','qlp'):
    s=S[(S.source==src)].set_index(['kind','season']).offset_min
    for kind in ('primary','secondary'):
        assert s[kind,'B']<s[kind,'A']-1.5 and s[kind,'B']<s[kind,'C']-1.5, (src,kind)
# control binary: season means flat to 0.15 min
c=C[C.star=='ctl1']; n,t,w=c.cycle.values,c.t.values,1/c.err.values
A=np.vstack([np.ones_like(n),n]).T; r=(t-A@np.linalg.lstsq(A*w[:,None],t*w,rcond=None)[0])*1440
m=pd.Series(r).groupby(c.sector.map({10:'A',11:'A',37:'B',38:'B',64:'C',65:'C'}).values).mean()
print('control season means (min):',m.round(2).to_dict()); assert m.abs().max()<0.15
print('all checks passed')
