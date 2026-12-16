"""Offline checks of the claims in the manuscript (uses pairs.csv and cache/)."""
import numpy as np, pandas as pd, glob
R=pd.read_csv('pairs.csv')
assert len(R)==6
assert (R.dplx_sigma.abs()<2.1).all()                       # parallaxes agree within 2.1 sigma
assert (R.vt<R.vesc).all()                                  # every Delta v_t below v_esc
assert R.vt.between(0.15,1.40).all() and R.rho.between(1.5,12.7).all()
assert R.s_au.between(790,8800).all() and R.dist_pc.between(510,1360).all()
rv=R.dropna(subset=['drv']); assert len(rv)==3 and ((rv.drv/rv.edrv).abs()<2.1).all()
assert (R.p_chance<0.01).all()
M=R.dropna(subset=['rho2']); assert len(M)==4 and ((M.rho-M.rho2).abs()<0.14).all() and ((M.theta-M.theta2).abs()<0.75).all()
# none of the pairs is in WDS, El-Badry et al. 2021, or SUPERWIDE (VizieR cones, positive controls checked in README)
for f in glob.glob('cache/wds_*.tsv')+glob.glob('cache/superwide*.tsv'):
    assert not [l for l in open(f) if l.strip() and not l.startswith('#')], f
for f in glob.glob('cache/elbadry_*.tsv'):
    rows=[l.split('\t') for l in open(f) if l.strip() and not l.startswith('#')][3:]
    ids={x for r in rows for x in r[4:6]}
    assert not ids & set(R.A.astype(str)) | ids & set(R.B.astype(str)), f
print('all manuscript checks passed:',', '.join(R.wds))
