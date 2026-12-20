"""Generate the disjoint primary list without consulting neighbor tables."""
from hashlib import sha256
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy import units as u

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[2]
SAMPLE=OUT/'centers.csv'
HASH=OUT/'centers.sha256'
EXCLUDE=['discovery/wide/primaries.csv','triples/targets.csv',
         'search/priority_targets.csv','discovery/wide/mass_targets.csv']


def previous():
    return set().union(*(set(pd.read_csv(ROOT/p,usecols=['source_id'],dtype=str).source_id)
                         for p in EXCLUDE))


def read():
    assert sha256(SAMPLE.read_bytes()).hexdigest()==HASH.read_text().strip()
    a=pd.read_csv(SAMPLE,dtype={'source_id':str})
    assert len(a)==a.source_id.nunique()==160 and not previous().intersection(a.source_id)
    assert a.source_id.str.fullmatch('[0-9]+').all()
    r=SkyCoord(a.ra,a.dec,unit='deg').separation(SkyCoord(a.ora,a.odec,unit='deg'))
    np.testing.assert_allclose(r.arcsec,120,atol=1e-6,rtol=0)
    return a


def freeze():
    path=ROOT/'search/groups/probe_dec17.csv'
    assert sha256(path.read_bytes()).hexdigest()=='09b7342807760c33d96bed911b0cee083a55541222182464a9836e524e4c7f11'
    a=pd.read_csv(path,dtype={'source_id':str})
    b=SkyCoord(a.ra,a.dec,unit='deg').galactic.b.deg
    keep=(abs(b)>12)&(a.parallax>1)&~a.source_id.isin(previous())
    pool=a[keep].dropna(subset=['center_of_mass_velocity_error']).sort_values(
        ['center_of_mass_velocity_error','source_id']).drop_duplicates('source_id')
    x=pool.head(160).copy()
    off=SkyCoord(x.ra,x.dec,unit='deg').directional_offset_by(
        np.random.default_rng(181226).uniform(0,360,len(x))*u.deg,120*u.arcsec)
    x['ora'],x['odec']=off.ra.deg,off.dec.deg
    assert len(x)==160
    x.to_csv(SAMPLE,mode='x',index=False,lineterminator='\n')
    with HASH.open('x') as f:
        print(sha256(SAMPLE.read_bytes()).hexdigest(),file=f)
    print('parent, eligible, frozen, digest',len(a),len(pool),len(read()),HASH.read_text())


if __name__=='__main__':
    freeze()
