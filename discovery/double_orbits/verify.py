"""Check bin completeness, exact IDs, independent angular match, and prior overlap."""
from pathlib import Path
import re
import zipfile
import io
import json
import hashlib
import requests
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord,search_around_sky
import astropy.units as u
from gaia_export import ROOT,get
from pairs import RMAX, inject

def publication():
    path=ROOT/'q7_zenodo_v1.zip'
    if not path.exists():
        r=requests.get('https://zenodo.org/records/25134536/files/q7_zenodo_v1.zip?download=1',timeout=60)
        r.raise_for_status()
        path.write_bytes(r.content)
    assert hashlib.md5(path.read_bytes()).hexdigest()=='3724e4008ea894d2c38a3e552d48f666'
    with zipfile.ZipFile(path) as archive:
        lit=pd.read_csv(io.BytesIO(archive.read('data/q7_candidates_925.csv')),dtype=str)
    assert len(lit)==925
    return set(tuple(sorted(pair)) for pair in zip(lit.sid1,lit.sid2))

def validate():
    assert inject()
    info=json.loads((ROOT/'input.json').read_text())
    prev=0
    for rec in info['regions']:
        lo,hi=map(int,re.search(r'AND b.source_id>=(\d+) AND b.source_id<(\d+)',rec['query']).groups())
        assert prev==lo and lo<hi
        prev=hi
    assert prev==6917529027641081856
    raw=get()
    assert raw.source_id.str.fullmatch('[0-9]{1,19}').all()
    df=raw[~raw.source_id.duplicated(False)].sort_values('source_id').reset_index(drop=True)
    assert np.isfinite(df[['ra','dec','parallax','pmra','pmdec','center_of_mass_velocity','parallax_error']]).all().all()
    coords=SkyCoord(df.ra,df.dec,unit='deg')
    i,j,sep,_=search_around_sky(coords,coords,RMAX*u.arcsec)
    keys={(df.source_id.iat[int(a)],df.source_id.iat[int(b)]):d for a,b,d in zip(i,j,sep.arcsec) if a<b}
    out=pd.read_csv(ROOT/'all_close.csv.gz',dtype={'source1':str,'source2':str})
    pairs=list(zip(out.source1,out.source2))
    assert len(out)==len(keys) and set(pairs)==keys.keys()
    d=np.array([keys[k] for k in pairs])
    error=float(np.max(np.abs(d-out.sep)))
    assert error<1e-6
    joined=out[out.relaxed].copy()
    pub=publication()
    both=set(x for p in pub for x in p)
    joined['published925']=[k in pub for k in zip(joined.source1,joined.source2)]
    joined['component925']=joined.source1.isin(both)|joined.source2.isin(both)
    joined.to_csv(ROOT/'compared.csv',index=False)
    summary=dict(regions=len(info['regions']),unique=len(df),dupe_rows=len(raw)-len(df),sphere_pairs=len(keys),
       max_difference_arcsec=error,relaxed=len(joined),nominal=int(joined.nominal.sum()),prior_targets=int(joined.prior_search.sum()),
       in925=int(joined.published925.sum()),any_component925=int(joined.component925.sum()))
    (ROOT/'qa.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(summary)
if __name__=='__main__':
    validate()
