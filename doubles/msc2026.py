from pathlib import Path
import requests,hashlib,tarfile
root=Path(__file__).resolve().parent
path=root.parent/'search/groups/newmsc-20260619.tar.gz'
url='http://www.ctio.noirlab.edu/~atokovin/stars/'+path.name
if not path.exists():
 r=requests.get(url,timeout=30);r.raise_for_status()
 assert r.content[:2]==b'\x1f\x8b'
 path.write_bytes(r.content)
assert hashlib.sha256(path.read_bytes()).hexdigest()=='4471cfba7c84e9c604083c87e729cad96eb72b0813259ef8097aad136780d535'

import pandas as pd
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.time import Time
import astropy.units as u

with tarfile.open(path,'r:gz') as z:
    tables={n:z.extractfile(n).read().decode('latin1') for n in
            ['comp.tsv','sys.tsv','notes.tsv','orb.tsv']}
rows=[l.split('|') for l in tables['comp.tsv'].splitlines() if l.strip()]
coords=SkyCoord([float(l[1]) for l in rows],[float(l[2]) for l in rows],unit='deg')
text='\n'.join(tables.values())
print(len(rows),'components',len(set(l[0] for l in rows)),'system keys')
castor=SkyCoord('07h34m35.87s','+31d53m17.8s')
assert castor.separation(coords).arcsec.min()<3
targets=pd.read_csv(root.parent/'triples/targets.csv')
_,distance,_=SkyCoord(targets.ra,targets.dec,unit='deg').match_to_catalog_sky(coords)
print('parent sample within 10 arcsec:',sum(distance.arcsec<10))
stars=pd.read_csv(root/'cache/stars.csv').set_index('source_id')
out=[]
for pair in pd.read_csv(root/'pairs.csv',dtype={'m2a':str,'m2b':str}).itertuples():
    for sid,alias in [(pair.A,pair.m2a),(pair.B,pair.m2b)]:
        r=stars.loc[sid]
        a=SkyCoord(r.ra*u.deg,r.dec*u.deg,pm_ra_cosdec=r.pmra*u.mas/u.yr,
                   pm_dec=r.pmdec*u.mas/u.yr,distance=1000/r.parallax*u.pc,
                   obstime=Time(r.ref_epoch,format='jyear'))
        b=a.apply_space_motion(new_obstime=Time('J2000'))
        d=b.separation(coords).arcsec
        idx=d.argmin()
        # Cross-check great-circle distance with chord length.
        xyz=coords.cartesian.xyz.value
        chord=np.linalg.norm(xyz-b.cartesian.xyz.value[:,None]/b.cartesian.norm().value,axis=0)
        assert np.isclose(np.rad2deg(2*np.arcsin(chord.min()/2))*3600,d[idx])
        out.append(dict(field=pair.wds,gaia=sid,nearest_msc=rows[idx][0],
            nearest_arcsec=round(d[idx],3),within_120=int((d<=120).sum()),
            coord_label_hit=pair.wds in text,gaia_hit=str(sid) in text,
            mass_hit=alias in text if isinstance(alias,str) else None))
df=pd.DataFrame(out)
assert len(df)==12
df.to_csv(root/'msc2026.csv',index=False,lineterminator='\n')
print(df.to_string(index=False))
