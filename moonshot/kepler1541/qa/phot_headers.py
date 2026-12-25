"""Crowding and aperture metadata of every light-curve file -> phot_crowding.csv"""
import sys,os,glob,re; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
from astropy.io import fits
from phot_config import T,SCR,QA
R=[]
for k in T:
    for f in sorted(glob.glob(f'{SCR}/lc/{k}/*.fits')):
        b=os.path.basename(f); h=fits.open(f); p=h[0].header; x=h[1].header; cols=[c.name for c in h[1].columns] if hasattr(h[1],'columns') else []
        pipe=next((n for n in ('kepseismic','eleanor','qlp','t16','tars','tasoc','tess-spoc','tglc') if n in b),'SPOC-2min' if '_lc.fits' in b and b.startswith('tess') else 'Kepler')
        s=re.search(r's(\d{4})',b); q=p.get('QUARTER'); r=dict(sys=k,pipe=pipe,sector=int(s.group(1)) if s else q,file=b,CROWDSAP=x.get('CROWDSAP'),FLFRCSAP=x.get('FLFRCSAP'),n=len(h[1].data),cols=' '.join(cols))
        for e in h[1:]:
            for c in ('CROWDSAP','FLFRCSAP','NPIXSAP','CONTAMRT','CDPP','BESTAP','PSF_ERR','APER_ERR','CONTAM','SCALE'):
                if c in e.header and c not in r: r[c]=e.header[c]
        R.append(r)
d=pd.DataFrame(R); d.to_csv(SCR+'/headers.csv',index=False)
for (k,p),g in d.groupby(['sys','pipe'],sort=False): print(k,p,[(a,None if c is None or c!=c else round(c,4),None if f is None or f!=f else round(f,3)) for a,c,f in zip(g.sector,g.CROWDSAP,g.FLFRCSAP)]); print('      ',g.cols.iloc[0][:200])
d[d.CROWDSAP.notna()][['sys','pipe','sector','CROWDSAP','FLFRCSAP']].to_csv(QA+'/phot_crowding.csv',index=False)
