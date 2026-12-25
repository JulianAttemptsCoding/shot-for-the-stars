"""Neighbours of the six targets: TIC v8.2 (TESS mags) and Gaia DR4 (deeper, G/BP/RP) within 2.5 arcmin -> SCR/nbr_*.csv, phot_neighbours.csv (within 60 arcsec)"""
import sys,os,io,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,pandas as pd,requests,warnings; warnings.filterwarnings('ignore')
from concurrent.futures import ThreadPoolExecutor
from astroquery.mast import Catalogs
from phot_config import T,SCR,QA
def tap(q):
    for k in range(4):
        try:
            x=requests.post('https://gea.esac.esa.int/tap-server/tap/sync',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=170)
            if x.status_code==200: return pd.read_csv(io.StringIO(x.text))
            err=x.text[:300]
        except Exception as e: err=str(e)[:200]
        time.sleep(4)
    raise RuntimeError(err)
def one(k):
    c=T[k]; g=tap(f"SELECT * FROM gaiadr4.gaia_source WHERE source_id={c['gaia']}"); g.columns=[x.lower() for x in g.columns]
    ra,de=float(g.ra[0]),float(g.dec[0]); g.to_csv(f'{SCR}/gaia_{k}.csv',index=False)
    n=tap(f"SELECT * FROM gaiadr4.gaia_source WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{de},{150/3600}))=1"); n.columns=[x.lower() for x in n.columns]
    n['sep']=3600*np.hypot((n.ra-ra)*np.cos(np.radians(de)),n.dec-de); n['pa']=np.degrees(np.arctan2((n.ra-ra)*np.cos(np.radians(de)),n.dec-de))%360; n=n.sort_values('sep'); n.to_csv(f'{SCR}/nbr_gaia_{k}.csv',index=False)
    for a in range(4):
        try: t=Catalogs.query_region(f'{ra} {de}',radius=150/3600,catalog='TIC').to_pandas(); break
        except Exception as e: t=None; time.sleep(4)
    if t is not None: t.to_csv(f'{SCR}/nbr_tic_{k}.csv',index=False)
    return k,g,n,t
with ThreadPoolExecutor(2) as ex: R=list(ex.map(one,T))
O=[]
for k,g,n,t in R:
    mg=[c for c in n.columns if 'mag' in c][:12]
    print('==',k,'Gaia DR4 within 150 arcsec:',len(n),'TIC',None if t is None else len(t),'| ra dec %.6f %.6f plx %.4f+-%.4f ruwe %s'%(g.ra[0],g.dec[0],g.parallax[0],g.parallax_error[0],g.get('ruwe',pd.Series([np.nan]))[0]))
    G='phot_g_mean_mag'; b='phot_bp_mean_mag'; r='phot_rp_mean_mag'; ref=n.iloc[0]
    for _,q in n[n.sep<62].iterrows(): O.append(dict(sys=k,source_id=int(q.source_id),sep=q.sep,pa=q.pa,G=q.get(G),BP=q.get(b),RP=q.get(r),flux_ratio_RP=10**(-.4*(q.get(r)-ref[r])) if pd.notna(q.get(r)) else np.nan,flux_ratio_G=10**(-.4*(q.get(G)-ref[G]))))
    if t is not None:
        tt=t[['ID','GAIA','dstArcSec','Tmag','contratio','numcont','disposition','Teff','rad','mass','GAIAmag','objType']].sort_values('dstArcSec'); print(tt[tt.dstArcSec<62].to_string(index=False))
d=pd.DataFrame(O); d.to_csv(QA+'/phot_neighbours.csv',index=False,float_format='%.5f'); print(d.to_string())
