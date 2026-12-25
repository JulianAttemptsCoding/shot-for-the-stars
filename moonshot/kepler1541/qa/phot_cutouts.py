"""TESScut pixel stamps (13x13) for TIC 238067278 and CTOI 290048573, the nearest TESS PRF model for each, and the Kepler pipeline's own offset of the dip of Kepler-1541. -> SCR/cut"""
import sys,os,io,re,zipfile,time,requests,numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from astropy.io import fits; from concurrent.futures import ThreadPoolExecutor; import pandas as pd
from phot_config import SCR
os.makedirs(SCR+'/cut',exist_ok=True); g=lambda u,**k: requests.get(u,timeout=170,**k)
def one(a):
    k,ra,de,s=a; o=f'{SCR}/cut/{k}_s{s:04d}.fits'
    if not os.path.exists(o):
        for i in range(3):
            try:
                z=zipfile.ZipFile(io.BytesIO(g(f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra}&dec={de}&x=13&y=13&units=px&sector={s}').content)); open(o,'wb').write(z.read(z.namelist()[0])); break
            except Exception as e: err=str(e)[:80]; time.sleep(3)
        else: return a,err
    h=fits.open(o); p=h[0].header; x=h[1].header; cam,ccd=p['CAMERA'],p['CCD']; col,row=x['1CRV4P']+6,x['2CRV4P']+6
    q=f'{SCR}/cut/{k}_s{s:04d}_prf.fits'
    if not os.path.exists(q):
        d='start_s0001' if s<4 else 'start_s0004'; u=f'https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/{d}/cam{cam}_ccd{ccd}/'; L=sorted(set(re.findall(r'tess\d+-prf-\d-\d-row(\d+)-col(\d+)\.fits',g(u).text))); f=sorted(set(re.findall(r'(tess\d+-prf-\d-\d-row\d+-col\d+\.fits)',g(u).text))); b=min(f,key=lambda n:np.hypot(*(np.array(list(map(int,re.findall(r'row(\d+)-col(\d+)',n)[0])))-[row,col]))); open(q,'wb').write(g(u+b).content)
    return a,f'cam{cam} ccd{ccd} col {col} row {row} frames {len(h[1].data)}'
J=[]
for k,ra,de in (('TIC-238067278',104.29619,-51.91037),('CTOI-290048573',319.189064,-25.787227)):
    r=g(f'https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={ra}&dec={de}').json()['results']; J+=[(k,ra,de,int(x['sector'])) for x in r if int(x['sector'])<200]
with ThreadPoolExecutor(5) as ex:
    for a,m in ex.map(one,J): print(a[0],a[3],m,flush=True)
t=g("https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=select+kepoi_name,koi_disposition,koi_depth,koi_depth_err1,koi_duration,koi_duration_err1,koi_model_snr,koi_impact,koi_num_transits,koi_dicco_msky,koi_dicco_msky_err,koi_dikco_msky,koi_dikco_msky_err,koi_fwm_stat_sig,koi_max_mult_ev,koi_srad,koi_smass,koi_steff,koi_kepmag+from+cumulative+where+kepoi_name='K04024.01'&format=csv").text; open(SCR+'/cut/koi.csv','w').write(t); print(t)
