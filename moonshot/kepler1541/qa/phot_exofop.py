"""Download the public observer files (notes, reports, measurement tables, light-curve plots) of TOI-5761, TOI-5307, TOI-6493 from ExoFOP -> SCR/exofop/<tic>/"""
import json,os,sys,time,requests; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from phot_config import SCR
from concurrent.futures import ThreadPoolExecutor
J=[]
for t in (428703516,369477998,445522339):
    d=json.load(open(f'{SCR}/exofop/{t}.json',encoding='utf-8')); os.makedirs(f'{SCR}/exofop/{t}',exist_ok=True)
    for f in d['files']:
        n=f['fname']; l=n.lower()
        if any(x in l for x in ('notes','report','measurements','subset.dat','lightcurve.p','transit_fit','neb-table')) and not l.endswith(('.zip','.plotcfg.zip')): J.append((t,f['fid'],n))
def dl(a):
    t,i,n=a; o=f'{SCR}/exofop/{t}/{n}'
    if os.path.exists(o) and os.path.getsize(o)>50: return a,'have'
    for k in range(3):
        try:
            x=requests.get(f'https://exofop.ipac.caltech.edu/tess/get_file.php?id={i}',timeout=90)
            if x.status_code==200: open(o,'wb').write(x.content); return a,len(x.content)
            e=x.status_code
        except Exception as z: e=str(z)[:60]
        time.sleep(2)
    return a,e
with ThreadPoolExecutor(3) as ex:
    for a,s in ex.map(dl,J): print(a[0],a[2],s)
