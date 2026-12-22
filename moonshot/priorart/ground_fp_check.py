"""Ground-based transit-survey false-positive and variable-star catalogues the first check missed: 20" cones via the CfA VizieR mirror, one bulk request per catalogue.
Every request also carries positions drawn from the catalogue itself (control: they must come back)."""
import requests,pandas as pd,numpy as np
from concurrent.futures import ThreadPoolExecutor
from astropy.coordinates import SkyCoord; import astropy.units as u
C={'J/MNRAS/488/4905':'SuperWASP FP','J/AJ/156/234':'KELT FP','J/A%2BA/608/A129':'EBLM IV','J/AJ/156/241':'ATLAS var','II/366':'ASAS-SN var','J/ApJS/249/18':'ZTF var','J/ApJS/237/28':'WISE var'}
s=pd.read_csv('moonshot/priorart/simbad.csv'); t=pd.read_csv('moonshot/selflens/targets_front.csv').set_index('source_id'); v=pd.read_csv('moonshot/selflens/front_final.csv')
L=[(str(g),t.ra[g],t.dec[g]) for g in v.source_id]
import re,json
def tic(x):
    b={'service':'Mast.Catalogs.Filtered.Tic','format':'json','params':{'columns':'*','filters':[{'paramName':'ID','values':[str(x)]}]}}; j=requests.post('https://mast.stsci.edu/api/v0/invoke',data={'request':json.dumps(b)},timeout=30).json()['data'][0]; return j['ra'],j['dec']
T=pd.read_csv('moonshot/gaia_transits/data/toi.txt',sep='|',low_memory=False); W={'TOI-5761':428703516,'CTOI290048573':290048573,'TIC238067278':238067278,**{f'TOI-{n}':int(T[T.TOI==n+.01]['TIC ID'].iloc[0]) for n in (5307,6493)}}
with ThreadPoolExecutor(5) as ex: L+=[(n,*p) for n,p in zip(W,ex.map(tic,W.values()))]
def post(b): return requests.post('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',data=b.encode(),timeout=90).text
def tables(x):
    out=[];cur=[]
    for l in x.splitlines():
        if l.startswith('#') or not l.strip():
            if len(cur)>3: out.append(cur)
            cur=[]; continue
        cur.append(l.split('\t'))
    if len(cur)>3: out.append(cur)
    return [pd.DataFrame([r for r in c[3:] if len(r)==len(c[0])],columns=[h.strip() for h in c[0]]) for c in out]
def one(cat):
    try:
        ctl=[d for d in tables(post(f'-source={cat}\n-out.max=3\n-out=_RAJ2000\n-out=_DEJ2000\n')) if '_RAJ2000' in d]; ctl=[(float(a),float(b)) for a,b in zip(ctl[0]._RAJ2000,ctl[0]._DEJ2000)][:3]
        pos=[(a,b) for _,a,b in L]+ctl; r=[d for d in tables(post(f'-source={cat}\n-c.rs=20\n-out.max=2000\n-out.add=_RAJ2000,_DEJ2000\n-out=**\n-c=<<====L\n'+'\n'.join(f'{a:.6f} {b:+.6f}' for a,b in pos)+'\n====L\n')) if '_RAJ2000' in d]
        if not r: return C[cat],'NO ROWS (invalid)'
        H=[]; ok=0
        for d in r:
            k=SkyCoord(d._RAJ2000.astype(float).values*u.deg,d._DEJ2000.astype(float).values*u.deg)
            for i,(a,b) in enumerate(pos):
                m=np.where(k.separation(SkyCoord(a*u.deg,b*u.deg)).arcsec<21)[0]
                if len(m) and i>=len(L): ok+=1
                elif len(m): H.append((L[i][0],{c:str(d.iloc[m[0]][c]).strip() for c in d if re.match(r'(Per|Flag|Type|Class|Comments|Mult|Prob|SWASP|KELT|EBLM|ID|Disp)',c)}))
        return C[cat],f'controls {ok}/{len(ctl)}',H
    except Exception as e: return C[cat],'FAILED '+repr(e)[:120]
with ThreadPoolExecutor(3) as ex:
    for r in ex.map(one,C): print(r[0],r[1]); [print('   ',*h) for h in (r[2] if len(r)>2 else [])]
