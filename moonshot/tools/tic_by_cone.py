"""Gaia ID -> TIC by cone search (indexed, ~1 s each, threaded) instead of the slow GAIA-column query. Accepts a TIC row only if its GAIA id
matches; else the nearest within 3" with |Tmag - G| < 1.6. usage: tic_by_cone.py targets.csv ids.txt out_ticmap.csv [max_seconds]"""
import sys,json,time,threading,requests,os,pandas as pd,numpy as np
from concurrent.futures import ThreadPoolExecutor
t=pd.read_csv(sys.argv[1]).set_index('source_id'); I=[int(x) for x in open(sys.argv[2]).read().split(',')]; out=sys.argv[3]; lim=float(sys.argv[4]) if len(sys.argv)>4 else 1e9; t0=time.time(); lock=threading.Lock()
os.makedirs(os.path.dirname(out),exist_ok=True); done=set(pd.read_csv(out).gaia) if os.path.exists(out) else set()
if not done: open(out,'w').write('gaia,tic,ra,dec\n')
S=requests.Session(); st=[0,0,0]
def one(g):
    if time.time()-t0>lim: return
    r=t.loc[g]
    for _ in range(2):
        try:
            d=S.post('https://mast.stsci.edu/api/v0/invoke',data={'request':json.dumps({'service':'Mast.Catalogs.Tic.Cone','params':{'ra':r.ra,'dec':r.dec,'radius':.0025},'format':'json'})},timeout=40).json().get('data') or []
            m=[x for x in d if str(x.get('GAIA'))==str(g)]; k=0
            if not m: m=sorted([x for x in d if (x.get('dstArcSec') or 9)<3 and x.get('Tmag') and abs(x['Tmag']-r.phot_g_mean_mag)<1.6],key=lambda x:x['dstArcSec']); k=1
            if m:
                with lock: open(out,'a').write(f"{g},{m[0]['ID']},{m[0]['ra']},{m[0]['dec']}\n"); st[k]+=1
            else: st[2]+=1
            return
        except Exception: pass
with ThreadPoolExecutor(12) as ex: list(ex.map(one,[g for g in I if g not in done]))
print('by id',st[0],'by position',st[1],'none',st[2],'sec',round(time.time()-t0))
