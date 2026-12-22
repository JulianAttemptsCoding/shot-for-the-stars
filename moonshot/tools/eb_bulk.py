"""Bulk cone match (20") of many positions against EB catalogues at the VizieR CfA mirror: one POST per catalogue and chunk, with that catalogue's positive control in EVERY chunk.
usage: eb_bulk.py list.csv(source_id,ra,dec) out.csv"""
import sys,time,requests,numpy as np,pandas as pd
CT={'J/ApJS/258/16':(175.108298759065,-6.102530195887),'I/358/veb':(104.327332776358,55.6402717589827),'J/ApJS/279/50':(219.00555469,-27.56944137),'J/A+A/691/A242':(2.0323353901565,-47.7814680378785),'I/358/vclassre':(104.8163783044329,55.9602641593867),'B/vsx/vsx':(47.04221,40.95565)}
d=pd.read_csv(sys.argv[1]); o=pd.DataFrame(index=d.source_id)
def q(cat,ra,de):
    body='\n'.join(f'{a:.6f} {b:+.6f}' for a,b in zip(ra,de))
    for k in range(4):
        try:
            x=requests.post('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',data=f'-source={cat}\n-c.rs=20\n-out.max=5000\n-out.add=_RAJ2000,_DEJ2000\n-c=<<====L\n{body}\n====L\n',timeout=100); L=[l.split('\t') for l in x.text.splitlines() if l and l[0]!='#']; r=[]
            for l in L:
                try: r.append((float(l[0]),float(l[1])))
                except Exception: pass
            return np.array(r).reshape(-1,2)
        except Exception as e: time.sleep(3)
    return None
for cat,(cr,cd) in CT.items():
    hit=np.zeros(len(d),bool); good=np.zeros(len(d),bool)
    for s in range(0,len(d),80):
        ra=np.r_[d.ra[s:s+80],cr]; de=np.r_[d.dec[s:s+80],cd]; r=q(cat,ra,de)
        if r is None or not len(r): continue
        near=np.array([(np.hypot((r[:,0]-a)*np.cos(np.radians(b)),r[:,1]-b)*3600).min()<20.5 for a,b in zip(ra,de)]); good[s:s+80]=near[-1]; hit[s:s+80]=near[:-1]
    o[cat]=np.where(good,hit.astype(float),np.nan); print(cat,'control ok for',int(good.sum()),'of',len(d),'| matches',int((hit&good).sum()),flush=True)
o.to_csv(sys.argv[2])
