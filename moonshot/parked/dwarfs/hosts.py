"""For each nearby host: fraction of the area inside 300 kpc (projected) with >=2 passes in g and in r, in DR11-south, DR10-south and DR9-north, median 5-sigma depth and E(B-V).
in: SCRATCH bricks.npz, neargal.tdat.gz (UNGC, HEASARC copy)   out: hosts.csv"""
import numpy as np,pandas as pd,gzip,sys
S=sys.argv[1]; RP=300.
L=gzip.open(f'{S}/cat/neargal.tdat.gz','rt',encoding='latin1').read().split('\n')
cols=[l.split('=')[1].split() for l in L if l.startswith('line[1]')][0]
i=L.index('<DATA>'); rows=[l.split('|')[:len(cols)] for l in L[i+1:] if '|' in l]
u=pd.DataFrame(rows,columns=cols)
for c in 'ra dec bii distance abs_bmag log_ks_luminosity radial_velocity tidal_index_1 bmag_gal_extinction major_axis'.split(): u[c]=pd.to_numeric(u[c],errors='coerce')
u.to_csv(f'{S}/cat/ungc.csv',index=False)
B=np.load(f'{S}/bricks/bricks.npz',allow_pickle=True)
def vec(r,d): r,d=np.radians(r),np.radians(d); return np.stack([np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)],-1)
from scipy.spatial import cKDTree
T={k:cKDTree(vec(B[k+'_ra'],B[k+'_dec'])) for k in('dr9n','dr10s','dr11s')}
h=u[(u.distance>1.2)&(u.distance<14)&(u.log_ks_luminosity>9.0)].copy()
o=[]
for r in h.itertuples():
    th=np.degrees(RP/1000/r.distance); area=2*np.pi*(1-np.cos(np.radians(th)))*(180/np.pi)**2; v=vec(r.ra,r.dec); d=dict(name=r.name,ra=r.ra,dec=r.dec,b=r.bii,D=r.distance,MB=r.abs_bmag,logLK=r.log_ks_luminosity,TI=r.tidal_index_1,rad_deg=round(th,2),area=round(area,1))
    for k in T:
        j=np.array(T[k].query_ball_point(v,2*np.sin(np.radians(th)/2)),dtype=int); 
        if len(j)==0: d[k+'_cov']=d[k+'_cov1']=0.; continue
        a=0.0625*np.ones(len(j)); g=B[k+'_nexp_g'][j]; rr=B[k+'_nexp_r'][j]; d[k+'_cov']=round(min(1,a[(g>=2)&(rr>=2)].sum()/area),2); d[k+'_cov1']=round(min(1,a[(g>=1)&(rr>=1)].sum()/area),2)
        if k=='dr11s':
            m=(g>=1)&(rr>=1); d['nexp_g']=np.median(g[m]) if m.any() else 0; d['depth_g']=round(float(np.median(B[k+'_galdepth_g'][j][m])),2) if m.any() else 0; d['ebv']=round(float(np.median(B[k+'_ebv'][j])),3)
            q=d.get('dr10s_cov',0)
    o.append(d)
o=pd.DataFrame(o); o['gain']=(o.dr11s_cov-np.maximum(o.dr10s_cov,o.dr9n_cov)).round(2); o.to_csv(f'{S}/cat/hosts_all.csv',index=False)
pd.set_option('display.width',230); pd.set_option('display.max_rows',400); pd.set_option('display.max_columns',30)
print(o[(o.dr11s_cov1>.4)&(o.gain>.1)].sort_values('gain',ascending=False).to_string(index=False))
print(len(o),'hosts')
