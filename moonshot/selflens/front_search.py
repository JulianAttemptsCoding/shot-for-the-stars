"""Eclipses near companion-in-front (F) for the wide SB1 sample. A dip counts if >max(8 sigma, 1,200 ppm) with sigma = MAD of the same statistic over the sector, within max(3 sT,0.4 d) of the prediction.
False-alarm control: the same test at an equal window displaced by +4 to +9 d (null). usage: front_search.py cache out.csv"""
import sys,os,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
from concurrent.futures import ProcessPoolExecutor
C=sys.argv[1]; T=pd.read_csv('moonshot/selflens/targets_front.csv').set_index('source_id')
def one(g):
    try: z=np.load(f'{C}/{g}.npz')
    except Exception: return
    if len(z['t'])<200 or g not in T.index: return
    r=T.loc[g]; W=max(r.T14_h/24*.85,.12); win=max(3*r.sT,.4); H,N=[],[]; cov=0
    for s in np.unique(z['sec']):
        q=z['sec']==s; x,f=z['t'][q],z['f'][q]; o=np.argsort(x); x,f=x[o],f[o]; cs=np.r_[0,np.cumsum(f)]; c=np.arange(x[0]+.5*W,x[-1]-.5*W,1/48)
        def mean(a,b): i,j=np.searchsorted(x,c+a),np.searchsorted(x,c+b); n=j-i; return np.where(n>0,(cs[j]-cs[i])/np.maximum(n,1),np.nan),n
        m,n=mean(-.3*W,.3*W); l,nl=mean(-2*W,-.75*W); u,nu=mean(.75*W,2*W); full=W*144; ok=(n>.15*full)&((nl>.3*full)|(nu>.3*full)); base=np.where((nl>.3*full)&(nu>.3*full),(l+u)/2,np.where(nl>nu,l,u)); two=(nl>.3*full)&(nu>.3*full); D=np.where(ok,1-m/base,np.nan)
        if np.isfinite(D).sum()<30: continue
        sg=1.4826*np.nanmedian(abs(D-np.nanmedian(D)))+1e-6; ph=(c-r.Tfront+r.period/2)%r.period-r.period/2
        for off,out in ((0,H),(4+win/2,N),(-4-win/2,N)):
            k=np.abs(ph-off)<win
            if not (k&np.isfinite(D)).any(): continue
            if off==0: cov+=1
            i=np.nanargmax(np.where(k,D,np.nan)); out.append((c[i],1e6*D[i],D[i]/sg,ph[i],int(s),bool(two[i])))
    sig=lambda E:[e for e in E if e[2]>8 and e[1]>1200 and e[5]]; h,n=sig(H),sig(N); d=np.array([e[1] for e in h]) if h else np.array([np.nan])
    ts=np.array([e[0] for e in h]); con=np.nan
    if len(h)>1: k=np.round((ts-ts[0])/r.period); con=24*np.std(ts-ts[0]-k*r.period)
    return dict(source_id=g,G=r.phot_g_mean_mag,bp_rp=r.bp_rp,P=r.period,e=r.eccentricity,M1=r.mass_flame,R1=r.radius_flame,m2=r.m2min,sT=r.sT,T14=r.T14_h,ptr=r.ptr,ncov=cov,nhit=len(h),depth=np.median(d),dspread=(np.ptp(d)/np.median(d) if len(d)>1 else np.nan),zmax=max([e[2] for e in h],default=np.nan),shift=np.median([e[3] for e in h]) if h else np.nan,scatter_h=con,nnull=len(n),null2=len(n)>1 and np.ptp([e[1] for e in n])<.4*np.median([e[1] for e in n]),events=str([(round(float(e[0]),2),int(e[1]),e[4]) for e in h][:6]))
if __name__=='__main__':
    I=[int(f[:-4]) for f in os.listdir(C) if f.endswith('.npz')]
    with ProcessPoolExecutor(3) as ex: d=pd.DataFrame([x for x in ex.map(one,I,chunksize=32) if x])
    d['good']=(d.nhit>1)&(d.dspread<.4)&(d.nhit>=.6*d.ncov); d['single']=(d.nhit==1)&(d.ncov==1)&(d.depth>5000)&(d.zmax>15); d.to_csv(sys.argv[2],index=False); print('stars',len(d),'covered',(d.ncov>0).sum(),'sum ptr of covered %.0f'%d.ptr[d.ncov>0].sum(),'| repeat eclipses',d.good.sum(),'(same test off-phase:',int(d.null2.sum()),') single',d.single.sum()); pd.set_option('display.width',240,'display.max_colwidth',80); q=d[(d.good|d.single)&(d.m2<.3)].sort_values('m2'); print('m2<0.3:',len(q)); print(q.head(45)[['source_id','G','P','e','M1','R1','m2','ncov','nhit','depth','dspread','zmax','shift','scatter_h','events']].round(2).to_string(index=False))
