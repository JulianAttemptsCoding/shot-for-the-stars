"""Vet the uncatalogued long-period EBs: list every significant dip (time, depth) in the downloaded sectors, fit P for each eclipse type, and locate the deepest event on TESS cutout pixels.
Phases are relative to Gaia's companion-in-front (F) / behind (B) times."""
import sys,io,zipfile,requests,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
from astropy.io import fits; from astropy.wcs import WCS; from concurrent.futures import ThreadPoolExecutor
o=pd.read_csv('moonshot/selflens/eb_known.csv').set_index('source_id'); I=list(o.index[o.new]); T=pd.read_csv('moonshot/selflens/targets_back.csv').set_index('source_id')
def dips(g):
    r=T.loc[g]; W=max(r.T14_h/24*.85,.12); E=[]; seen=set()
    for c in ('back','front'):
        try: z=np.load(f'.moonshot-local/sl_{c}/{g}.npz')
        except Exception: continue
        for s in np.unique(z['sec']):
            if s in seen: continue
            seen.add(s); q=z['sec']==s; x,f=z['t'][q],z['f'][q]; C=np.arange(x[0]+.6*W,x[-1]-.6*W,1/36); D=np.full(len(C),np.nan)
            for k,tc in enumerate(C):
                i=abs(x-tc)<.3*W; b=(abs(x-tc)>.8*W)&(abs(x-tc)<2.2*W)
                if i.sum()<.5*.6*W*144 or b.sum()<.3*2.8*W*144: continue
                D[k]=1-np.mean(f[i])/np.median(f[b])
            if np.isfinite(D).sum()<20: continue
            sg=1.4826*np.nanmedian(abs(D-np.nanmedian(D)))+1e-6; V=D.copy()
            while np.nanmax(V)>max(8*sg,.0012):
                k=np.nanargmax(V); tc=C[k]; m=abs(x-tc)<.9*W; w=np.clip(1-f[m]/np.median(f[(abs(x-tc)>.8*W)&(abs(x-tc)<2.2*W)]),0,None); t0=(w*x[m]).sum()/w.sum() if w.sum()>0 else tc; E.append((t0,1e6*D[k],int(s),D[k]/sg)); V[abs(C-tc)<2*W]=np.nan
                if not np.isfinite(V).any(): break
    L=[]
    for t0,d,s,z in sorted(E):
        pf=((t0-r.Tfront)/r.period+.5)%1-.5; pb=((t0-r.Tback)/r.period+.5)%1-.5; k='F' if abs(pf)<abs(pb) else 'B'; L.append((k,pf if k=='F' else pb,t0,d,s,z))
    return L,W
def cut(g,ev,W):
    r=T.loc[g]; k,_,tc,_,s,_=ev
    try:
        zf=zipfile.ZipFile(io.BytesIO(requests.get(f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={r.ra}&dec={r.dec}&x=11&y=11&units=px&sector={s}',timeout=90).content)); H=fits.open(io.BytesIO(zf.read(zf.namelist()[0]))); d=H[1].data; t,f=d['TIME'],d['FLUX'].astype(float); q=np.isfinite(t)&(d['QUALITY']==0)&np.isfinite(f[:,5,5]); t,f=t[q],f[q]; f-=np.nanpercentile(f.reshape(len(f),-1),10,axis=1)[:,None,None]
        i=abs(t-tc)<.25*W; b=(abs(t-tc)>.8*W)&(abs(t-tc)<2*W); D=f[b].mean(0)-f[i].mean(0); M=f[b].mean(0); c=WCS(H[2].header).all_world2pix([[r.ra,r.dec]],0)[0]; Y,X=np.mgrid[:11,:11]; near=(abs(X-c[0])<2.6)&(abs(Y-c[1])<2.6)
        def cen(A): a=np.clip(A*near,0,None); a[a<.15*a.max()]=0; return (a*X).sum()/a.sum(),(a*Y).sum()/a.sum()
        cd,cm=cen(D),cen(M); iy,ix=np.unravel_index(np.argmax(D),D.shape); return f'dimming-target {21*np.hypot(cd[0]-c[0],cd[1]-c[1]):.0f}", dimming-starlight {21*np.hypot(cd[0]-cm[0],cd[1]-cm[1]):.0f}", global peak {21*np.hypot(ix-c[0],iy-c[1]):.0f}"'
    except Exception as e: return f'{type(e).__name__}'
def one(g):
    L,W=dips(g); r=T.loc[g]; out=f'{g} G {r.phot_g_mean_mag:.1f} P {r.period:.3f}+-{r.period_error:.3f} e {r.eccentricity:.2f} sT {r.sT:.2f} T14 {r.T14_h:.0f}h\n'
    row=dict(source_id=g)
    for k in 'FB':
        q=[l for l in L if l[0]==k and abs(l[1])*r.period<max(3*r.sT,1.)]; row['n'+k]=len(q)
        if q: d=np.array([l[3] for l in q]); row['d'+k]=np.median(d); t=np.array([l[2] for l in q]); n=np.round((t-t[0])/r.period); fit=''
        if q and len(q)>2 and len(set(n))>2: p=np.polyfit(n,t,1); row['P'+k]=p[0]; row['rms'+k]=24*np.std(t-np.polyval(p,n)); fit=f' P {p[0]:.4f} rms {row["rms"+k]:.1f}h'
        if q: out+=f'   {k}: n {len(q)} depths {[round(x/1000,1) for x in d][:8]} ppt off {np.median([l[1] for l in q])*r.period:+.2f} d{fit}\n'
    e=[l for l in L if abs(l[1])*r.period>=max(3*r.sT,1.)]; row['nother']=len(e); out+=f'   other dips: {[(round(l[1]*r.period,1),l[0],round(l[3]/1000,1),round(l[5])) for l in e][:6]}\n'
    q=[l for l in L if l not in e]
    if q: out+='   '+cut(g,max(q,key=lambda l:l[3]),W)
    return row,out
if __name__=='__main__':
    with ThreadPoolExecutor(6) as ex: R=list(ex.map(one,I))
    pd.DataFrame([r[0] for r in R]).to_csv('moonshot/selflens/eb_vet.csv',index=False); print('\n'.join(r[1] for r in R))
