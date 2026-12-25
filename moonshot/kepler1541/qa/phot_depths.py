"""Depth of every dip and the combined depth at phase 0, the same at phase 0.5 and at off-eclipse control phases (whose scatter is the error), for several
reductions, baselines and event cuts; odd/even; scan of phases 0.40-0.60; injection test. usage: phot_depths.py SYSTEM -> phot_events_<sys>.csv, SCR/depth_<sys>.pkl"""
import sys,os,itertools,pickle; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from phot_lib import *; import pandas as pd
from phot_config import QA
k=sys.argv[1]; e=pd.read_csv(QA+'/phot_ephem.csv').set_index('sys').loc[k]; P,T0,T14=e.P,e['T0'],e.T14_h/24; tau=max(e.ingress_min,2)/1440
def prf(star='f'):
    z=np.load(f'{SCR}/prf_{k}.npz'); o={}
    for s in sorted({int(a[1:].split('_')[0]) for a in z.files}):
        t,f,q=z[f's{s}_t'],z[f's{s}_{star}'],z[f's{s}_q']; m=np.median(f[q==0]); g=(f>.5*m)&(f<1.5*m); o[s]=(t[g],f[g]/m,q[g],float(np.median(np.diff(t))),None)
    return o
SETS={'Kepler-1541':{'PDCSAP':lambda:load(k,'Kepler'),'SAP':lambda:load(k,'Kepler','SAP_FLUX')},
 'TIC-238067278':{'PRF (this work)':prf,'QLP':lambda:load(k,'QLP'),'TESS-SPOC PDCSAP':lambda:load(k,'TSPOC'),'TGLC aperture':lambda:load(k,'TGLC'),'TGLC PSF':lambda:load(k,'TGLC','psf_flux'),'T16':lambda:load(k,'T16'),'neighbour star (PRF)':lambda:prf('n')},
 'CTOI-290048573':{'PRF (this work)':prf,'QLP':lambda:load(k,'QLP'),'TESS-SPOC PDCSAP':lambda:load(k,'TSPOC'),'SPOC 2-min PDCSAP':lambda:load(k,'SPOC2')}}[k]
WS={'Kepler-1541':(.18,.25,.35),'TIC-238067278':(.24,.34,.48),'CTOI-290048573':(.055,.075,.10)}[k]
C=[c for c in np.round(np.arange(.06,.95,.02),3) if abs(c-.5)>.045]; res={}; rows=[]
for name,fn in SETS.items():
    L=fn(); ref=(name=='neighbour star (PRF)')
    if not sum(len(x[0]) for x in L.values()): print(name,'- no data'); continue
    var=list(itertools.product(WS,(1,2)))
    for W,od in (var if not ref else var[2:4]):
        E={c:events(L,P,T0,c,T14,tau,W,od,clip=5) for c in [0.,.5]+C}; 
        if not any(len(E[c]) for c in E): print('no usable events for this reduction'); continue
        allr=np.concatenate([E[c][:,5]/np.sqrt(1) for c in E if len(E[c])]); 
        # typical noise per sector (cadence differs), from all phases; an event is dropped if its OUT-of-dip rms is large
        med={}
        for s in L: v=np.concatenate([E[c][E[c][:,0]==s,5] for c in E if len(E[c])]); med[s]=np.median(v) if len(v) else np.nan
        for cut in (1.5,2.5):
            G={c:E[c][[r[5]<cut*med[r[0]] for r in E[c]]] if len(E[c]) else E[c] for c in E}
            for how in ('w','m','d'):
                n0=len(G[0.]); nul=np.array([combine(G[c],how)[0] for c in C if len(G[c])>=max(1,.6*n0)])
                if len(nul)<8: continue
                a,b=combine(G[0.],how),combine(G[.5],how); sd=nul.std(ddof=1); res[(name,W,od,cut,how)]=(a[0],a[1],b[0],b[1],nul.mean(),sd,len(nul),np.abs(nul-nul.mean()).max())
        if (W,od)==(WS[1],2 if k!='TIC-238067278' else 1):
            for ph in (0.,.5):
                for r in E[ph]: rows.append(dict(reduction=name,phase=ph,sector=int(r[0]),epoch=int(r[1]),t_mid=r[2],depth_ppm=1e6*r[3],err_white=1e6*r[4],rms_out=1e6*r[5],kept=bool(r[5]<2.5*med[r[0]])))
            G={c:E[c][[r[5]<2.5*med[r[0]] for r in E[c]]] if len(E[c]) else E[c] for c in E}; H=G[0.]
            if len(H)>3:
                od_=H[H[:,1]%2==1]; ev_=H[H[:,1]%2==0]; f=lambda z:(1e6*combine(z)[0],1e6*z[:,3].std(ddof=1)/len(z)**.5,len(z)) if len(z)>1 else (np.nan,)*3
                print(f'{name}: odd %.0f+-%.0f (n {f(od_)[2]}) even %.0f+-%.0f (n {f(ev_)[2]})'%(f(od_)[:2]+f(ev_)[:2]),'| per event',[int(1e6*x) for x in H[:,3]] if len(H)<60 else '')
            sc=[(round(c,3),1e6*combine((lambda Z:Z[[r[5]<2.5*med[r[0]] for r in Z]] if len(Z) else Z)(events(L,P,T0,c,T14,tau,W,od,clip=5)))[0]) for c in np.arange(.40,.601,.005)]; j=int(np.nanargmax([x[1] for x in sc])); print(f'   scan phase 0.40-0.60: deepest dip {sc[j][1]:.0f} ppm at {sc[j][0]}, most negative {np.nanmin([x[1] for x in sc]):.0f}'); res[(name,'scan')]=sc
            if name in ('PDCSAP','PRF (this work)','QLP'):    # injection: put a dip of the observed depth at control phases
                a0=combine(H)[0]; J=[]
                for c in C[::6]:
                    I={}
                    for s,(t,f_,q,ex,cr) in L.items(): x=((t-T0)/P-c+.5)%1-.5; I[s]=(t,f_*(1-a0*shape(x*P,T14,tau,ex)),q,ex,cr)
                    J.append(1e6*(combine(events(I,P,T0,c,T14,tau,W,od,clip=5))[0]-combine(events(L,P,T0,c,T14,tau,W,od,clip=5))[0]))
                print(f'   injection of {1e6*a0:.0f} ppm recovered as {np.mean(J):.0f} (sd {np.std(J):.0f})')
    v=[(x[0],x[2],x[5],x[1],x[3],x[4],x[7]) for q,x in res.items() if q[0]==name and len(q)==5]
    if v:
        v=1e6*np.array(v)*[1,1,1,1e-6,1e-6,1,1]; print(f'{name}: {len(v)} variants | dip median {np.median(v[:,0]):.0f} range {v[:,0].min():.0f}..{v[:,0].max():.0f}, control-phase sd median {np.median(v[:,2]):.0f} (min {v[:,2].min():.0f}), {np.median(v[:,0]/v[:,2]):.1f} sigma, events {v[:,3].min():.0f}-{v[:,3].max():.0f} | phase 0.5 median {np.median(v[:,1]):.0f} range {v[:,1].min():.0f}..{v[:,1].max():.0f}, events {v[:,4].max():.0f} | controls: mean {np.median(v[:,5]):.0f}, largest deviation {np.median(v[:,6]):.0f}',flush=True)
pickle.dump(res,open(f'{SCR}/depth_{k}.pkl','wb')); pd.DataFrame(rows).to_csv(f'{QA}/phot_events_{k}.csv',index=False,float_format='%.4f')
