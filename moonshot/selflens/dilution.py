"""Contamination check + mass-radius table. Dilution from Gaia DR3 neighbours: flux of all other sources within 63" (3 px) weighted by a TESS-like Gaussian PSF (sigma 0.85 px) in a 2-px-radius aperture, using G_RP; R2 scales as sqrt(1+c). Also RUWE and the double-peak fraction (unresolved binaries).
M-R reference: replaced by the 5-Gyr Baraffe et al. 2015 (BHAC15_iso.2mass) solar-metallicity isochrone."""
import json,glob,io,sys,time,requests,numpy as np,pandas as pd
from concurrent.futures import ThreadPoolExecutor
T=pd.read_csv('moonshot/selflens/targets_front.csv').set_index('source_id'); J=[json.load(open(f)) for f in glob.glob('.moonshot-local/mr/*.json') if '_inj' not in f]
def bulk():
    body='\n'.join(f'{T.ra[j["source_id"]]:.6f} {T.dec[j["source_id"]]:+.6f}' for j in J); cols='Source,RA_ICRS,DE_ICRS,Gmag,RPmag,RUWE,IPDfmp'
    x=requests.post('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',data=f'-source=I/355/gaiadr3\n-c.rs=75\n-out.max=20000\n-out={cols}\n-c=<<====L\n{body}\n====L\n',timeout=100).text; L=[l.split('\t') for l in x.splitlines() if l and l[0]!='#']; h=L[0]; R=[dict(zip(h,l)) for l in L[1:] if l[0].strip().isdigit()]; d=pd.DataFrame(R)
    if not len(d): sys.exit('no rows: '+x[-400:])
    d=d.rename(columns=dict(RA_ICRS='ra',DE_ICRS='dec',Gmag='phot_g_mean_mag',RPmag='phot_rp_mean_mag',RUWE='ruwe',IPDfmp='ipd_frac_multi_peak'))
    for c in d.columns: d[c]=pd.to_numeric(d[c],errors='coerce')
    return d.drop_duplicates('Source')
ALL=bulk(); print('gaia rows',len(ALL))
def q(j):
    g=j['source_id']; r=T.loc[g]; d=ALL[np.hypot((ALL.ra-r.ra)*np.cos(np.radians(r.dec)),ALL.dec-r.dec)*3600<75].copy()
    if not len(d): return j,None
    d['m']=d.phot_rp_mean_mag.fillna(d.phot_g_mean_mag); d['s']=np.hypot((d.ra-r.ra)*np.cos(np.radians(r.dec)),d.dec-r.dec)*3600; i=d.s.idxmin(); me=d.loc[i]; o=d.drop(i); sg=.85*21; yy,xx=np.mgrid[-42:43:3,-42:43:3]; A=(xx**2+yy**2)<42**2
    def ap(s): return (np.exp(-((xx-s)**2+yy**2)/2/sg**2)*A).sum()/(np.exp(-(np.mgrid[-150:151:3,-150:151:3]**2).sum(0)/2/sg**2)).sum()
    c=sum(10**(-.4*(m-me.m))*ap(s) for m,s in zip(o.m,o.s))/ap(0); return j,dict(c=c,ruwe=me.ruwe,multi=me.ipd_frac_multi_peak,near=o.s.min() if len(o) else np.nan,neardm=(o.loc[o.s.idxmin()].m-me.m) if len(o) else np.nan)
BM=np.array([0.07, 0.072, 0.075, 0.08, 0.09, 0.1, 0.11, 0.13, 0.15, 0.17, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1]); BR=np.array([0.09, 0.091, 0.091, 0.099, 0.113, 0.124, 0.135, 0.156, 0.175, 0.192, 0.218, 0.299, 0.377, 0.467, 0.562, 0.648, 0.742, 0.863, 1.028, 1.281]); O=[]
with ThreadPoolExecutor(5) as ex:
    for j,n in ex.map(q,J):
        if n is None: print('gaia failed',j['source_id']); continue
        f=np.sqrt(1+n['c']); M,R=j['M2'][1],j['R2'][1]*f; eM=(j['M2'][2]-j['M2'][0])/2; eR=(j['R2'][2]-j['R2'][0])/2*f; e=np.interp(M,BM,BR); de=(np.interp(M+eM,BM,BR)-np.interp(M-eM,BM,BR))/2; O.append(dict(source_id=j['source_id'],P=j['P'][1],e=T.eccentricity[j['source_id']],nev=j['n_events'],M2=M,eM=eM,R2=R,eR=eR,dil=n['c'],ruwe=n['ruwe'],multi=n['multi'],near=n['near'],neardm=n['neardm'],b=j['b'][1],chi=j['chi2']/j['npt'],Rmodel=e,infl=100*(R/e-1),nsig=(R-e)/np.hypot(eR,de)))
d=pd.DataFrame(O).sort_values('M2'); d['good']=(d.eR/d.R2<.06)&(d.eM/d.M2<.13)&(d.chi<2)&(d.dil<.3); d.to_csv('moonshot/selflens/mass_radius.csv',index=False); pd.set_option('display.width',240); print(d.round(3).to_string(index=False)); G=d[d.good]; print('good',len(G),'| good and M2<0.6:',(G.M2<.6).sum(),'| median R excess %.1f%%, rms of pulls %.2f, median pull %.2f'%(G.infl[G.M2<.6].median(),np.sqrt((G.nsig[G.M2<.6]**2).mean()),G.nsig[G.M2<.6].median()))
