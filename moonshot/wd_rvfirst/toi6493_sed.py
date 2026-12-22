"""TOI-6493 (dec -49, no Pan-STARRS): WD griz = host griz (SkyMapper / APASS) x MuSCAT4 occultation depth -> Teff, DA models, Gaia distance.
SkyMapper/APASS vs Pan-STARRS bandpass differences for a red dwarf are up to ~0.1-0.3 mag in g, so 0.15 mag systematic is added."""
import re,sys,numpy as np,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,'moonshot/wd_rvfirst')
from da_models import table
import requests; H={}
def tsv(cat):
    x=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':cat,'-c':'112.98126919 -49.13403927','-c.rs':'5','-out.all':'1','-out.max':'5'},timeout=90).text; L=[l for l in x.splitlines() if l and l[0]!='#']; assert len(L)>3,(cat,x[-200:]); return dict(zip([k.strip() for k in L[0].split('\t')],[k.strip() for k in L[3].split('\t')]))
for cat in ('II/379/smssdr4','II/358/smss','II/336/apass9'):
    try:
        r=tsv(cat); print(cat,{k:v for k,v in r.items() if v and re.match(r"^[griz]('|_|P|mag|Mag)",k)})
        def g(*n): return next((float(r[k]) for k in n if r.get(k)),np.nan)
        H[cat]=np.array([g(f'{b}PSF',f'{b}mag',f"{b}'mag",f'{b}_mag') for b in 'griz'])
    except Exception as e: print(cat,type(e).__name__,str(e)[:200])
d=np.array([15.5,7.02,3.49,3.17])*1e-3; s=np.array([.47,.19,.18,.17])*1e-3; mu=5*np.log10(100/9.52164)
for cat,h in H.items():
    m=h-2.5*np.log10(d); e=np.hypot(1.086*s/d,.15); ok=np.isfinite(m); print(cat,'host',h.round(2),'WD',m.round(2))
    for M in ('0.55','0.60','0.65'):
        T,x=table(M); g=np.linspace(4000,20000,1601); Y=np.array([np.interp(g,T,x[b]) for b in 'griz'])+mu; c2=((((Y-m[:,None])/e[:,None])[ok])**2).sum(0); k=c2.argmin(); a=g[c2<c2[k]+1]; print('  M',M,'T %.0f [%.0f,%.0f] chi2 %.1f for %d bands'%(g[k],a.min(),a.max(),c2[k],ok.sum()))
