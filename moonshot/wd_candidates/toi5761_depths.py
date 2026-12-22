"""TOI-5761.01: dip depth per TESS product (dilution test) and white-dwarf temperature from DA models at the Gaia distance.
usage: python toi5761_depths.py"""
import io,re,sys,requests,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,'moonshot/wd_rvfirst')
from astropy.io import fits; from concurrent.futures import ThreadPoolExecutor; from da_models import table
t=pd.read_csv('moonshot/gaia_transits/data/toi.txt',sep='|',low_memory=False); r=t[t.TOI==5761.01].iloc[0]; P=float(r['Period (days)']); T0=float(r[next(c for c in t.columns if 'Epoch' in c and 'err' not in c.lower())]); T0-=2457000 if T0>2e6 else 0; tic=428703516; z=f'{tic:016d}'; q=f'{z[:4]}/{z[4:8]}/{z[8:12]}/{z[12:]}'; print('P,T0',P,T0)
def get(a):
    p,s=a; u=f'https://archive.stsci.edu/hlsps/tess-spoc/s{s:04d}/target/{q}/hlsp_tess-spoc_tess_phot_{z}-s{s:04d}_tess_v1_lc.fits' if p=='SPOC' else f'https://archive.stsci.edu/hlsps/qlp/s{s:04d}/{q}/hlsp_qlp_tess_ffi_s{s:04d}-{z}_tess_v01_llc.fits'
    try:
        x=requests.get(u,timeout=60)
        if x.status_code!=200: return []
        h=fits.open(io.BytesIO(x.content)); d=h[1].data; cr=h[1].header.get('CROWDSAP'); o=[]
        for n,c in ((('PDCSAP','PDCSAP_FLUX'),('SAP','SAP_FLUX')) if p=='SPOC' else (('QLP','SAP_FLUX'),)):
            t=np.array(d['TIME'],float); f=np.array(d[c],float); k=np.isfinite(t*f)&(d['QUALITY']==0)&(f>0); t,f=t[k],f[k]
            for e in range(int((t[0]-T0)//P),int((t[-1]-T0)//P)+2):
                x0=(t-T0-e*P)*24; i=abs(x0)<1.3; b=(abs(x0)>2.4)&(abs(x0)<8)
                if i.sum()<4 or (b&(x0<0)).sum()<6 or (b&(x0>0)).sum()<6: continue
                c1=np.polyfit(x0[b],f[b],1); o.append((n,s,1e6*(1-np.mean(f[i]/np.polyval(c1,x0[i]))),1e6*np.std(f[b]/np.polyval(c1,x0[b]))/np.sqrt(i.sum()),cr))
        return o
    except Exception as e: return []
S=(18,19,25,26,40,52,53,58,59,73,78,79,85,86)
with ThreadPoolExecutor(6) as ex: R=[y for x in ex.map(get,[(p,s) for p in ('SPOC','QLP') for s in S]) for y in x]
d=pd.DataFrame(R,columns=['prod','sec','ppm','err','crowdsap'])
for n,g in d.groupby('prod'): print(n,'events',len(g),'median %.0f, error of mean from scatter %.0f'%(g.ppm.median(),1.25*g.ppm.std()/np.sqrt(len(g))),'CROWDSAP',sorted({round(c,3) for c in g.crowdsap.dropna()}),[(int(a),int(b)) for a,b in zip(g.sec,g.ppm)])
def tsv(cat):
    for k in range(3):
        try: x=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':cat,'-c':'47.41723 +75.04759','-c.rs':'4','-out.all':'1','-out.max':'5'},timeout=60).text; L=[l for l in x.splitlines() if l and l[0]!='#']; return dict(zip([k.strip() for k in L[0].split('\t')],[k.strip() for k in L[3].split('\t')]))
        except Exception: pass
    return {}
a=tsv('II/336/apass9'); ps=tsv('II/349/ps1'); print('APASS',{k:v for k,v in a.items() if re.search('mag|Mag',k) and v},'\nPS1',{k:v for k,v in ps.items() if re.match('[griz]mag',k)}); f=lambda *n: next((float(a[k]) for k in n if a.get(k)),np.nan)
g,i=f("g'mag","g_mag","gmag"),f("i'mag","i_mag","imag"); V,B=f('Vmag'),f('Bmag')
if not g==g: g=12.559+.6*(13.178-12.559)-.12
if not i==i: i=12.02
mu=5*np.log10(192.8/10); ext={'g':3.3*.029,'i':1.7*.029,'I':1.5*.029}; print('host g,i',g,i)
for M in ('0.55','0.60'):
    T,x=table(M); G=np.linspace(6000,40000,3401)
    def solve(b,host,dep,sd): m=host-2.5*np.log10(dep)-mu-ext[b]; y=np.interp(G,T,x[b]); e=np.hypot(1.086*sd/dep,.08); k=abs(y-m).argmin(); w=G[abs(y-m)<e]; return round(G[k]),(round(w.min()),round(w.max())) if len(w) else None
    print('M',M,'g 19.5±1 ppt ->',solve('g',g,.0195,.001),'| i 5.7±.6 ->',solve('i',i,.0057,.0006),'| TESS (I) 3.8±.2 ->',solve('I',11.71,.0038,.0002),'| TESS corrected x1.21 ->',solve('I',11.71,.0046,.0003))
