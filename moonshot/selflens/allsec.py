"""All-sector look at one star: every significant dip, phase on the Gaia orbit, and pixel location of each. usage (venv python): allsec.py source_id tic"""
import sys,io,zipfile,requests,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
from astropy.io import fits; from astropy.wcs import WCS; from concurrent.futures import ThreadPoolExecutor; from tess_stars2px import tess_stars2px_function_entry as t2p
g,tic=int(sys.argv[1]),int(sys.argv[2]); r=pd.read_csv(__import__('os').environ.get('TF','moonshot/selflens/targets_front.csv')).set_index('source_id').loc[g]; print(r[['period','period_error','eccentricity','eccentricity_error','semi_amplitude_primary','semi_amplitude_primary_error','significance','phot_g_mean_mag','bp_rp','parallax','mass_flame','radius_flame','m2min','sT','T14_h','Tfront','Tback']].round(4).to_dict(),r.solution_type)
z=f'{tic:016d}'; q=f'{z[:4]}/{z[4:8]}/{z[8:12]}/{z[12:]}'; S=sorted(set(int(s) for s in t2p(np.array([1]),np.array([r.ra]),np.array([r.dec]))[3] if 0<s<107)); W=max(r.T14_h/24*.85,.12)
def get(s):
    o=[]
    for src,u,c in (('SPOC',f'https://archive.stsci.edu/hlsps/tess-spoc/s{s:04d}/target/{q}/hlsp_tess-spoc_tess_phot_{z}-s{s:04d}_tess_v1_lc.fits','PDCSAP_FLUX'),('QLP',f'https://archive.stsci.edu/hlsps/qlp/s{s:04d}/{q}/hlsp_qlp_tess_ffi_s{s:04d}-{z}_tess_v01_llc.fits','SAP_FLUX')):
        try:
            x=requests.get(u,timeout=60)
            if x.status_code!=200: continue
            d=fits.open(io.BytesIO(x.content))[1].data; t=np.array(d['TIME'],float); f=np.array(d[c],float); k=np.isfinite(t*f)&(d['QUALITY']==0)&(f>0); t,f=t[k],f[k]/np.median(f[k]); b=np.floor(t*96).astype(int); _,i=np.unique(b,return_inverse=True); n=np.bincount(i); o.append((src,s,np.bincount(i,t)/n,np.bincount(i,f)/n))
        except Exception: pass
    return o
with ThreadPoolExecutor(6) as ex: R=[y for x in ex.map(get,S) for y in x]
print('sectors on silicon',S,'data',[(a[0],a[1]) for a in R]); EV=[]
for src,s,t,f in [a for a in R if len(a[2])>100]:
    c=np.arange(t[0]+.4*W,t[-1]-.4*W,1/48); D=np.array([1-np.mean(f[abs(t-x)<.3*W])/np.median(f[(abs(t-x)>.75*W)&(abs(t-x)<2.2*W)]) if (abs(t-x)<.3*W).sum()>3 and ((abs(t-x)>.75*W)&(abs(t-x)<2.2*W)).sum()>8 else np.nan for x in c]); sg=1.4826*np.nanmedian(abs(D-np.nanmedian(D)))+1e-6; V=D.copy()
    while np.isfinite(V).any() and np.nanmax(V)>max(8*sg,.0015):
        k=np.nanargmax(V); x=c[k]; m=(abs(t-x)<2.2*W); pf=(x-r.Tfront+r.period/2)%r.period-r.period/2; pb=(x-r.Tback+r.period/2)%r.period-r.period/2; lo=1-f[m]/np.median(f[m&(abs(t-x)>.75*W)]); w=(lo>.5*D[k]).sum()/96*24; print(f'  {src} S{s} t {x:.3f} depth {1e6*D[k]:.0f} ppm z {D[k]/sg:.0f} FWHM {w:.1f} h | from front {pf:+.2f} d, from behind {pb:+.2f} d'); EV.append((s,x)); V[abs(c-x)<2*W]=np.nan
for s in sorted(set(e[0] for e in EV))[:4]:
    x=[e[1] for e in EV if e[0]==s][0]
    try:
        zf=zipfile.ZipFile(io.BytesIO(requests.get(f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={r.ra}&dec={r.dec}&x=11&y=11&units=px&sector={s}',timeout=90).content)); H=fits.open(io.BytesIO(zf.read(zf.namelist()[0]))); d=H[1].data; t,f=d['TIME'],d['FLUX'].astype(float); k=np.isfinite(t)&(d['QUALITY']==0)&np.isfinite(f[:,5,5]); t,f=t[k],f[k]; f-=np.nanpercentile(f.reshape(len(f),-1),10,axis=1)[:,None,None]; D=f[(abs(t-x)>.75*W)&(abs(t-x)<2*W)].mean(0)-f[abs(t-x)<.25*W].mean(0); M=f[(abs(t-x)>.75*W)&(abs(t-x)<2*W)].mean(0); c=WCS(H[2].header).all_world2pix([[r.ra,r.dec]],0)[0]; Y,X=np.mgrid[:11,:11]; ne=(abs(X-c[0])<2.6)&(abs(Y-c[1])<2.6); a=np.clip(D*ne,0,None); a[a<.15*a.max()]=0; iy,ix=np.unravel_index(D.argmax(),D.shape); print(f'  S{s}: dimming centroid {21*np.hypot((a*X).sum()/a.sum()-c[0],(a*Y).sum()/a.sum()-c[1]):.0f}" from target, peak pixel {21*np.hypot(ix-c[0],iy-c[1]):.0f}", raw depth at target pixel {D[round(c[1]),round(c[0])]/M[round(c[1]),round(c[0])]:.3f}')
    except Exception as e: print('  S',s,type(e).__name__)
print('DONE')
