"""PRF photometry on 13x13 TESS stamps: official TESS PRF at the Gaia DR4 positions; free fluxes for the target and the brightest neighbour, one template for all fainter
Gaia stars, sloping background. This removes neighbours' light by construction. Also: which star dims (difference image, free position). -> SCR/prf_<sys>.npz, phot_location_<sys>.csv"""
import sys,os,glob,re; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
from astropy.io import fits; from astropy.wcs import WCS; from scipy.ndimage import map_coordinates; from scipy.optimize import minimize
from phot_config import T,SCR,QA
k=sys.argv[1]; c=T[k]; e=pd.read_csv(QA+'/phot_ephem.csv').set_index('sys').loc[k]; P,T0,T14=e.P,e['T0'],e.T14_h/24
n=pd.read_csv(f'{SCR}/nbr_gaia_{k}.csv'); n=n[n.phot_rp_mean_mag.notna()]; n['fr']=10**(-.4*(n.phot_rp_mean_mag-n.phot_rp_mean_mag.iloc[0])); n=n[(n.fr>.002)|(n.sep<1)].reset_index(drop=True); nb=n.iloc[1:].fr.idxmax() if k.startswith('TIC') else 1
yy,xx=np.mgrid[:13,:13]; out={}; loc=[]
for f in sorted(glob.glob(f'{SCR}/cut/{k}_s????.fits')):
    s=int(re.search(r'_s(\d{4})\.fits',f).group(1)); h=fits.open(f); d=h[1].data; t=np.array(d['TIME'],float)+2457000; F=np.array(d['FLUX'],np.float32); q=np.array(d['QUALITY'],int); g=np.isfinite(t)&np.isfinite(F).all((1,2))&(F[:,6,6]>0); t,F,q=t[g],F[g],q[g]
    if len(t)<100: continue
    prf=fits.open(f.replace('.fits','_prf.fits'))[0].data.astype(float); yr=(np.median(t)-2457936.875)/365.25
    ra=n.ra+n.pmra.fillna(0)*yr/3.6e6/np.cos(np.radians(n.dec)); de=n.dec+n.pmdec.fillna(0)*yr/3.6e6; X,Y=WCS(h[2].header).all_world2pix(ra,de,0)
    def im(x,y): return map_coordinates(prf,[58+9*(yy-y),58+9*(xx-x)],order=1,cval=0.)
    def A(dx,dy):
        G=[im(a+dx,b+dy) for a,b in zip(X,Y)]; o=sum((G[i]*n.fr[i] for i in range(len(n)) if i not in (0,nb)),np.zeros((13,13))); return np.array([G[0],G[nb],o,np.ones((13,13)),(xx-6)/6,(yy-6)/6]).reshape(6,-1).T
    ok=q==0; M=np.median(F[ok],0).ravel(); cost=lambda p:np.sum((M-A(*p)@np.linalg.lstsq(A(*p),M,rcond=None)[0])**2)
    best=min(((cost((a,b)),a,b) for a in np.arange(-.6,.61,.2) for b in np.arange(-.6,.61,.2))); r=minimize(cost,best[1:],method='Nelder-Mead',options=dict(xatol=1e-3,fatol=1e-6)); dx,dy=r.x; B=A(dx,dy); C=np.linalg.pinv(B); m=C@M; a=(C@F.reshape(len(F),-1).T).astype(float)
    out[f's{s}_t']=t; out[f's{s}_f']=a[0]; out[f's{s}_n']=a[1]; out[f's{s}_q']=q
    # difference image: mean of both sides minus in-dip, all events of the sector
    D=[]
    for j in np.unique(np.round((t-T0)/P)):
        x=t-T0-j*P; i=(abs(x)<.42*T14)&ok; l=(x<-.65*T14)&(x>-1.7*T14)&ok; u=(x>.65*T14)&(x<1.7*T14)&ok
        if min(i.sum(),l.sum(),u.sum())>=2: D.append((F[l].mean(0)+F[u].mean(0))/2-F[i].mean(0))
    msg=f'S{s}: shift ({dx:+.2f},{dy:+.2f}) px, neighbour/target flux {m[1]/m[0]:.3f} (Gaia RP {n.fr[nb]:.3f}), residual {np.std(M-B@m)/M.max()*100:.1f}% of peak'
    if D:
        Dm=np.mean(D,0).ravel(); w=C@Dm; res=np.std(Dm-B@w); err=res*np.sqrt(np.diag(np.linalg.inv(B.T@B)))
        # one free position
        def c2(p): Q=np.c_[im(X[0]+dx+p[0],Y[0]+dy+p[1]).ravel(),np.ones(169),((xx-6)/6).ravel(),((yy-6)/6).ravel()]; return np.sum((Dm-Q@np.linalg.lstsq(Q,Dm,rcond=None)[0])**2)
        z=min((minimize(c2,p0,method='Nelder-Mead') for p0 in ((0,0),(X[nb]-X[0],Y[nb]-Y[0]))),key=lambda v:v.fun); on_n=c2((X[nb]-X[0],Y[nb]-Y[0])); at0=c2((0,0)); s2=z.fun/163
        loc.append(dict(sector=s,events=len(D),depth_target=1e6*w[0]/m[0],e_target=1e6*err[0]/m[0],depth_neighbour=1e6*w[1]/m[1],e_neighbour=1e6*err[1]/m[1],off_x=z.x[0]*21,off_y=z.x[1]*21,dchi2_target=(at0-z.fun)/s2,dchi2_neighbour=(on_n-z.fun)/s2))
        l=loc[-1]; msg+=f" | {len(D)} dips: on target {l['depth_target']:.0f}+-{l['e_target']:.0f} ppm, on neighbour {l['depth_neighbour']:.0f}+-{l['e_neighbour']:.0f}; free position ({l['off_x']:+.0f},{l['off_y']:+.0f})\" dchi2 target {l['dchi2_target']:.1f} neighbour {l['dchi2_neighbour']:.1f}"
    print(msg)
np.savez(f'{SCR}/prf_{k}.npz',**out); L=pd.DataFrame(loc); L.to_csv(f'{QA}/phot_location_{k}.csv',index=False,float_format='%.3f')
for a in ('target','neighbour'): w=1/np.maximum(L['e_'+a],L['e_'+a].median()*.5)**2; v=L['depth_'+a]; mu=(v*w).sum()/w.sum(); print(f'{a}: mean {mu:.0f} +- {max(1,np.sqrt(((v-mu)**2*w).sum()/(len(v)-1)))/np.sqrt(w.sum()):.0f} ppm over {len(L)} sectors')
print(f"free position, median offset ({L.off_x.median():+.1f},{L.off_y.median():+.1f})\" scatter/sqrt(n) ({1.48*np.median(abs(L.off_x-L.off_x.median()))/len(L)**.5:.1f},{1.48*np.median(abs(L.off_y-L.off_y.median()))/len(L)**.5:.1f})\"; summed dchi2 target {L.dchi2_target.sum():.0f}, neighbour {L.dchi2_neighbour.sum():.0f}; neighbour {n.sep[nb]:.1f}\" away")
