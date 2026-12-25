"""Own light-curve loaders and per-event dip measurement (written without reusing the project's code).
Each event: F = polynomial(x) * (1 - D s(x)), s = trapezoid (T14, ingress) averaged over the exposure; linear least squares for baseline and D together."""
import sys,os,glob,re; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,warnings; warnings.filterwarnings('ignore')
from astropy.io import fits
from phot_config import T,SCR
def _arr(d,c): return np.array(d[c],dtype=float)
def load(sysname,pipe,flux=None):
    """-> dict sector -> (t BJD_TDB, flux/median, quality, exposure d, crowdsap). pipe: Kepler, SPOC2, TSPOC, QLP, TGLC, T16, ELEANOR, TARS, TASOC"""
    o={}
    pat={'Kepler':'kplr*_llc.fits','SPOC2':'tess20*_lc.fits','TSPOC':'hlsp_tess-spoc*_lc.fits','QLP':'hlsp_qlp*_llc.fits','TGLC':'hlsp_tglc*_llc.fits','T16':'hlsp_t16*_llc.fits','ELEANOR':'hlsp_gsfc*_lc.fits','TARS':'hlsp_tars*_lc.fits','TASOC':'hlsp_tasoc*cbv-lc.fits'}[pipe]
    col=flux or {'Kepler':'PDCSAP_FLUX','SPOC2':'PDCSAP_FLUX','TSPOC':'PDCSAP_FLUX','QLP':'SAP_FLUX','TGLC':'aperture_flux','T16':'IFL2','ELEANOR':'CORR_FLUX','TARS':'FLUX','TASOC':'FLUX_CORR'}[pipe]
    for f in sorted(glob.glob(f'{SCR}/lc/{sysname}/{pat}')):
        h=fits.open(f); x=h[1].header; d=h[1].data; b=os.path.basename(f)
        s=h[0].header.get('QUARTER') if pipe=='Kepler' else int(re.search(r'[-_]s(\d{4})',b).group(1))
        if pipe=='T16': t=_arr(d,'TMID_BJD'); m_=_arr(d,col); m_[(m_<1)|(m_>30)]=np.nan; f_=10**(-.4*(m_-np.nanmedian(m_))); q=np.zeros(len(t),int); t=t if np.nanmedian(t)>2.4e6 else t+2457000
        elif pipe=='TGLC': t=_arr(d,'time')+2457000; f_=_arr(d,col); q=np.array(d['TESS_flags'],dtype=int)+np.array(d['TGLC_flags'],dtype=int)
        else:
            t=_arr(d,'TIME')+x.get('BJDREFI',2457000)+(x.get('BJDREFF') or x.get('BJDREFR') or 0); f_=_arr(d,col); q=np.array(d['SAP_QUALITY'] if 'SAP_QUALITY' in d.names else d['QUALITY'] if 'QUALITY' in d.names else np.zeros(len(t)),dtype=int)
            if pipe=='TASOC': f_=1+f_*1e-6 if abs(np.nanmedian(f_))<1e3 and np.nanstd(f_)>5 else f_
        k=np.isfinite(t)&np.isfinite(f_)
        if pipe!='TASOC': k&=f_>0
        t,f_,q=t[k],f_[k],q[k]; i=np.argsort(t); t,f_,q=t[i],f_[i],q[i]
        if len(t)<50: continue
        o[s]=(t,f_/np.median(f_),q,float(np.median(np.diff(t))),x.get('CROWDSAP'))
    return o
SUB=(np.arange(9)-4)/9.
def shape(x,T14,tau,ex):
    """dip template (0..1), x in d from mid-dip, exposure-averaged"""
    a=np.abs(x[:,None]+ex*SUB[None]); return np.clip((T14/2-a)/max(tau,1e-6),0,1).mean(1)
def events(L,P,T0,c,T14,tau,W,order,qcut='zero',clip=0,minin=None):
    """All dips at phase c. W = half-window in d. Returns array rows (sector, epoch, tmid, D, sigma_white, rms_out, n_in, chi2/dof)."""
    R=[]
    for s,(t,f,q,ex,cr) in L.items():
        k=(q==0) if qcut=='zero' else np.ones(len(t),bool)
        t,f=t[k],f[k]
        if len(t)<10: continue
        for n in range(int(np.floor((t[0]-T0)/P-c)),int(np.ceil((t[-1]-T0)/P-c))+1):
            tc=T0+(n+c)*P; a,b=np.searchsorted(t,[tc-W,tc+W])
            if b-a<8: continue
            x=t[a:b]-tc; y=f[a:b]; g=shape(x,T14,tau,ex); inn=g>.5; out=g<1e-9
            need=max(2,.5*T14/ex) if minin is None else minin
            if inn.sum()<need or (out&(x<0)).sum()<max(3,.35*(W-T14/2)/ex) or (out&(x>0)).sum()<max(3,.35*(W-T14/2)/ex): continue
            keep=np.ones(len(x),bool)
            for it in range(3 if clip else 1):
                M=np.vander(x[keep]/W,order+1); m0=np.median(y[keep&out]); Q=np.c_[M,-g[keep]*m0]; p=np.linalg.lstsq(Q,y[keep],rcond=None)[0]
                base=np.vander(x/W,order+1)@p[:-1]; Q=np.c_[M,-g[keep]*base[keep]]; p=np.linalg.lstsq(Q,y[keep],rcond=None)[0]; r=y-np.c_[np.vander(x/W,order+1),-g*base]@p
                sd=1.4826*np.median(np.abs(r[keep]-np.median(r[keep])))
                if clip: keep=np.abs(r)<clip*sd
            dof=keep.sum()-order-2
            if dof<3: continue
            s2=(r[keep]**2).sum()/dof; C=np.linalg.inv(Q.T@Q)[-1,-1]*s2
            R.append((s,n,tc,p[-1],C**.5,np.std(r[keep&out]),inn.sum(),s2/sd**2 if sd>0 else np.nan))
    return np.array(R).reshape(-1,8)
def combine(E,how='w',cut=None,ref=None):
    """combined depth. how: 'w' inverse-variance (white + per-event excess), 'm' mean, 'd' median; cut: drop events whose out-of-dip rms exceeds cut x ref"""
    if cut and len(E): E=E[E[:,5]<cut*(ref if ref else np.median(E[:,5]))]
    if len(E)<1: return np.nan,0
    d,s=E[:,3],E[:,4]
    if how=='m': return d.mean(),len(d)
    if how=='d': return np.median(d),len(d)
    w=1/(s**2+np.median(s)**2*.25); return (w*d).sum()/w.sum(),len(d)
