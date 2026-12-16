"""Template-fit eclipse times for TIC 454543162 from QLP and from TESScut aperture photometry."""
import io, sys, numpy as np, pandas as pd
from zipfile import ZipFile
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from scipy.optimize import least_squares
from scipy.interpolate import interp1d
TIC=454543162; RA,DEC=171.9493514,-72.1907623
C='../../search/groups/alias_%d_'%TIC
SECTORS=[11,12,37,38,64,65]
P0,T00=2.48673651,1599.22731789
HW=0.16   # half window around a minimum (days)
WING=0.11 # wings used for the local baseline start here (days)
CORE=0.05 # coverage needed inside +-CORE and beyond it (days)
TPL=(64,65) # sectors that define the empirical template

def qlp(s):
    d=fits.open(C+'qlp%04d'%s)[1].data; d=d[(d['QUALITY']==0)&np.isfinite(d['SAP_FLUX'])]
    return d['TIME'].astype(float), (d['SAP_FLUX']/np.median(d['SAP_FLUX'])).astype(float)

def cut(s,r=1.85):
    with ZipFile(C+'s%d.zip'%s) as z, fits.open(io.BytesIO(z.read(z.namelist()[0]))) as h:
        x0,y0=WCS(h[2].header).world_to_pixel(SkyCoord(RA,DEC,unit='deg'))
        a=h[1].data; a=a[(a['QUALITY']==0)&np.isfinite(a['FLUX']).all(axis=(1,2))]
        im=a['FLUX'].astype(float); t=a['TIME'].astype(float)
    yy,xx=np.indices(im.shape[1:]); rr=np.hypot(xx-x0,yy-y0)
    im=im-np.median(im[:,rr>3.5],axis=1)[:,None,None]
    f=im[:,rr<r].sum(1); return t,f/np.median(f)

def cadence(t): return np.median(np.diff(t))

def build_template(series,times):
    """Stack the 3.3-min data aligned on provisional centres -> smooth symmetric profile."""
    xs,ys=[],[]
    for (t,y),tc in series:
        for c in tc:
            m=abs(t-c)<HW
            if m.sum()<20: continue
            dt=t[m]-c; e=abs(dt)>WING
            if e.sum()<6: continue
            ys.append(y[m]/np.polyval(np.polyfit(dt[e],y[m][e],1),dt)); xs.append(dt)
    x=np.abs(np.concatenate(xs)); y=np.concatenate(ys)
    b=np.linspace(0,HW,41); k=np.digitize(x,b)
    prof=np.array([np.median(y[k==i]) for i in range(1,41)]); mid=.5*(b[1:]+b[:-1])
    mid=np.r_[0,mid,1]; prof=np.r_[prof[0],prof,1]
    return interp1d(mid,prof,bounds_error=False,fill_value=1.)

def model(tpl,t,tc,depth,a,b,cad):
    sub=np.linspace(-.5,.5,9)*cad
    x=np.abs((t[:,None]+sub)-tc)
    f=1-depth*(1-tpl(x).mean(1))
    return f*(a+b*(t-tc))

def fit_all(t,y,tpl,cad,phase=0.):
    out=[]
    n0=np.ceil((t.min()-T00)/P0-phase); n1=np.floor((t.max()-T00)/P0-phase)
    for n in np.arange(n0,n1+1):
        c=T00+(n+phase)*P0; m=abs(t-c)<HW
        if m.sum()<max(8,0.5*2*HW/cad): continue
        tt,yy=t[m],y[m]
        # require coverage on both sides of the minimum and ingress/egress
        if min((tt<c-CORE).sum(),(tt>c+CORE).sum(),(abs(tt-c)<CORE).sum())<3: continue
        r=least_squares(lambda p:model(tpl,tt,p[0],p[1],p[2],p[3],cad)-yy,[c,1,1,0],
                        x_scale=[0.002,0.1,0.01,0.01])
        J=r.jac; res=r.fun; s2=(res**2).sum()/max(len(res)-4,1)
        try: cov=np.linalg.inv(J.T@J)*s2; err=np.sqrt(cov[0,0])
        except np.linalg.LinAlgError: continue
        if abs(r.x[0]-c)>0.02*HW/0.16 or err>0.005: continue
        out.append(dict(cycle=n+phase,t=r.x[0],err=err,depth_scale=r.x[1],rms=np.sqrt(s2),npt=len(tt)))
    return out

def run(src):
    get={'qlp':qlp,'cut':cut}[src]
    data={s:get(s) for s in SECTORS}
    prov=lambda t:[T00+n*P0 for n in np.arange(np.ceil((t.min()-T00)/P0),np.floor((t.max()-T00)/P0)+1)]
    # iterate template: first with linear ephemeris, then with each eclipse's own fit
    series=[(data[s],prov(data[s][0])) for s in TPL]
    for it in range(3):
        tpl=build_template(series,None)
        rows=[]
        for s in TPL:
            rows+= [dict(r,sector=s) for r in fit_all(*data[s],tpl,cadence(data[s][0]))]
        series=[(data[s],[r['t'] for r in rows if r['sector']==s]) for s in TPL]
    rows=[]
    for s in SECTORS:
        t,y=data[s]
        rows+=[dict(r,sector=s,kind='primary') for r in fit_all(t,y,tpl,cadence(t))]
    d=pd.DataFrame(rows); d['source']=src
    return d,tpl

if __name__=='__main__':
    out=pd.concat([run(s)[0] for s in ('qlp','cut')])
    out.to_csv('primary_times.csv',index=False,float_format='%.7f')
    print(out.groupby(['source','sector']).agg(n=('t','size'),err_min=('err',lambda e:np.median(e)*1440)))
