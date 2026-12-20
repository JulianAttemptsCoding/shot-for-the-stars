"""Reproduce HAT 199-50537 local tests using cached public data. Python 3.11+."""
from zipfile import ZipFile
import io
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar,brentq
from phot import qlp,sample,here,raw

star = sample.iloc[3]
assert star.source_id == '2046699324131310976'
def data(name):
    df = pd.read_csv(raw/(name+'.csv'),dtype={'source_id':str})
    return df[df.source_id==star.source_id].iloc[0]
orb = data('orbits')
eb = data('eclipses')
p0=1/eb.frequency
epoch=eb.reference_time-1802.5+eb.derived_primary_ecl_phase*p0
p_vsx=4.0392
p_rv=orb.period

def fourier(ph,n=4):
    return np.column_stack([np.ones_like(ph),*[g(2*np.pi*k*ph) for k in range(1,n+1) for g in (np.cos,np.sin)]])

def fit(y,ph,n=4):
    A=fourier(ph,n)
    a=np.linalg.lstsq(A,y,rcond=None)[0]
    return a, y-A@a

def pixel_series(sec):
    path=raw/f'tess3s{sec}.zip'
    with ZipFile(path) as z, fits.open(io.BytesIO(z.read(z.namelist()[0]))) as h:
        assert h[0].header['SECTOR']==sec
        d=h[1].data
        col=h[1].header['1CRV5P']
        row=h[1].header['2CRV5P']
        if not (45<=col and col+8<=2092 and row>=1 and row+8<=2048):
            return None,None,dict(sector=sec,col0=col,row0=row,science=False,n=0)
        w=WCS(h[2].header)
        x,y=w.world_to_pixel_values(star.ra,star.dec)
        t=d['TIME'].astype(float)
        f=d['FLUX'].astype(float)
        good=(d['QUALITY']==0)&np.isfinite(t)&np.isfinite(f).all(axis=(1,2))
        t,f=t[good],f[good]
    m=np.median(f,axis=0)
    bg=np.median(f[:,m<=np.percentile(m,20)],axis=1)
    keep=bg<np.percentile(bg,95)
    t,f=t[keep],f[keep]-bg[keep,None,None]
    yy,xx=np.indices(m.shape)
    r=np.hypot(xx-x,yy-y)
    ph=((t-epoch)/p0+.5)%1-.5
    quad=np.abs(abs(ph)-.25)<.04
    primary=np.abs(ph)<.035
    secnd=np.abs(ph)>.465
    assert min(primary.sum(),quad.sum(),secnd.sum())>10
    g=f[:,r<1.5].sum(axis=1)
    stats=dict(sector=sec,col0=col,row0=row,science=True,n=len(t))
    for k,subset in [('prim',primary),('second',secnd)]:
        delta=np.median(f[quad],axis=0)-np.median(f[subset],axis=0)
        assert delta[r<1].max()>0
        stats[k+'_drop']=1-np.median(g[subset])/np.median(g[quad])
        for rr in [1.7,2.5]:
            a=np.maximum(0,delta)*(r<rr)
            dx,dy=np.sum(a*(xx-x))/a.sum(),np.sum(a*(yy-y))/a.sum()
            dra,dde=w.pixel_to_world_values(x+dx,y+dy)
            stats[k+f'_{rr}_arcsec']=3600*np.hypot((dra-star.ra)*np.cos(np.deg2rad(star.dec)),dde-star.dec)
        stats[k+'_peak_dist_pix']=r.flat[delta.argmax()]
    return t,g/np.median(g),stats

def light(name,t,f):
    ph=(t-epoch)/p0
    a,res=fit(f,ph,8)
    # A positive delay moves a trough to phase above zero.
    delay=np.arctan2(-a[4],-a[3])/(4*np.pi)
    keep=np.abs((ph+.25)%0.5-.25)>.075
    b,_=fit(f[keep],ph[keep],3)
    model=fourier(np.arange(2048)/2048,8)@a
    ls=LombScargle(t,f)
    fr,pw=ls.autopower(minimum_frequency=.1,maximum_frequency=3,samples_per_peak=30)
    return dict(series=name,n=len(t),mean_btjd=t.mean(),peak_days=1/fr[pw.argmax()],power_half=ls.power(2/p0),a1=np.hypot(a[1],a[2])/a[0],a2=np.hypot(a[3],a[4])/a[0],a2_masked=np.hypot(b[3],b[4])/b[0],delay_phase=delay,depth_diff=(model[768:1280].min()-np.r_[model[-256:],model[:256]].min())/a[0],std_resid=np.std(res))

def ztf():
    rows=[]
    z=pd.read_csv(raw/f'ztf{star.source_id}.csv')
    for oid,sub in z.groupby('oid'):
        b=sub[(sub.catflags==0)&(sub.magerr>0)&(sub.magerr<.05)]
        b=b[(b.mag-np.median(b.mag)).abs()<.55]
        if len(b)<100: continue
        # Relative phases only. No mixing of ZTF HJD and TESS BJD epochs.
        t=b.hjd.values-b.hjd.mean()
        y=b.mag.values
        ls=LombScargle(t,y)
        fr,p=ls.autopower(minimum_frequency=.1,maximum_frequency=3,samples_per_peak=12)
        def cost(period,n=4):
            return np.std(fit(y,t/period,n)[1])
        best=minimize_scalar(cost,bounds=(p0-.0008,p0+.0008),method='bounded',options={'xatol':1e-11})
        ra,dec=np.median(b.ra),np.median(b.dec)
        rows.append(dict(oid=oid,band=b.filtercode.iloc[0],n=len(t),span_days=np.ptp(t),offset_arcsec=3600*np.hypot((ra-star.ra)*np.cos(np.deg2rad(star.dec)),dec-star.dec),peak_days=1/fr[p.argmax()],local_period=best.x,rms_local_4=best.fun,rms_vsx_4=cost(p_vsx),rms_ztfcat_4=cost(4.02898),rms_gaia_4=cost(p0),rms_half_4=cost(best.x/2),rms_full_8=cost(best.x,8)))
    return pd.DataFrame(rows)

def velocities():
    d=pd.read_csv(raw/'rv3.csv')
    mask=d.rv_validity_flag&(d.outlier_status==0)
    deblend=(d.radial_velocity_status&(3<<55))!=0
    rows=[]
    for key,b in [('clean',d[mask&~deblend]),('including_blends',d[mask])]:
        t=b.obs_time_rv.to_numpy()-2739.375
        y=b.radial_velocity.to_numpy()
        dy=b.radial_velocity_error.to_numpy()
        ls=LombScargle(t,y,dy)
        fr,p=ls.autopower(minimum_frequency=.05,maximum_frequency=2,samples_per_peak=25)
        def chi(period): return np.sum(((y-ls.model(t,1/period))/dy)**2)
        M=2*np.pi*(t-orb.t_periastron)/p_rv
        E=M.copy()
        for _ in range(10):
            E-=(E-orb.eccentricity*np.sin(E)-M)/(1-orb.eccentricity*np.cos(E))
        v=np.arctan2(np.sqrt(1-orb.eccentricity**2)*np.sin(E),np.cos(E)-orb.eccentricity)
        w=np.deg2rad(orb.arg_periastron)
        yhat=orb.center_of_mass_velocity+orb.semi_amplitude_primary*(np.cos(v+w)+orb.eccentricity*np.cos(w))
        score=np.sum(((y-yhat)/dy)**2)
        if key=='clean':
            assert len(t)==orb.rv_n_good_obs_primary and np.isclose(score,orb.obj_func_value,rtol=1e-4)
        local=minimize_scalar(chi,bounds=(p0-.0009,p0+.0009),method='bounded',options={'xatol':1e-11})
        _,a,beta=ls.model_parameters(1/local.x)
        # Epoch of receding to approaching RV crossing, phase aligned to nearest photometric minimum.
        delay=((.5-np.arctan2(beta,a)/(2*np.pi)-(epoch-936.875)/local.x+.5)%1)-.5
        rows.append(dict(group=key,n=len(t),peak_days=1/fr[p.argmax()],local_period=local.x,K=np.hypot(a,beta),delta_phase=delay,chi_local=local.fun,chi_vsx=chi(p_vsx),chi_gaia=chi(p0),chi_Kepler=score))
    return pd.DataFrame(rows)

def geometry():
    a=data('pair_ap_xp')
    # Circular, synchronized, edge-on illustration. Companion contributes no flux.
    mf=star.mf
    def grid(m1,radius):
        m2=brentq(lambda m:m**3/(m1+m)**2-mf,.01,50)
        q=m1/m2
        sep=(6.67430e-11*1.98847e30*(m1+m2)*(86400*p_rv/(2*np.pi))**2)**(1/3)/6.957e8
        rl=sep*.49*q**(2/3)/(.6*q**(2/3)+np.log1p(q**(1/3)))
        # Leading term only, inaccurate near filling. Adopt u=.65, gravity coefficient=.32.
        alpha=.15*(15+.65)*(1+.32)/(3-.65)
        return dict(m1=m1,m2=m2,R=radius,a=sep,RL=rl,fill=radius/rl,A2_leading=alpha*(radius/sep)**3/q)
    rows=[]
    for radius in (a.radius_flame,a.radius_flame*(1000/star.parallax)/a.distance_gspphot,3.7):
        eq=brentq(lambda m:grid(m,radius)['fill']-1,.03,3)
        for m1 in [a.mass_flame,eq]: rows.append(grid(m1,radius))
    return pd.DataFrame(rows)

def main():
    pixel=[];series=[]
    for s in [14,74,75,81]:
        t,g,a=pixel_series(s)
        pixel.append(a)
        if a['science']: series.append(light('pixel'+str(s),t,g))
    for s in [14,40,41,54,81]:
        series.append(light('qlp'+str(s),*qlp(star,s)))
    field=pd.read_csv(raw/'field3.csv',dtype={'source_id':str})
    field['separation_arcsec']=3600*np.hypot((field.ra-star.ra)*np.cos(np.deg2rad(star.dec)),field.dec-star.dec)
    field['relative_G_flux']=10**(-.4*(field.phot_g_mean_mag-star.phot_g_mean_mag))
    field=field[(field.source_id!=star.source_id)&(field.separation_arcsec<21)].sort_values('separation_arcsec')
    print('Neighbour nominal G flux sum / target',field.relative_G_flux.sum())
    field.to_csv(here/'neighbors.csv',index=False)
    for filename,frame in [('centroids',pd.DataFrame(pixel)),('tess',pd.DataFrame(series)),('ztf',ztf()),('velocity',velocities()),('geometry',geometry())]:
        frame.to_csv(here/(filename+'.csv'),index=False)
        print(filename,frame.round(6).to_string(index=False),sep='\n')
if __name__=='__main__': main()
