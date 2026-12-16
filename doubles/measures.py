"""WDS-style measures and physical tests for the candidate pairs (offline, uses cache/)."""
import numpy as np, pandas as pd, io
from astropy.coordinates import SkyCoord
from astropy.time import Time
import astropy.units as u
from fetch import PAIRS, KEEP, CACHE
S=pd.read_csv(CACHE/'stars.csv').set_index('source_id'); O=pd.read_csv(CACHE/'orbits.csv').set_index('source_id')
# rough main-sequence mass from absolute G (Pecaut & Mamajek 2013 table, G-band approximation)
MG=np.array([-1.0,0.5,1.5,2.5,3.5,4.4,5.0,5.8,6.6,7.5,8.5,9.6,10.7,12.0]); MS=np.array([4.0,2.5,1.9,1.5,1.2,1.0,0.92,0.80,0.70,0.60,0.50,0.40,0.30,0.20])
mass=lambda Mg:float(np.interp(Mg,MG,MS[::1]))
def readviz(p):
    lines=[l for l in open(p).read().splitlines() if l and not l.startswith('#')]
    if len(lines)<3: return pd.DataFrame()
    return pd.read_csv(io.StringIO('\n'.join([lines[0]]+lines[3:])),sep='\t')
def coord(r,epoch):
    c=SkyCoord(r.ra*u.deg,r.dec*u.deg,pm_ra_cosdec=r.pmra*u.mas/u.yr,pm_dec=r.pmdec*u.mas/u.yr,
               distance=(1000/max(r.parallax,0.05))*u.pc,obstime=Time(r.ref_epoch,format='jyear'))
    return c.apply_space_motion(new_obstime=Time(epoch,format='jyear'))
def sep_pa(a,b): return a.separation(b).arcsec, a.position_angle(b).deg%360
def wds_id(c):
    ra=c.ra.hour; h=int(ra); m=(ra-h)*60; dec=c.dec.deg; s='+' if dec>=0 else '-'; d=abs(dec); dd=int(d); dm=int((d-dd)*60)
    return f'{h:02d}{int(m*10):03d}{s}{dd:02d}{dm:02d}'
def precise(c):
    return c.to_string('hmsdms',sep='',precision=2).replace(' ','')
rows=[]
for k in KEEP:
    p=PAIRS.loc[k]; ids=[int(p.id1),int(p.id2)]
    a,b=sorted(ids,key=lambda i:S.loc[i].phot_g_mean_mag)         # A = brighter in G
    A,B=S.loc[a],S.loc[b]; sb1=int(p.id1)
    ep=float(A.ref_epoch)
    cA,cB=coord(A,ep),coord(B,ep); rho,theta=sep_pa(cA,cB)
    c2000=coord(A,2000.0)
    # 2MASS: match each component at the 2MASS epoch
    T=readviz(CACHE/f'2mass_{int(p.id1)}.tsv')
    m2=None
    if len(T):
        tm=Time(T.JD.astype(float).values[0],format='jd').jyear
        pa_,pb_=coord(A,tm),coord(B,tm)
        tc=SkyCoord(T.RAJ2000.values*u.deg,T.DEJ2000.values*u.deg)
        ia=np.argmin(tc.separation(SkyCoord(pa_.ra,pa_.dec)).arcsec); ib=np.argmin(tc.separation(SkyCoord(pb_.ra,pb_.dec)).arcsec)
        da=tc[ia].separation(SkyCoord(pa_.ra,pa_.dec)).arcsec; db=tc[ib].separation(SkyCoord(pb_.ra,pb_.dec)).arcsec
        if ia!=ib and da<1.0 and db<1.0:
            r2,t2=sep_pa(tc[ia],tc[ib])
            # change in relative position B-A (arcsec, east/north) between 2MASS and Gaia
            def rel(x,y): return np.array([ (y.ra.deg-x.ra.deg)*np.cos(np.radians(x.dec.deg))*3600,(y.dec.deg-x.dec.deg)*3600])
            d_obs=rel(cA,cB)-rel(tc[ia],tc[ib]); dt=ep-tm
            d_bg=np.array([A.pmra,A.pmdec])*dt/1000   # if B were a fixed background star, B-A would change by -muA*dt; magnitude shown
            m2=dict(epoch2=tm,rho2=r2,theta2=t2,dmove=np.hypot(*d_obs),bgmove=np.hypot(*d_bg),J_A=T.Jmag.values[ia],J_B=T.Jmag.values[ib],m2a=T['2MASS'].values[ia].strip(),m2b=T['2MASS'].values[ib].strip(),off_a=da,off_b=db)
    # physical tests
    w=np.average([A.parallax,B.parallax],weights=[A.parallax_error**-2,B.parallax_error**-2])
    dplx=(A.parallax-B.parallax)/np.hypot(A.parallax_error,B.parallax_error)
    dmu=np.hypot(A.pmra-B.pmra,A.pmdec-B.pmdec); emu=np.sqrt(((A.pmra-B.pmra)**2*(A.pmra_error**2+B.pmra_error**2)+(A.pmdec-B.pmdec)**2*(A.pmdec_error**2+B.pmdec_error**2)))/max(dmu,1e-9)
    dist=1000/w; s_au=rho*dist; vt=4.74047*dmu/w; evt=4.74047*emu/w
    MA=A.phot_g_mean_mag-5*np.log10(dist/10); MB=B.phot_g_mean_mag-5*np.log10(dist/10)
    mA,mB=mass(MA),mass(MB); msys=mA+mB+(0.5 if True else 0)   # +0.5 Msun allowance for the unseen SB1 secondary
    vesc=np.sqrt(2*6.674e-11*msys*1.989e30/(s_au*1.496e11))/1e3
    # radial velocity: companion vs SB1 systemic velocity
    other=b if sb1==a else a; oth=S.loc[other]
    gam=O.loc[sb1].center_of_mass_velocity if sb1 in O.index else np.nan; egam=O.loc[sb1].center_of_mass_velocity_error if sb1 in O.index else np.nan
    drv=(oth.radial_velocity-gam) if np.isfinite(oth.radial_velocity) else np.nan; edrv=np.hypot(oth.radial_velocity_error,egam) if np.isfinite(oth.radial_velocity) else np.nan
    # chance alignment from the local field
    F=pd.read_csv(CACHE/f'field_{int(p.id1)}.csv'); fr=SkyCoord(F.ra.values*u.deg,F.dec.values*u.deg).separation(SkyCoord(A.ra*u.deg,A.dec*u.deg)).deg.max()
    F=F[~F.source_id.isin(ids)]
    tol=max(1.0,3*dmu)
    like=(np.hypot(F.pmra-A.pmra,F.pmdec-A.pmdec)<tol)&(abs(F.parallax-w)<3*np.hypot(F.parallax_error,0.03))
    n_like=int(like.sum()); area=np.pi*(fr*3600)**2; expect=(n_like+1)*np.pi*rho**2/area   # +1: conservative
    rows.append(dict(wds=wds_id(c2000),coord_2000=precise(c2000),A=a,B=b,sb1=sb1,sb1_period_d=round(float(p.period),4),
        epoch=ep,theta=theta,rho=rho,G_A=A.phot_g_mean_mag,G_B=B.phot_g_mean_mag,bprp_A=A.bp_rp,bprp_B=B.bp_rp,
        plx_A=A.parallax,eplx_A=A.parallax_error,plx_B=B.parallax,eplx_B=B.parallax_error,dplx_sigma=dplx,
        pmra_A=A.pmra,pmdec_A=A.pmdec,pmra_B=B.pmra,pmdec_B=B.pmdec,dmu=dmu,edmu=emu,dist_pc=dist,s_au=s_au,
        vt=vt,evt=evt,mass_A=mA,mass_B=mB,vesc=vesc,ruwe_A=A.ruwe,ruwe_B=B.ruwe,rv_comp=oth.radial_velocity,gamma=gam,drv=drv,edrv=edrv,
        field_deg=fr,n_like=n_like,p_chance=expect,**(m2 or {})))
R=pd.DataFrame(rows); R.to_csv('pairs.csv',index=False,float_format='%.6g')
pd.set_option('display.width',250)
print(R[['wds','sb1_period_d','theta','rho','G_A','G_B','dplx_sigma','dmu','edmu','vt','evt','vesc','s_au','drv','edrv','n_like','field_deg','p_chance','epoch2','rho2','theta2','dmove','bgmove']].round(3).to_string())
