"""CD-77 721, perspective check in the companion frame at a common distance."""
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord
from outer_audit import CD, FAR, OUT, axes, project


def covariance(s):
    err = np.array([s.parallax_error,s.pmra_error,s.pmdec_error])
    corr = np.array([[1,s.parallax_pmra_corr,s.parallax_pmdec_corr],
                     [s.parallax_pmra_corr,1,s.pmra_pmdec_corr],
                     [s.parallax_pmdec_corr,s.pmra_pmdec_corr,1]])
    return corr*np.outer(err,err)


def main():
    d=pd.read_csv(OUT/'checks/colors.csv').set_index('source_id')
    a,b=d.loc[CD],d.loc[FAR]
    gamma=pd.read_csv(OUT/'checks/extra_orbits.csv').query("source_id==@CD and solution_type=='SB1'").iloc[0]
    # Independent check via Astropy's Cartesian velocity, without using axes(a).
    def coord(s,rv):
        return SkyCoord(ra=s.ra*u.deg,dec=s.dec*u.deg,distance=(1000/a.parallax)*u.pc,
          pm_ra_cosdec=s.pmra*u.mas/u.yr,pm_dec=s.pmdec*u.mas/u.yr,radial_velocity=rv*u.km/u.s)
    home=coord(a,gamma.center_of_mass_velocity)
    peer=coord(b,0)
    delta=(home.velocity.d_xyz-peer.velocity.d_xyz).value
    los=peer.cartesian.xyz.value/peer.distance.value
    predicted=delta@los
    speed=np.linalg.norm(delta-predicted*los)
    assert np.allclose([speed,predicted],project(a,b),atol=2e-6)
    separation=home.separation(peer).arcsec
    au=separation*1000/a.parallax
    print('separation, au, vt, ideal RV, mass floor',separation,au,speed,predicted,au*speed**2/1774)
    rng=np.random.default_rng(577938)
    n=100000
    def draws(s):
        return rng.multivariate_normal([s.parallax,s.pmra,s.pmdec],covariance(s),size=n).T
    pl,ma,md=draws(a)
    _,ba,bd=draws(b)
    k=4.74047046/pl
    v=axes(b)@axes(a).T@np.array([k*ma,k*md,rng.normal(gamma.center_of_mass_velocity,gamma.center_of_mass_velocity_error,n)])
    vt=np.hypot(v[0]-ba*k,v[1]-bd*k)
    print('formal 16,50,84 percentiles vt and minimum total mass',
          np.percentile(vt,[16,50,84]),np.percentile(separation*1000/pl*vt**2/1774,[16,50,84]))
    out=[]
    for mass in (1.6,2,3):
        for factor in (1,1.5,2):
            esc=np.sqrt(1774*mass/(au*factor))
            allowance=np.sqrt(esc**2-speed**2) if esc>=speed else None
            out.append(dict(solar_masses=mass,separation_factor=factor,escape=esc,
                            projected_speed=speed,possible_at_central_values=esc>=speed,
                            ideal_secondary_rv=predicted,radial_allowance=allowance))
    pd.DataFrame(out).to_csv(OUT/'outer_limits.csv',index=False)


if __name__=='__main__':
    main()
