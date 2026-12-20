"""Inspect the public DR4 SB1 outlier without changing the doubles cache."""
import sys
from pathlib import Path
import pandas as pd
import numpy as np
from astropy.timeseries import LombScargle
from scipy.optimize import brentq, least_squares

HERE = Path(__file__).resolve().parent
SOURCE = '2057684098122582656'
DATA = HERE / 'checks' / f'epochs_{SOURCE}.csv'


def extract():
    import tempfile
    import subprocess
    # Run the range reader in isolation. It caches by input filename alone.
    code = """
import sys
sys.path.insert(0, sys.argv[1])
from doubles import fetch_epoch as rv
rv.targets[:] = [int(sys.argv[2])]
rv.fields.extend(['rv_assumed_sb2','raw_radial_velocity_error','emission_lines'])
rv.Path('cache').mkdir()
t = rv.pa.concat_tables(list(rv.fetch())).to_pandas()
assert set(t.source_id) == set(rv.targets) and t.transit_id.is_unique
t.sort_values('obs_time_rv').to_csv(sys.argv[3], index=False)
"""
    with tempfile.TemporaryDirectory() as temp:
        subprocess.run([sys.executable, '-c', code, str(HERE.parents[1]), SOURCE,
                        str(DATA)], cwd=temp, check=True, timeout=210)


def model(t, period, periastron, omega, e, k, gamma):
    m = (t - periastron) * (2*np.pi/period)
    E = m.copy()
    for _ in range(12):
        E -= (E-e*np.sin(E)-m)/(1-e*np.cos(E))
    assert np.max(abs(E-e*np.sin(E)-m)) < 1e-9
    v = np.arctan2(np.sqrt(1-e**2)*np.sin(E), np.cos(E)-e)
    return gamma + k*(np.cos(v+omega)+e*np.cos(omega))


def row(prefix):
    table = pd.read_csv(DATA.with_name(f'{prefix}_{SOURCE}.csv'),dtype={'source_id':str})
    assert list(table.source_id) == [SOURCE]
    return table.iloc[0]


def audit(d):
    o, star = row('orbit'), row('light')
    assert star.grvs_mag > 12 and star.astrometric_excess_noise == 0
    t = d.obs_time_rv.to_numpy() - (star.ref_epoch-2010)*365.25
    y, dy = d.radial_velocity.to_numpy(), d.radial_velocity_error.to_numpy()
    valid = d.rv_validity_flag.to_numpy()
    blend = (d.radial_velocity_status.to_numpy() & (3 << 55)) != 0
    retained = valid & (d.outlier_status.to_numpy()==0)
    clean = retained & ~blend
    assert np.isfinite(y).sum()==o.rv_n_obs_primary and clean.sum()==o.rv_n_good_obs_primary
    print(d.groupby(['rv_invalid_reason','outlier_status',blend]).size())
    params = [o.period, o.t_periastron, np.radians(o.arg_periastron),
              o.eccentricity, o.semi_amplitude_primary, o.center_of_mass_velocity]
    pred = model(t,*params)
    chi = ((pred-y)/dy)**2
    np.testing.assert_allclose(chi[clean].sum(),o.obj_func_value,atol=2e-5)
    i = np.argmax(np.where(clean, y, -np.inf))
    print('Maximum',d.transit_id.iloc[i], y[i],dy[i], 'prediction',pred[i])
    print('Largest clean velocity excluding maximum',max(y[clean & (y<y[i])]))
    for label, mask in [('clean',clean),('blended',retained & blend),
                        ('flagged unblended',valid & ~retained & ~blend),('valid',valid)]:
        flat = np.average(y[mask],weights=dy[mask]**-2)
        print(label,mask.sum(),'published chi2',chi[mask].sum(),
              'constant chi2',np.sum(((y[mask]-flat)/dy[mask])**2))
    # Compare a local six-parameter fit with a separate, broad sinusoid screen.
    grid = np.linspace(1/100,1,40001)
    def power(mask):
        ls = LombScargle(t[mask],y[mask],dy[mask])
        a = ls.power(grid,method='cython')
        b = ls.power(1/o.period)
        print('sine best days, power, catalog power',1/grid[a.argmax()],max(a),b)
        return a
    score = power(clean)
    power(valid)
    def fit(mask, start=params, width=.015):
        result = least_squares(lambda x: (model(t[mask],*x)-y[mask])/dy[mask],start,
                               bounds=([start[0]-width,-120,-12,0,0,-1000],
                                       [start[0]+width,120,12,.8,1500,1000]),max_nfev=2000)
        assert result.success
        p,_,_,e,k,_ = result.x
        f = 1.036149e-7 * p*k**3*(1-e**2)**1.5
        return [float(z) for z in (p,e,k,f,2*result.cost,model(t,*result.x)[i],
                                   result.x[1],result.x[2],result.x[5])]
    print('local P, e, K, f, chi2, predicted maximum epoch')
    print('full',fit(clean))
    loo = {j:fit(clean & (np.arange(len(d))!=j)) for j in np.flatnonzero(clean)}
    print('omit maximum',loo[i])
    print('other deletion K range',np.ptp([v[2] for j,v in loo.items() if j!=i]),
          'extrema',np.percentile([v[2] for j,v in loo.items() if j!=i],[0,100]))
    power(clean & (np.arange(len(d))!=i))
    # Separate trial frequencies by a Rayleigh interval. Each initial sine has
    # four versions with the same mean longitude but different periastra.
    span = np.ptp(t[clean])
    freqs, fits = [], []
    for j in score.argsort()[::-1]:
        freq = grid[j]
        if any(abs(freq-a)<1/span for a in freqs):
            continue
        freqs.append(freq)
        angle = 2*np.pi*freq*t[clean]
        design = np.column_stack((np.cos(angle),np.sin(angle),np.ones_like(angle)))
        c,s,g = np.linalg.lstsq(design/dy[clean,None],y[clean]/dy[clean],rcond=None)[0]
        trials = [fit(clean,[1/freq,u/freq,np.arctan2(-s,c)+2*np.pi*u,
                             .1,np.hypot(c,s),g],.6/(span*freq**2))
                  for u in (0,.25,.5,.75)]
        fits.append(min(trials,key=lambda x:x[4]))
        if len(freqs)==20:
            break
    top = sorted(fits,key=lambda x:x[4])
    print('trial fits, last columns T0, omega in radians, gamma')
    for trial in top[:4]:
        print(np.round(trial,7))
    print('fits within 2 of catalog chi2',sum(x[4]<=o.obj_func_value+2 for x in top))
    # Independently evaluate the competing alias at a stricter eccentricity
    # ceiling. These rounded parameters are a numerical counterexample.
    p,T,w,e,K,g = 1.32408428,.261206969,1.03627505,.6,297.405383,8.71470979
    mean = 2*np.pi*((t[clean]-T)/p % 1)
    E = np.array([brentq(lambda z:z-e*np.sin(z)-m,0,2*np.pi) for m in mean])
    rv = g+K*((1-e**2)*np.cos(E)*np.cos(w)
              -np.sqrt(1-e**2)*np.sin(E)*np.sin(w))/(1-e*np.cos(E))
    np.testing.assert_allclose(rv,model(t[clean],p,T,w,e,K,g),atol=1e-6)
    alt = np.sum(((rv-y[clean])/dy[clean])**2)
    assert alt < o.obj_func_value+2
    print('e=0.6 independent alternative chi2 and f',alt,1.036149e-7*p*K**3*(1-e**2)**1.5)


if __name__ == '__main__':
    if not DATA.exists():
        extract()
    df = pd.read_csv(DATA, dtype={'source_id':str,'transit_id':str})
    assert set(df.source_id) == {SOURCE} and df.transit_id.is_unique
    audit(df)
