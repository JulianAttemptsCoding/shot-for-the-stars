"""Apply the TESS orbit to independent data without tuning period or phase."""
import numpy as np
import pandas as pd
from astropy.constants import GM_sun
from astropy.coordinates import get_body_barycentric
from astropy.table import Table
from astropy.time import Time
from measure import ROOT,CACHE,TARGET,save,fit
from fetch import ID


def infrared(coef):
    d = Table.read(CACHE/'alias_neo',format='ascii.ipac').to_pandas().sort_values('mjd')
    d = d[(d.cc_flags=='0000') & (d.ph_qual=='AA') & (d.qual_frame>0)].copy()
    time = Time(d.mjd.to_numpy(),format='mjd',scale='utc').tdb
    delta = TARGET.cartesian.xyz.value @ get_body_barycentric('earth',time).xyz.value
    d['t'] = time.jd-2457000+delta*499.004784/86400
    d['visit'] = (d.mjd.diff()>5).cumsum()
    for band in ['w1','w2']:
        flux = d[band+'mpro']
        d[band] = flux-flux.groupby(d.visit).transform('median')
    origin,period,shift = coef
    def predict(offset):
        k = np.rint((d.t.values-origin-offset)*2/period).astype(int)
        return k, (d.t.values-origin-offset-k*period/2-shift*(k%2))*24
    d['k'],d['hours'] = predict(0)
    inside = d[abs(d.hours)<1.5]
    hits = (d.w1>.2)&(d.w2>.2)
    offsets = np.linspace(.15,period/2-.15,2000)
    controls = [int(sum((abs(predict(x)[1])<1.5)&hits)) for x in offsets]
    print('IR clean, inside, visits, joint >0.2, outside, max shifted:',
          len(d),len(inside),inside.visit.nunique(),hits.sum(),sum(hits&(abs(d.hours)>=1.5)),max(controls))
    print(inside[['mjd','hours','visit','w1','w2','k']].round(4).to_string(index=False))
    save(d[['mjd','t','visit','k','hours','w1','w2','qual_frame']],'infrared.csv')


def gaia(coef):
    def row(name):
        a = pd.read_csv(CACHE/('alias_'+name))
        assert len(a)==1 and a.source_id.iloc[0]==ID
        return a.iloc[0]
    eb,rv,old = row('eb'),row('orbit'),row('dr3orbit')
    d = pd.read_csv(CACHE/'harmonics.csv')
    assert len(d)<500
    d['ratio'] = 1/(d.frequency*d.period)
    s = d[abs(d.ratio-d.ratio.round())<.005].sort_values('ratio',ascending=False)
    assert s.source_id.iloc[0]==ID and rv.solution_type=='SB2'
    save(s,'screen.csv')
    p = coef[1]
    print('screen',len(d),len(s),'Gaia EB, DR3 SB2, DR4 SB2, TESS, ratio',
          1/eb.frequency,old.period,rv.period,p,1/eb.frequency/p)
    k1,k2 = rv.semi_amplitude_primary,rv.semi_amplitude_secondary
    factor = p*86400*1e9*(1-rv.eccentricity**2)**1.5*(k1+k2)**2/(2*np.pi*GM_sun.value)
    print('M sin^3 i (solar)',factor*k2,factor*k1)
    # The eclipse model uses days in TCB. Compare a primary model epoch to TDB.
    epoch = Time(2455197.5+eb.reference_time+eb.derived_primary_ecl_phase/eb.frequency,
                 format='jd',scale='tcb').tdb.jd-2457000
    k = round((epoch-coef[0])*2/p)
    print('Gaia primary model vs TESS clock (k, minutes)',k,
          (epoch-coef[0]-k*p/2-coef[2]*(k%2))*1440)
    save(pd.DataFrame(dict(source_id=[ID],gaia_eb_days=[1/eb.frequency],
        dr3_sb2_days=[old.period],dr4_sb2_days=[rv.period],dr4_sb2_error=[rv.period_error],
        k1_kms=[k1],k2_kms=[k2],eccentricity=[rv.eccentricity],tess_days=[p],
        period_ratio=[1/eb.frequency/p],m1_sin3i=[factor*k2],m2_sin3i=[factor*k1])),'orbit.csv')
    nearby = pd.read_csv(CACHE/'alias_near')
    assert nearby.iloc[0].source_id==ID
    save(nearby.head(5),'neighbors.csv')


if __name__=='__main__':
    coef = fit(pd.read_csv(ROOT/'eclipses.csv'))
    gaia(coef)
    infrared(coef)
