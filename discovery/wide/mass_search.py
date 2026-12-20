"""Exploratory screen for unusually large SB1 mass functions. No companion classification."""
from concurrent.futures import ThreadPoolExecutor
import math
import numpy as np
import pandas as pd
from astropy.constants import G, M_sun
from fetch import OUT, CACHE
from links import query


def mass_function(data):
    period=data.period*86400
    k=data.semi_amplitude_primary*1000
    return period*k**3*(1-data.eccentricity**2)**1.5/(2*math.pi*G.value*M_sun.value)


def lower_secondary(f,m):
    lo,hi=0.,100.
    for _ in range(70):
        x=(lo+hi)/2
        if x**3/(x+m)**2<f:
            lo=x
        else:
            hi=x
    return hi


def select():
    path=OUT/'mass_targets.csv'
    if path.exists():
        return pd.read_csv(path)
    d=pd.read_csv(CACHE/'probe_dec17.csv')
    assert len(d)==30000
    d['mf']=mass_function(d)
    d['mg']=d.phot_g_mean_mag+5*np.log10(d.parallax)-10
    t=d[(d.mg>3)&(d.rv_n_obs_primary>=25)&(d.period>2)&(d.eccentricity<.5)]
    sample=t[t.mf>.4].sort_values('mf',ascending=False)
    print(len(t),len(sample))
    sample.to_csv(path,index=False)
    return sample


def run():
    d=select()
    ids='('+','.join(map(str,d.source_id))+')'
    requests={
      'sb1details':'SELECT source_id,solution_type,period,period_error,eccentricity,eccentricity_error,semi_amplitude_primary,semi_amplitude_primary_error,significance,flags,gof,rv_n_obs_primary,rv_n_good_obs_primary,conf_spectro_period,n_significant_periods FROM gaiadr4.nss_two_body_orbit',
      'sb1rvs':'SELECT source_id,radial_velocity_single_is_valid,rv_amplitude_robust,rv_nb_stat_transits,rv_nb_deblended_transits,rv_interquartile_range_robust,fraction_double_lined FROM gaiadr4.all_source_rvs',
      'sb1mass':'SELECT source_id,m1,m1_lower,m1_upper,m2_lower,combination_method,flag FROM gaiadr4.nss_masses',
      'sb1light':'SELECT source_id,bp_rp,phot_variable_flag,phot_g_mean_mag FROM gaiadr4.gaia_source',
      'sb1dr3':'SELECT source_id,nss_solution_type,period,semi_amplitude_primary FROM gaiadr3.nss_two_body_orbit'}
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(query,[(key,q+' WHERE source_id IN '+ids) for key,q in requests.items()]))
    np.testing.assert_allclose(mass_function(d),d.mf,rtol=1e-8)
    for m in [.7,1.,1.5]:
        d[f'min_for_{m}']=[lower_secondary(f,m) for f in d.mf]
    for key in ('sb1details','sb1rvs','sb1mass','sb1light'):
        table=pd.read_csv(OUT/f'checks/{key}.csv')
        if key=='sb1details':
            table=table[table.solution_type=='SB1']
        d=d.merge(table.drop(columns=[c for c in table if c in d and c!='source_id']),on='source_id',how='left',validate='one_to_one')
    d['K_over_error']=d.semi_amplitude_primary/d.semi_amplitude_primary_error
    d['span_over_2K']=d.rv_amplitude_robust/(2*d.semi_amplitude_primary)
    d.to_csv(OUT/'mass_review.csv',index=False)
    print(d[['source_id','mf','min_for_1.0','K_over_error','gof','rv_n_good_obs_primary','span_over_2K','m1','m2_lower','bp_rp']].round(2).to_string(index=False))


if __name__=='__main__':
    run()
