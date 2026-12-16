"""Matched Gaia XP iron abundance comparisons, conditional on the existing list."""
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

from priority_inputs import GAIA, fetch
from priority_check import CACHE, FIELDS, ROOT, save, sky


def sample():
    d = pd.read_csv(CACHE/'priority_west.csv')
    d['pl'] = d.parallax-d.tentative_parallax_bias
    d = d[(d.phot_g_mean_mag<18.5) & ((d.pl-.34).abs()<.18)]

    def get(k):
        ids = d.source_id.iloc[k:k+180].astype(str)
        query = """SELECT source_id,teff_gspphot,logg_gspphot,feh_gspphot,
                   feh_gspphot_lower,feh_gspphot_upper,ag_gspphot
                   FROM gaiadr4.ap_xp WHERE source_id IN (""" + ','.join(ids) + ')'
        fetch(('chem'+str(k),GAIA,query))
        t = pd.read_csv(CACHE/f'priority_chem{k}.csv')
        assert set(t.source_id.astype(str)) <= set(ids)
        return t

    with ThreadPoolExecutor(3) as pool:
        xp = pd.concat(pool.map(get,range(0,len(d),180)))
    t = d.merge(xp,on='source_id',validate='1:1')
    t = t.dropna(subset=['bp_rp','feh_gspphot','teff_gspphot','logg_gspphot']).copy()
    t['radius'] = sky(t.ra,t.dec).separation(sky(*FIELDS['west'][:2])).arcmin
    w = pd.read_csv(ROOT/'west_shortlist.csv',dtype={'region':str})
    selected = t.source_id.isin(w.loc[w.region=='91779','source_id'])
    assert selected.sum()==22 and (t.radius[selected]<8.1).all()
    return t[selected].sort_values('source_id'), t[(t.radius>10)&(t.radius<36)&~selected].sort_values('source_id')


def scatter(a):
    return np.median(abs(a-np.median(a,axis=-1,keepdims=True)),axis=-1)


def compare(w, field, keys, k, seed):
    # Choose distinct control stars, randomizing target order in each draw.
    rng = np.random.default_rng(seed)
    scales = np.array(list(keys.values()))
    distance = cdist(w[list(keys)]/scales, field[list(keys)]/scales)
    assert np.isfinite(distance).all()
    neighbors = distance.argsort(axis=1)[:,:k]
    fe = field.feh_gspphot.to_numpy()
    draws = 10000
    order = rng.permuted(np.broadcast_to(np.arange(len(w)),(draws,len(w))),axis=1)
    chosen = np.full_like(order,-1)
    for j in range(len(w)):
        options = neighbors[order[:,j]]
        weights = rng.random(options.shape)
        used = (options[:,:,None]==chosen[:,None,:j]).any(axis=2)
        assert not used.all(axis=1).any()
        weights[used] = -1
        chosen[:,j] = options[np.arange(draws),weights.argmax(axis=1)]
    mad = scatter(w.feh_gspphot.to_numpy())
    null = scatter(fe[chosen])
    return dict(n=len(w),pool=k,mad=mad,control_median=np.median(null),
                count_le=int(sum(null<=mad)),trials=draws)


if __name__ == '__main__':
    west, field = sample()
    print(len(field), 'control stars')
    save(west[['source_id','teff_gspphot','logg_gspphot','feh_gspphot',
               'feh_gspphot_lower','feh_gspphot_upper','ag_gspphot']], 'iron')
    rows = []
    for label, keys in [('photometry',dict(phot_g_mean_mag=.5,bp_rp=.12,pl=.06)),
                        ('atmosphere',dict(teff_gspphot=400,logg_gspphot=.2,phot_g_mean_mag=.5,pl=.06))]:
        for cool in (False,True):
            a,b = (west,field) if not cool else (west[west.teff_gspphot<7000],field[field.teff_gspphot<7000])
            for k in [25,50]:
                rows.append(dict(match=label,cool=cool,**compare(a,b,keys,k,420+len(rows))))
    print(save(rows,'iron_test').to_string(index=False))
