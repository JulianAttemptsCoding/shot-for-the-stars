"""Compare historical distance estimates to Ward et al. (2020), Appendix A."""
import numpy as np
import pandas as pd
from priority_check import sky, save, ROOT, CACHE
from priority_inputs import fetch, GAIA


def compare():
    w = pd.read_csv(ROOT/'west_shortlist.csv', dtype={'region':str})
    w = w[w.region=='91779'].copy()
    d = pd.read_csv(CACHE/'priority_dr2.csv')
    coords = sky(w.ra, w.dec)
    idx, sep, _ = coords.match_to_catalog_sky(sky(d.ra,d.dec))
    assert len(set(idx)) == len(w) == 22 and sep.arcsec.max()<.1
    assert max(abs(w.phot_g_mean_mag-d.phot_g_mean_mag.values[idx]))<.1
    w['dr2_id'] = d.source_id.values[idx]
    w['match_arcsec'] = sep.arcsec
    w['offset_pc'] = 3145*np.sin(coords.separation(sky(20.,58.59)).rad)
    query = 'SELECT * FROM external.gaiadr2_geometric_distance WHERE source_id IN (' + ','.join(w.dr2_id.astype(str)) + ')'
    fetch(('dist',GAIA,query))
    t = pd.read_csv(CACHE/'priority_dist.csv').rename(columns={'source_id':'dr2_id'})
    out = w[['source_id','dr2_id','match_arcsec','offset_pc']].merge(t,on='dr2_id',validate='1:1')
    assert len(out)==22
    return out


if __name__ == '__main__':
    print(save(compare(),'ward').describe().T)
