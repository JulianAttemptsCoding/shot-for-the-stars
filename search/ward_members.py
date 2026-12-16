"""Direct cross-check against Ward, Kruijssen & Rix (2020), CDS J/MNRAS/495/663."""
import pandas as pd
import requests

from priority_check import FIELDS, save, sky
from priority_inputs import CACHE, GAIA, ROOT, fetch

VIZIER = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'


def catalogue(filename, table, **params):
    path = CACHE/filename
    name = 'J/MNRAS/495/663/'+table
    if not path.exists():
        r = requests.get(VIZIER, params={'-source':name, **params}, timeout=180)
        r.raise_for_status()
        if '#Name: '+name not in r.text or '#ERROR' in r.text:
            raise ValueError('Missing VizieR table '+name)
        path.write_bytes(r.content)
    header = 'GaiaDR2' if table == 'allstars' else 'Assoc'
    with path.open(encoding='utf8') as stream:
        i = next(j for j,line in enumerate(stream) if line.startswith(header+'\t'))
    # The units row may consist entirely of whitespace. Skip physical lines.
    return pd.read_csv(path,sep='\t',skiprows=[*range(i),i+1,i+2])


def records():
    summary = catalogue('ward_a1.tsv','tablea1',**{'-out.max':200})
    allstars = catalogue('ward_all.tsv','allstars',**{'-out.max':'unlimited'})
    two = catalogue('ward2.tsv','allstars',Assoc=2,**{'-out.max':1000})
    counts = allstars.groupby('Assoc').size()
    expected = summary.set_index('Assoc').Nstar.sort_index()
    assert len(expected)==109 and counts.equals(expected)
    assert allstars.GaiaDR2.dtype=='int64'
    # The source catalogue repeats 20 entries in association 79. Preserve raw counts.
    duplicates = allstars[allstars.duplicated()]
    assert duplicates.Assoc.value_counts().to_dict()=={79:20}
    assert len(two)==two.GaiaDR2.nunique()==312 and two.Assoc.eq(2).all()
    assert set(two.GaiaDR2)==set(allstars.loc[allstars.Assoc==2,'GaiaDR2'])
    print(len(allstars),'rows,',allstars.GaiaDR2.nunique(),'distinct DR2 stars')
    return allstars, two.GaiaDR2


def links(allstars):
    w = pd.read_csv(ROOT/'priority_crosswalk.csv')
    options = pd.read_csv(ROOT/'priority_members.csv')
    ids = ','.join(options.dr3_source_id.astype(str))
    fetch(('wardlinks',GAIA,'SELECT dr2_source_id AS source_id,dr3_source_id,angular_distance,magnitude_difference FROM gaiadr3.dr2_neighbourhood WHERE dr3_source_id IN ('+ids+')'))
    d = pd.read_csv(CACHE/'priority_wardlinks.csv').rename(columns={'source_id':'dr2_source_id'})
    assert set(options.dr3_source_id)==set(d.dr3_source_id)
    t = options[['source_id','dr3_source_id','probable_match']].merge(d,on='dr3_source_id')
    t = t.rename(columns={'source_id':'dr4_source_id','angular_distance':'dr2_dr3_mas'})
    t['primary'] = t.dr2_source_id.eq(t.dr4_source_id.map(w.set_index('dr4_source_id').dr2_source_id)) & t.probable_match
    assert t.loc[t.primary,'dr4_source_id'].nunique()==len(w)==22
    t['in_ward'] = t.dr2_source_id.isin(allstars.GaiaDR2)
    save(t.sort_values(['dr4_source_id','dr3_source_id','dr2_source_id']),'ward_links')
    print(len(t),'paths,',t.dr2_source_id.nunique(),'distinct DR2 IDs,',t.in_ward.sum(),'hits')
    return w


def positions(ids):
    parts = []
    for k in range(0,len(ids),156):
        query = 'SELECT source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag FROM gaiadr2.gaia_source WHERE source_id IN (' + ','.join(ids.iloc[k:k+156].astype(str))+')'
        fetch(('wardsky'+str(k),GAIA,query))
        parts.append(pd.read_csv(CACHE/f'priority_wardsky{k}.csv'))
    d = pd.concat(parts).sort_values('source_id')
    assert len(d)==len(ids) and set(d.source_id)==set(ids)
    d['from_seed_arcmin'] = sky(*FIELDS['west'][:2]).separation(sky(d.ra,d.dec)).arcmin
    d.to_csv(ROOT/'priority_ward2.csv',index=False,lineterminator='\n')
    return d


def compare(w, members, allstars):
    dr2 = pd.read_csv(CACHE/'priority_dr2.csv')
    t = w[['dr4_source_id','dr2_source_id']].merge(dr2,left_on='dr2_source_id',right_on='source_id',validate='1:1')
    assert len(t)==22
    out = t[['dr4_source_id','dr2_source_id','ra','dec']].copy()
    out['in_ward2'] = t.dr2_source_id.isin(members.source_id)
    out['in_any_ward'] = t.dr2_source_id.isin(allstars.GaiaDR2)
    idx,sep,_ = sky(t.ra,t.dec).match_to_catalog_sky(sky(members.ra,members.dec))
    out['nearest_ward2_dr2'] = members.source_id.to_numpy()[idx]
    out['separation_arcmin'] = sep.arcmin
    out.sort_values('separation_arcmin').to_csv(ROOT/'priority_ward_matches.csv',index=False,lineterminator='\n')
    print('Closest to a candidate and to the seed (arcmin):',min(sep.arcmin),members.from_seed_arcmin.min())
    print('Candidates and Ward 2 DR2 motion medians:',t[['pmra','pmdec']].median().values,
          members[['pmra','pmdec']].median().values)


if __name__ == '__main__':
    allstars, ids = records()
    compare(links(allstars), positions(ids), allstars)
