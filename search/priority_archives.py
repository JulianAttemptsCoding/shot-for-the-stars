"""Check the exact shortlist against Gaia DR4 flags, SDSS DR20 and DESI DR1."""
from concurrent.futures import ThreadPoolExecutor
import io

import pandas as pd
import requests

from priority_inputs import CACHE, GAIA, ROOT
from priority_check import save, sky


def queries(ids):
    tap = dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', MAXREC=10000)
    yield 'flags', GAIA, dict(**tap, QUERY=f"""SELECT source_id,has_rvs,has_epoch_rv,
        has_epoch_rvs,has_all_source_rvs_rv FROM gaiadr4.all_source_flags
        WHERE source_id IN ({ids})""")
    yield 'pipeline', GAIA, dict(**tap, QUERY=f"""SELECT source_id,rv_median,
        rv_median_error,rv_invalid_reason,rvs_spec_sig_to_noise,external_apparent_grvs
        FROM gaiadr4.all_source_rvs WHERE source_id IN ({ids})""")
    # Same rectangle in every survey, enclosing the 8 arcmin aperture.
    for table in ['mwm_boss_allstar','mwm_apogee_allstar','specObjAll','apogeeStar']:
        query = f"""SELECT TOP 10000 ra,dec FROM {table}
                    WHERE ra BETWEEN 19.55 AND 20.22 AND dec BETWEEN 57.30 AND 57.68"""
        yield table, 'https://skyserver.sdss.org/dr20/SkyServerWS/SearchTools/SqlSearch', dict(cmd=query,format='csv')
    yield 'desi_mws', 'https://datalab.noirlab.edu/tap/sync', dict(**tap, QUERY="""
        SELECT target_ra AS ra,target_dec AS dec FROM desi_dr1.mws
        WHERE target_ra BETWEEN 19.55 AND 20.22 AND target_dec BETWEEN 57.30 AND 57.68""")


def retrieve(job):
    name, url, params = job
    path = CACHE/f'west_archive_{name}.csv'
    if not path.exists():
        r = requests.get(url, params=params, timeout=100)
        r.raise_for_status()
        text = r.text.replace('\r','').removeprefix('#Table1\n')
        if not text.startswith(('source_id,','ra,dec')):
            raise ValueError((name,text[:200]))
        df = pd.read_csv(io.StringIO(text))
        if len(df) >= 10000:
            raise ValueError('truncated '+name)
        path.write_text(text,encoding='utf8',newline='\n')
    return name, pd.read_csv(path)


def main():
    w = pd.read_csv(ROOT/'west_shortlist.csv',dtype={'region':str})
    w = w[w.region=='91779']
    assert w.source_id.nunique() == len(w) == 22
    assert w.ra.between(19.56,20.21).all() and w.dec.between(57.31,57.67).all()
    with ThreadPoolExecutor(4) as pool:
        tables = dict(pool.map(retrieve,queries(','.join(w.source_id.astype(str)))))
    flags = tables.pop('flags')
    assert set(flags.source_id) == set(w.source_id)
    info = flags.merge(tables.pop('pipeline'), on='source_id', how='left', validate='1:1')
    print(save(info.sort_values('source_id'),'rvs_flags').groupby(
        ['has_rvs','has_epoch_rvs','has_epoch_rv']).size())
    print(info.rv_median.count(),'non-null medians')
    rows = []
    for name, d in tables.items():
        assert not d[['ra','dec']].isna().any().any()
        sep = sky(w.ra,w.dec).match_to_catalog_sky(sky(d.ra,d.dec))[1].arcsec if len(d) else None
        rows.append(dict(table=name, rows=len(d), nearest_arcsec=min(sep) if len(d) else None,
                         within5=int(sum(sep<5)) if len(d) else 0))
    print(save(rows,'archives'))


if __name__ == '__main__':
    main()
