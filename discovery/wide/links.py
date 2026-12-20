"""Public cross-check of 11 shortlisted pairs, with known pairs as controls."""
import io
import re
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import requests

from fetch import OUT, TAP


def query(job):
    key, q = job
    path = OUT / ('checks/'+key+'.csv')
    if path.exists():
        return
    r = requests.post(TAP, data=dict(REQUEST='doQuery', LANG='ADQL',FORMAT='csv', QUERY=q),timeout=90)
    if not r.ok or r.content.startswith(b'<'):
        print(key, r.status_code, r.text[:230], flush=True)
        return
    d = pd.read_csv(io.BytesIO(r.content),dtype=str)
    assert len(d)<1000 and any(c.startswith('source_id') for c in d.columns)
    d.to_csv(path,index=False)
    print(key,len(d),flush=True)


def viz(x):
    path = OUT/f'checks/viz{x.primary}.tsv'
    if not path.exists():
        r = requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',
                         params={'-source':'J/MNRAS/506/2269/catalog,B/wds/wds,II/246/out',
                                 '-c':f'{x.ra:.8f} {x.dec:+.8f}','-c.rs':35,'-out.max':100,
                                 '-out.add':'_r','-out':'Source1,Source2,WDS,Disc,2MASS,RAJ2000,DEJ2000,Jmag,Qflg,Cflg'},
                         timeout=55)
        r.raise_for_status()
        if '#Name: II/246/out' not in r.text or '#Name: J/MNRAS/506/2269/catalog' not in r.text:
            print(x.primary,'invalid response',r.text[:140],flush=True)
            return
        path.write_bytes(r.content)
        print(x.primary,len(r.content),flush=True)


def jobs(t):
    ids = sorted(set(t.primary)|set(t.secondary)|{4850065709903561600,4850065709903561728,5951373012009898624,5951373012009897984})
    s = '('+','.join(map(str,ids))+')'
    for name in ['nss_resolved_pair','nss_resolved_pair_supp','resolved_pair_orbit','optical_pair','gbms_multiples']:
        a,b = ('source_id1','source_id2') if name=='gbms_multiples' else ('source_id','source_id_secondary')
        yield name,f'SELECT {a},{b} FROM gaiadr4.{name} WHERE {a} IN {s} OR {b} IN {s}'
    yield 'nss_multiplicity',f'SELECT source_id,related_sources FROM gaiadr4.nss_multiplicity WHERE source_id IN {s}'
    yield 'rvs',f'''SELECT source_id,radial_velocity_single,radial_velocity_single_error,
        radial_velocity_single_is_valid,rv_nb_stat_transits,rv_nb_deblended_transits,
        rv_amplitude_robust,rv_chisq_pvalue FROM gaiadr4.all_source_rvs WHERE source_id IN {s}'''
    yield 'orbits',f'''SELECT source_id,solution_type,period,center_of_mass_velocity,
        center_of_mass_velocity_error FROM gaiadr4.nss_two_body_orbit WHERE source_id IN {s}'''
    yield 'dr3',f'SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,ruwe FROM gaiadr3.gaia_source WHERE source_id IN {s}'


if __name__=='__main__':
    (OUT/'checks').mkdir(exist_ok=True)
    d = pd.read_csv(OUT/'matches.csv')
    t = d[d.shortlist]
    control = d[d.known5 & (d.wds_arcsec<5)].head(2)
    print('control',control.primary.tolist(),flush=True)
    with ThreadPoolExecutor(3) as pool:
        work = [pool.submit(query,j) for j in jobs(t)]
        work += [pool.submit(viz,x) for x in pd.concat([control,t]).itertuples()]
        for item in work:
            try:
                item.result()
            except requests.RequestException as exc:
                print(str(exc)[:125])
