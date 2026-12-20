"""Cross-identify the full original sample and extra astrometric companions, by public source IDs."""
from fields import *
import csv

def simbad(ids):
    folder=ROOT/'identities'
    folder.mkdir(exist_ok=True)
    tag='simbad_sources'
    p=folder/(tag+'.csv')
    if not p.exists():
        clause=','.join("'Gaia DR3 "+i+"'" for i in ids)
        query="""SELECT i.id,b.main_id,b.oid,b.otype,b.ra,b.dec,b.nbref,b.sp_type,b.rvz_radvel,b.rvz_bibcode 
FROM ident i JOIN basic b ON i.oidref=b.oid WHERE i.id IN ("""+clause+')'
        for wait in (0,65,140,245):
            if wait:time.sleep(wait)
            r=requests.get('https://simbad.cfa.harvard.edu/simbad/sim-tap/sync',
                           params=dict(REQUEST='doQuery',FORMAT='csv',LANG='ADQL',QUERY=query),timeout=100)
            if r.status_code not in (503,429,502,504):break
        if not r.ok or 'main_id' not in r.text[:175]:
            raise ValueError((r.status_code,r.text[-360:]))
        p.write_bytes(r.content)
        p.with_suffix('.adql').write_text(query)
    return pd.read_csv(p,dtype=str)

def main():
    mapping=pd.read_csv(FOLDER/'dr3_neighbourhood.csv',dtype=str)
    extra=pd.read_csv(FOLDER/'extra_d3.csv',dtype=str)
    allids=pd.concat([mapping,extra]).drop_duplicates('source_id')
    ids=allids.loc[allids.probable_match=='true','dr3_source_id'].tolist()
    assert all(x.isdecimal() for x in ids)
    adql='SELECT source_id,nss_solution_type,period,period_error FROM gaiadr3.nss_two_body_orbit WHERE source_id IN ('+','.join(ids)+')'
    fetch('all_old_orbits',adql)
    cat=simbad(ids)
    print('SIMBAD',len(cat),len(ids),'requested')
if __name__=='__main__':main()
