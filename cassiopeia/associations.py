"""Gaia DR4 published multiplicity and source-environment tables."""
from pathlib import Path
import pandas as pd
import requests
import time
root=Path(__file__).resolve().parent
data=root/'data'
out=root/'results'
tables=['nss_multiplicity','nss_resolved_pair','nss_resolved_pair_supp','optical_pair','resolved_pair_orbit','nss_acceleration_astro','nss_acceleration_astro_supp','nss_two_body_orbit','nss_two_body_orbit_supp','gaia_source_environment']
def targets():
    m=pd.read_csv(out/'bright.csv')
    pair=pd.read_csv(out/'close_sources.csv')
    return sorted(set(m.source_id)|set(pair.source_id))
def query(table):
    ids='('+','.join(map(str,targets()))+')'
    fields='source_id'
    keys=['source_id']
    if 'pair' in table:
        fields+=',source_id_secondary'
        keys.append('source_id_secondary')
    if table=='optical_pair':fields+=',separation,acceleration_flag'
    if table.startswith('nss_resolved_pair'):fields+=',solution_type,physical_flags'
    if table=='nss_multiplicity':fields+=',number_of_pairs'
    if table=='gaia_source_environment':
        fields+=',parent_source_id,astrometric_duplicate_source_id'
        keys.append('parent_source_id')
    return 'SELECT TOP 5000 '+fields+' FROM gaiadr4.'+table+' WHERE '+' OR '.join(k+' IN '+ids for k in keys)
def retrieve(t):
    f=data/('assoc_'+t+'.csv')
    if f.exists():return
    r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query(t)),timeout=120)
    if not r.content.startswith(b'source_id'):
        raise ValueError((t,r.status_code,r.text[:200]))
    f.write_bytes(r.content)
def fetch():
    pending=tables
    for attempt in range(3):
        errors={}
        for t in pending:
            try:retrieve(t)
            except (requests.RequestException,ValueError) as exc:errors[t]=str(exc)[:150]
        if not errors:return
        pending=list(errors)
        if attempt<2:time.sleep(8*(attempt+1))
    raise RuntimeError(errors)
def check():
    leads=pd.read_csv(out/'pair_candidates.csv')
    ids=set(leads.source_id)|set(leads.primary)
    rows=[]
    for t in tables:
        d=pd.read_csv(data/('assoc_'+t+'.csv'),dtype=str)
        assert len(d)<5000
        matches=set()
        for col in ['source_id','source_id_secondary','parent_source_id','astrometric_duplicate_source_id']:
            if col in d:matches|=set(d[col].dropna().astype('int64'))&ids
        rows.append([t,len(targets()),len(d),len(matches)])
    result=pd.DataFrame(rows,columns='table queried rows identifiers_in_five_pairs'.split())
    result.to_csv(out/'pair_archive.csv',index=False)
    assert result.identifiers_in_five_pairs.sum()==0
if __name__=='__main__':check()
