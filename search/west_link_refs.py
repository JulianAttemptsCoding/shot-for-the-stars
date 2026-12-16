"""External references for the field connecting the western concentration and HSC 1001."""
from west import folder
import requests
from concurrent.futures import ThreadPoolExecutor
def fetch(name):
    ext={'simbad':'csv','apogee':'tsv'}.get(name,'xml')
    f=folder/('hsc_'+name+'.'+ext)
    if f.exists():return
    if name=='simbad':
        url='https://simbad.harvard.edu/simbad/sim-tap/sync'
        q="SELECT TOP 20000 main_id,otype,ra,dec,pmra,pmdec,plx_value,rvz_radvel,sp_type,nbref FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',18.73,57.63,1.08))"
        params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)
    elif name=='apogee':
        url='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
        params={'-source':'III/286/catalog','-c':'18.73 +57.63','-c.rm':65,'-out.max':10000,'-out.add':'_RAJ,_DEJ'}
    else:
        url='https://lamost.org/dr12/v1.1/'+('med' if name=='med' else '')+'voservice/conesearch'
        params=dict(RA=18.73,DEC=57.63,SR=1.0)
    r=requests.get(url,params=params,timeout=130)
    r.raise_for_status()
    assert {'csv':b'main_id','tsv':b'III/286','xml':b'VOTABLE'}[ext] in r.content[:2000]
    f.write_bytes(r.content)
    print(name,len(r.content),flush=True)
if __name__=='__main__':
    with ThreadPoolExecutor(2) as pool:list(pool.map(fetch,['simbad','apogee','low','med']))
