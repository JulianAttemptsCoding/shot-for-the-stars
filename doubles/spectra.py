"""Query SDSS DR17 optical and APOGEE spectra with positive controls."""
from pathlib import Path
import requests, concurrent.futures
def get(task):
    kind,n=task
    ra,dec=map(float,n.split(','))
    url='https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch'
    if kind=='apo':
        q=f'SELECT TOP 12 apogee_id,ra,dec,vhelio_avg,vscatter FROM apogeeStar WHERE ra BETWEEN {ra-.007} AND {ra+.007} AND dec BETWEEN {dec-.004} AND {dec+.004}'
    else:
        q=f'SELECT TOP 12 s.specObjID,s.ra,s.dec,s.class,s.z,s.zErr FROM dbo.fGetNearbySpecObjEq({n},0.25) n JOIN SpecObj s ON s.specObjID=n.specObjID'
    dest=Path(__file__).parent.parent/'search/groups'/('j'+kind+n.split(',')[0])
    if not dest.exists():
        r=requests.get(url,params={'cmd':q,'format':'csv'},timeout=30)
        r.raise_for_status()
        dest.write_bytes(r.content)
    lines=dest.read_text().splitlines()
    assert lines[0]=='#Table1' and lines[1].startswith(('apogee_id','specObjID'))
    return kind,n,len(lines)-2

if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        for k,control in [('sdss','185.72875,15.82239'),('apo','266.4168,-29.0078')]:
            rows=list(pool.map(get,[(k,n) for n in ['113.77813192,-12.20947425','79.4724,54.0337',control]]))
            assert rows[-1][2]>0
            print(rows)
