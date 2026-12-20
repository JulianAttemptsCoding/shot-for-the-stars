"""Bracket a 60 arcsec cone in the public WDS Supplement for each survivor."""
from concurrent.futures import ThreadPoolExecutor
import re
import math
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from fetch import OUT, CACHE

URL='https://www.astro.gsu.edu/wds/Supplement/wdss_summ.txt'


def sky(line):
    ra=(int(line[:2])+int(line[2:4])/60+int(line[4:7])/36000)*15
    dec=(int(line[8:10])+int(line[10:12])/60+int(line[12:14])/3600)*(-1 if line[7:8]==b'-' else 1)
    return ra,dec


def region(row):
    session = requests.Session()
    def read(lo,hi):
        f=CACHE/f'wdss17_{lo}_{hi}.bin'
        if not f.exists():
            r=session.get(URL,headers={'Range':f'bytes={lo*161}-{hi*161-1}','Accept-Encoding':'identity'},timeout=45)
            assert r.status_code==206 and len(r.content)==(hi-lo)*161
            assert r.headers['Content-Range'].startswith(f'bytes {lo*161}-{hi*161-1}/')
            assert re.match(rb'\d{7}[+-]',r.content)
            f.write_bytes(r.content)
            if lo==0 and hi==1:
                (CACHE/'wdss17_size.txt').write_text(r.headers['Content-Range'].split('/')[-1])
        return f.read_bytes()
    read(0,1)
    total=int((CACHE/'wdss17_size.txt').read_text())//161
    lo,hi=0,total
    while hi-lo>7000:
        mid=(lo+hi)//2
        if sky(read(mid,mid+1))[0]<row.ra:
            lo=mid
        else:
            hi=mid
    span=1/60/math.cos(math.radians(abs(row.dec)+1/60))
    for pad in (1500,8000,20000):
        lines=read(max(0,lo-pad),min(total,hi+pad)).splitlines()
        left,right=sky(lines[0])[0],sky(lines[-1])[0]
        if left<row.ra-span and right>row.ra+span:
            points=SkyCoord(*map(list,zip(*map(sky,lines))),unit='deg')
            dist=SkyCoord(row.ra,row.dec,unit='deg').separation(points).arcsec
            i=dist.argmin()
            return dict(primary=row.primary,total=total,ra_lo=left,ra_hi=right,
                        hits60=int(sum(dist<60)),nearest_in_slice=dist[i],record=lines[i].decode('latin1').strip())
    raise ValueError(row.primary)


if __name__=='__main__':
    d=pd.read_csv(OUT/'matches.csv')
    # These four have no exact pair in the six checked Gaia link tables.
    ids=[3470116803875125504,5248201103707836928,5262119477804262528,5779382867667792128]
    shortlist=list(d[d.primary.isin(ids)].itertuples())
    assert len(shortlist)==4
    rows=[region(shortlist[0])]
    print(rows[0],flush=True)
    with ThreadPoolExecutor(2) as pool:
        for row in pool.map(region,shortlist[1:]):
            print(row,flush=True)
            rows.append(row)
    pd.DataFrame(rows).to_csv(OUT/'wdss.csv',index=False)
