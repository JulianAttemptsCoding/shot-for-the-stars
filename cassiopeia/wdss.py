"""Retrieve only the RA interval needed from the fixed-width WDSS summary."""
import requests
from pathlib import Path
root=Path(__file__).resolve().parent
def get_wdss():
    dest=root/'data/wdss_slice.dat'
    if dest.exists():return
    url='https://www.astro.gsu.edu/wds/Supplement/wdss_summ.txt'
    def read(start,end):
        r=requests.get(url,headers={'Range':f'bytes={161*start}-{161*end-1}'},timeout=60)
        if r.status_code!=206 or len(r.content)!=161*(end-start):raise ValueError('WDSS byte range unavailable')
        return r.content
    # Use bracketed offsets on the August 2024 mirror. Check coverage before saving.
    lo,hi=0,500000
    while hi-lo>5000:
        mid=(lo+hi)//2
        if read(mid,mid+1)[:4]<b'0116':lo=mid
        else:hi=mid
    block=read(lo,hi+14000)
    lines=block.splitlines()
    assert lines[0][:4]<b'0116' and lines[-1][:4]>=b'0119'
    assert all(len(l)==160 for l in lines)
    dest.write_bytes(block)
def check():
    import numpy as np
    import pandas as pd
    from astropy.coordinates import SkyCoord
    lines=(root/'data/wdss_slice.dat').read_text(encoding='latin1').splitlines()
    s=pd.read_csv(root/'results/pair_candidates.csv')
    b=pd.read_csv(root/'results/bright.csv')
    pri=b[b.source_id.isin(s.primary)]
    rows=[]
    for l in lines:
        if not '0116'<=l[:4]<'0119':continue
        x=l[117:136].strip()
        if len(x)!=18 or x[9] not in '+-':continue
        try:
            ra=15*(int(x[:2])+int(x[2:4])/60+float(x[4:9])/3600)
            dec=(1 if x[9]=='+' else -1)*(int(x[10:12])+int(x[12:14])/60+float(x[14:])/3600)
            rows.append([ra,dec])
        except ValueError:continue
    field=SkyCoord(np.array(rows),unit='deg')
    print('parsed',len(rows),'total',sum('0116'<=l[:4]<'0119' for l in lines))
    checks=[]
    for name,t in [('bright',pri),('faint',s)]:
        dist=SkyCoord(t.ra,t.dec,unit='deg').match_to_catalog_sky(field)[1].arcsec
        checks.append([name,len(rows),min(dist),sum(dist<5)])
    result=pd.DataFrame(checks,columns='sample wdss_components nearest_arcsec within_5'.split())
    print(result)
    result.to_csv(root/'results/wdss.csv',index=False,float_format='%.4f')
if __name__=='__main__':check()
