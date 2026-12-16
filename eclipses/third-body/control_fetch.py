"""Download TESScut cutouts for two control eclipsing binaries in the same sectors and cameras."""
import requests, pathlib
from concurrent.futures import ThreadPoolExecutor
CACHE=pathlib.Path('../../search/groups')
CONTROLS={'ctl1':(172.1705519,-70.3355437,[10,11,37,38,64,65]),   # Gaia DR4 5234338972201852160
          'ctl2':(168.7324098,-73.4581227,[11,12,37,38,64,65])}   # Gaia DR4 5226132290431952128
def get(job):
    key,ra,dec,s=job; p=CACHE/f'alias_{key}_s{s}.zip'
    if p.exists(): return p
    r=requests.get('https://mast.stsci.edu/tesscut/api/v0.1/astrocut',params=dict(ra=ra,dec=dec,x=9,y=9,sector=s,units='px'),timeout=300)
    r.raise_for_status(); p.write_bytes(r.content); return p
jobs=[(k,ra,dec,s) for k,(ra,dec,ss) in CONTROLS.items() for s in ss]
if __name__=='__main__':
    with ThreadPoolExecutor(4) as ex:
        for p in ex.map(get,jobs): print(p, p.stat().st_size)
