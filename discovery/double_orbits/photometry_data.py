from pathlib import Path
import requests,json,time,io,zipfile
import pandas as pd
HERE=Path(__file__).resolve().parent
ASSETS=HERE/'tess'
ASSETS.mkdir(exist_ok=True)
CUT='https://mast.stsci.edu/tesscut/api/v0.1/'
def center(x):
    return dict(ra=round((x.ra1+x.ra2)/2,7),dec=round((x.dec1+x.dec2)/2,7))
def sectors(x):
    p=ASSETS/f'row{x.row:02d}.json'
    if not p.exists():
        r=requests.get(CUT+'sector',params=center(x),timeout=42)
        r.raise_for_status()
        body=r.json()
        assert 'results' in body
        p.write_text(json.dumps(body,indent=2)+'\n')
    return sorted(set(int(v['sector']) for v in json.loads(p.read_text())['results']))
def cut(x,sector):
    target=ASSETS/f'row{x.row:02d}_{sector}.zip'
    if target.exists():return target
    for attempt in range(3):
        try:
            r=requests.get(CUT+'astrocut',params=dict(x=11,y=11,sector=sector,units='px',**center(x)),timeout=(20,155))
            r.raise_for_status()
            with zipfile.ZipFile(io.BytesIO(r.content)) as z:
                assert any(n.endswith('.fits') for n in z.namelist())
                assert z.testzip() is None
            f=target.with_suffix('.tmp')
            f.write_bytes(r.content)
            f.replace(target)
            return target
        except (requests.RequestException,zipfile.BadZipFile,AssertionError):
            if attempt==2:raise
            time.sleep(30*(attempt+1))
def main():
    sample=pd.read_csv(HERE/'prior_screen.csv')
    for i in [15,12,28,0,13]:
        x=next(sample[sample.row==i].itertuples())
        try:print(i,sectors(x),flush=True)
        except Exception as exc:print(i,str(exc)[:90],flush=True)
if __name__=='__main__':main()
