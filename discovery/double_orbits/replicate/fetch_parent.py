"""Fetch the second spectroscopic parent in disjoint ID intervals, once."""
import gzip,hashlib,io,json,sys,time
from pathlib import Path
import pandas as pd
import requests

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from gaia_export import QUERY as ORIGINAL
DIGEST='28611a2bbb2739e93cf5a637aef404757f674b334aff3a2e50200a10ee2e8cf1'
assert hashlib.sha256((HERE/'PLAN.md').read_bytes()).hexdigest()==DIGEST
BASE=ORIGINAL.split('FROM gaiadr4')[0]+(HERE/'PLAN.md').read_text(encoding='utf8').split('```sql\n')[1].split('\n```')[0]
TOTAL=6917529027641081856
TAP='https://gea.esac.esa.int/tap-server/tap/sync'

def get_region(i,n):
    lo,hi=TOTAL*i//n,TOTAL*(i+1)//n
    q=BASE+f' AND b.source_id>={lo} AND b.source_id<{hi} AND g.source_id>={lo} AND g.source_id<{hi}'
    key=hashlib.sha256(q.encode()).hexdigest()[:12]
    target=HERE/'chunks'/f'r_{n}_{i}_{key}.csv.gz'
    split=target.with_suffix('.split')
    if not target.exists() and not split.exists():
        target.parent.mkdir(exist_ok=True)
        for attempt in range(3):
            try:
                r=requests.post(TAP,data=dict(LANG='ADQL',QUERY=q,FORMAT='csv',REQUEST='doQuery',MAXREC=100000),timeout=125)
                if r.status_code==408 and n<384:
                    split.write_text('split on archive timeout')
                    break
                if not r.ok or not r.content.startswith(b'source_id,'):
                    raise ValueError((r.status_code,r.text[:210]))
                tmp=target.with_suffix('.tmp')
                tmp.write_bytes(gzip.compress(r.content,compresslevel=3,mtime=0))
                tmp.replace(target)
                break
            except (requests.RequestException,ValueError):
                if attempt==2:raise
                time.sleep(8*(attempt+1))
    if split.exists():
        yield from get_region(2*i,2*n)
        yield from get_region(2*i+1,2*n)
        return
    raw=gzip.decompress(target.read_bytes())
    data=pd.read_csv(io.BytesIO(raw),dtype={'source_id':str})
    assert len(data)<100000 and data.source_id.str.fullmatch(r'[0-9]+').all()
    assert data.source_id.astype('int64').between(lo,hi,inclusive='left').all()
    stamp=dict(first=lo,end_exclusive=hi,count=len(data),sha256=hashlib.sha256(raw).hexdigest(),query=q,
               filename=target.name)
    print(i,n,len(data),flush=True)
    yield stamp

def main():
    started=HERE/'started.json'
    if not started.exists():
        started.write_text(json.dumps(dict(utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),plan=DIGEST,query=BASE),indent=2)+'\n')
    results=[entry for i in range(48) for entry in get_region(i,48)]
    assert results[0]['first']==0 and results[-1]['end_exclusive']==TOTAL
    assert all(a['end_exclusive']==b['first'] for a,b in zip(results,results[1:]))
    (HERE/'receipt.json').write_text(json.dumps(results,indent=2)+'\n')
    print(len(results),sum(x['count'] for x in results))

if __name__=='__main__':main()
