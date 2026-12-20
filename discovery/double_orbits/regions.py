from gaia_export import ROOT,QUERY,LIMIT
import gzip, requests, io, time, hashlib
import pandas as pd

def chunk_query(index,num=24):
    step=6917529027641081856//num
    low,high=index*step,(index+1)*step
    return QUERY+f" AND b.source_id>={low} AND b.source_id<{high} AND g.source_id>={low} AND g.source_id<{high}"
def chunk(index,num=24):
    q=chunk_query(index,num)
    cache=ROOT/"chunks"
    cache.mkdir(exist_ok=True)
    path=cache/(str(index)+'_'+hashlib.sha256(q.encode()).hexdigest()[:10]+'.csv.gz')
    if path.exists():
        return gzip.decompress(path.read_bytes())
    start=time.monotonic()
    r=requests.post('https://gea.esac.esa.int/tap-server/tap/sync',
        data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv',QUERY=q,MAXREC=LIMIT),timeout=140)
    if not r.ok or not r.content.startswith(b'source_id,'):
        raise RuntimeError((r.status_code,r.text[:240]))
    tmp=pd.read_csv(io.BytesIO(r.content),dtype={'source_id':str})
    assert len(tmp)<LIMIT
    path.write_bytes(gzip.compress(r.content,compresslevel=3,mtime=0))
    print(index,len(tmp),round(time.monotonic()-start,1),flush=True)
    return r.content
