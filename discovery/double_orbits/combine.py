"""Use smaller regions where an anonymous archive query times out."""
from regions import chunk,chunk_query
from gaia_export import QUERY,ROOT,TAP
import time,json,gzip,io,hashlib
import pandas as pd

def collect(i,n):
    try:
        return [(chunk_query(i,n),chunk(i,n))]
    except Exception as exc:
        if n>=96 or '408' not in str(exc):
            raise
        return collect(i*2,n*2)+collect(i*2+1,n*2)

def combine():
    parts=[]
    for index in range(24):
        parts.extend(collect(index,24))
    expected=parts[0][1].splitlines()[0]
    assert all(content.splitlines()[0]==expected for q,content in parts)
    raw=expected+b'\n'+b''.join(content.split(b'\n',1)[1].rstrip()+b'\n' for q,content in parts)
    data=pd.read_csv(io.BytesIO(raw),dtype={'source_id':str})
    assert data.source_id.str.fullmatch('[0-9]+').all()
    doc=dict(query=QUERY,sha256=hashlib.sha256(raw).hexdigest(),tap=TAP.replace('/async','/sync'),
             utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),
             counts=data.solution_type.value_counts().to_dict(),regions=[dict(query=q,sha256=hashlib.sha256(c).hexdigest()) for q,c in parts])
    (ROOT/'input.csv.gz').write_bytes(gzip.compress(raw,compresslevel=4,mtime=0))
    (ROOT/'input.json').write_text(json.dumps(doc,indent=2)+'\n')
    print('counts',doc['counts'],flush=True)

if __name__=='__main__':
    combine()
