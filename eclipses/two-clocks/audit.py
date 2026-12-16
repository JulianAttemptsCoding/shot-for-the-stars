"""Check local downloadable supplements by identifier strings before photometry."""
import gzip
import re
import zipfile
import hashlib
import pandas as pd
from analysis import CACHE, ROOT, write


def files():
    for pattern in ['zen_*_*','sky_*.csv','alias_check_mor_*.csv','*tcestats.csv','*_table.csv']:
        for path in sorted(CACHE.glob(pattern)):
            if path.is_file():
                yield path


def members(path):
    if path.suffix=='.zip':
        with zipfile.ZipFile(path) as z:
            for name in z.namelist():
                if name.lower().endswith(('.csv','.tsv','.txt','.md','.json','.dat')):
                    yield name,z.read(name)
    elif path.suffix=='.gz':
        yield '',gzip.decompress(path.read_bytes())
    else:
        yield '',path.read_bytes()


def scan():
    d = pd.read_csv(ROOT/'screen.csv',dtype=str,keep_default_na=False)
    d = d[(d.hits=='')&(d.mor=='-')&(d.tables=='12')]
    ids = {x:r.tic for r in d.itertuples() for x in [r.source_id,r.tic]}
    pattern = re.compile(rb'('+b'|'.join(x.encode() for x in ids)+rb')(?![0-9])')
    rows = []
    for path in files():
        hits = set()
        count = 0
        for name,data in members(path):
            count += 1
            for raw in set(pattern.findall(data)):
                hits.add(ids[raw.decode()])
        rows.append(dict(file=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                         checked=count,tics='|'.join(sorted(hits))))
    out = pd.DataFrame(rows)
    write(out,'audit')
    print(out[out.tics!=''][['file','tics']].to_string(index=False))
    print(d[['source_id','tic','period']].to_string(index=False))


if __name__=='__main__':
    scan()
