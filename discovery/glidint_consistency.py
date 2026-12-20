"""Test orbit minimum and implied rule limits, even when stored population agrees."""
from collections import Counter
from hashlib import sha256
import csv
import numpy as np
from glidint_check import CLASSES, FILE, ROOT, SHA, table, shape, replay


def main():
    raw=FILE.read_bytes()
    assert sha256(raw).hexdigest()==SHA
    names=sorted(set(CLASSES.values()))
    category=np.array([names.index(CLASSES[k]) for k in range(512)])
    sample=[np.where(category==i)[0][0] for i in range(len(names))]
    labels=np.array([f'{"BS"[s]}{n}{c if n not in (0,8) else ""}' for s,n,c in names])
    totals=Counter()
    report=[]
    for line in raw.decode().splitlines():
        x,y,p,n,minimum,maximum,rle,index=line.rstrip(',').split(' : ')
        speed=sorted([abs(int(x)),abs(int(y))])
        lo,hi=table(minimum),table(maximum)
        cells=shape(rle)
        chosen=lo
        ok,seen,_,small,_=replay(cells,lo,int(p),speed,{},set())
        if not ok:
            chosen=hi
            ok,seen,_,small,_=replay(cells,hi,int(p),speed,{},set())
        assert ok
        queried=np.bincount(category[seen],minlength=len(names))>0
        on=chosen[sample] & queried
        off=~chosen[sample] & queried
        flags={'population':small!=int(n),'lower_fails':bool(np.any(~lo[sample]&on)),
               'upper_fails':bool(np.any(hi[sample]&off)),
               'unneeded_lower':bool(np.any(lo[sample]&~queried)),
               'unneeded_upper':bool(np.any(~hi[sample]&~queried))}
        totals['rows']+=1
        if any(flags.values()):
            totals.update(flags)
            report.append((index,n,len(cells),small,' '.join(k for k,v in flags.items() if v),
                           ' '.join(labels[lo[sample]^on]),' '.join(labels[hi[sample]^~off])))
    print(totals,'flagged',len(report))
    with (ROOT/'glidint_consistency.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow('id stated initial minimum flags lower_flips upper_flips'.split())
        w.writerows(report)


if __name__=='__main__':
    main()
