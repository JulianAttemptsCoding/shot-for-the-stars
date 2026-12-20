"""Filter first encounters for a nondestructive read and two-clock copy."""
from pathlib import Path
import sys,csv
HERE=Path(__file__).resolve().parent
COLL=HERE.parent/'knight_collisions'
sys.path.insert(0,str(COLL))
from kinetics import A,shift,transform,trans,step,path,touching,Track,sub,mul
from scatter import split_forever

def reverse(track):
    return lambda t: track(-t)
def separate_past(a,b):
    # For each negative residue class, check until the signed separation
    # exceeds two along a coordinate and continues to increase.
    d=sub(a.d,b.d)
    ax=max(range(2),key=lambda k:abs(d[k]))
    assert d[ax]
    sign=1 if d[ax]>0 else -1
    for j in range(-8,0):
        u,v=a(j),b(j)
        edge=max(sign*x[ax] for x in u)+2
        while min(sign*x[ax] for x in v)<=edge:
            if touching(u,v):return False
            v=shift(v,d)
    return True

def tracks(h,g,q,t,x,y):
    # Row JJ, g=3, q=3, t=5, offset (2,-7) preserves the first Knight.
    a=Track([A(5+i) for i in range(8)],(2,1))
    b=Track([shift(transform(A(8+i),3),(2,-7)) for i in range(8)],(-1,2))
    n,r=divmod(h+8,8)
    assert r==t
    z=shift(transform(A(t),3),(2-n,-7+2*n))
    assert z==b(h)
    c=Track([shift(transform(shift(transform(A(i-h+t+q),g),(x,y)),3),
                   (2-n,-7+2*n)) for i in range(8)],trans(trans((2,1),g),3))
    return a,b,c

def search():
    rows=list(csv.DictReader((COLL/'scattering.csv').open()))
    for h in range(4,85):
        for row in rows:
            if row['pair']!='JJ' or row['result']!='empty' or int(row['t'])!=h%8:continue
            params=(h,*(int(row[k]) for k in ('g','q','t','rx','ry')))
            a,b,c=tracks(*params)
            if c.d in (a.d,b.d,mul(a.d,-1),mul(b.d,-1)):continue
            if not separate_past(a,c) or not split_forever(a,c):continue
            if not separate_past(b,c):continue
            ab=path(a(0)|b(0),4)
            assert ab[-1]==a(4)
            if any(touching(s,c(j)) for j,s in enumerate(ab)):continue
            if any(touching(b(j),c(j)) for j in range(h)):continue
            end=h+int(row['tick'])
            assert not path(b(0)|c(0),end)[-1]
            assert path(a(0)|b(0)|c(0),end)[-1]==a(end)|c(end)
            yield params,c.d,end
if __name__=='__main__':
    from itertools import islice
    for rec in islice(search(),12):
        print(rec)
