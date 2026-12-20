"""Check GlidINT exceptions with dense arrays instead of sparse simulation."""
import hashlib
import numpy as np
from scipy.ndimage import correlate
from glidint_check import FILE,SHA,CLASSES,table

EXPECTED={7622:10,8530:80,14214:498,15480:156,18221:432,19336:126}
REVISED={14214:('B245-iq6-n/S','B23a456/S2n4w5-eijry6cn78'),
         18221:('B245-i6-n/S','B24567c8/S3i4cw5acqy6n78')}


def raster(rle):
    lines=[]
    s=''
    digits=''
    for c in rle:
        if c.isdigit():
            digits+=c
            continue
        k=int(digits or 1)
        digits=''
        if c in 'bo':
            s+=c*k
        else:
            assert c in '$!'
            lines.extend([s]+['']*(k-1))
            s=''
    w=max(map(len,lines))
    return np.array([[c=='o' for c in row.ljust(w,'b')] for row in lines],dtype=np.int32)


def simulate(initial,steps,rule):
    s=np.pad(initial,steps+2)
    low=high=set()
    snapshots=[]
    for t in range(steps):
        snapshots.append(s)
        codes=correlate(s,(1<<np.arange(9)).reshape(3,3),mode='constant')
        used={CLASSES[i] for i in np.unique(codes)}
        low=low|{CLASSES[i] for i in np.unique(codes) if rule[i]}
        high=high|used
        s=rule[codes].astype(np.int32)
    ok=any(np.array_equal(s,np.roll(snapshots[0],sign*steps,axis=axis))
           for axis in (0,1) for sign in (-1,1))
    return ok,snapshots+[s],low,set(CLASSES.values())-(high-low)


def main():
    data=FILE.read_bytes()
    assert hashlib.sha256(data).hexdigest()==SHA
    checked=set()
    for row in data.decode('ascii').splitlines():
        dx,dy,p,n,lo,hi,rle,i=row.rstrip(',').split(' : ')
        i=int(i)
        if i not in EXPECTED:
            continue
        assert int(dx)==int(p) and dy=='0'
        checked.add(i)
        init=raster(rle)
        rules=REVISED.get(i,(lo,hi))
        valid,states,required,possible=simulate(init,int(p),table(rules[0]))
        assert valid and min(int(s.sum()) for s in states)==EXPECTED[i]!=int(n)
        print(i,'listed',n,'replayed',EXPECTED[i])
        if i not in REVISED:
            continue
        for rule,classes in zip(rules,(required,possible)):
            assert classes=={CLASSES[j] for j in np.flatnonzero(table(rule))}
            ok,phases,*_=simulate(init,int(p),table(rule))
            assert ok and np.array_equal(states,phases)
        bad=hi if i==14214 else lo
        ok,phases,*_=simulate(init,int(p),table(bad))
        assert not ok
        print('failed endpoint',bad,'first disagreement',
              next(t for t,(a,b) in enumerate(zip(states,phases)) if not np.array_equal(a,b)),
              'final population',phases[-1].sum())
    assert checked==set(EXPECTED)


if __name__=='__main__':
    main()
