"""Reproduce the two-word repair directly, checking all cells at each tick."""
from pathlib import Path
import sys

import arithmetic as b
import independent as a
from audit_slope import evolve

HERE=Path(__file__).resolve().parent


def trace(gap,A=(1,0),B=(0,0),save=False):
    old=b.assemble(*A,1)
    new=b.assemble(*B,1,-29-gap)
    assert not a.halo(old)&new
    live=old|new
    read=497+gap
    if save:
        data=b.encode(live,f'One bit. {A} then {B}. Spacing {gap}. Read at {read}.')
        path=HERE/f'recovery-{gap}.rle'
        if '--emit' in sys.argv:
            path.write_text(data,encoding='ascii')
        assert data==path.read_text(encoding='ascii')
        bits,points=b.read(data)
        assert tuple(map(int,bits))==a.TABLE
        assert b.move(points,(min(x for x,y in live),min(y for x,y in live)))==live
    different=[]
    close=[]
    for f in range(read+17):
        if f<read and a.halo(old)&new:
            close.append(f)
        if live!=old|new:
            different.append(f)
        if f>=read:
            assert old==a.target((*A,0),f-29)
            assert new==a.target((*B,0),f-29-gap)
        if f==read:
            snapshot=(len(live-(old|new)),len((old|new)-live))
        if f<read+16:
            old,new,live=[evolve(g) for g in (old,new,live)]
    print('gap',gap,A,B,'shared',len(close),'deviations',len(different),
          'from',min(different,default=None),'to',max(different,default=None),
          'read extra/missing',snapshot,flush=True)
    return different,close,snapshot


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for d,first,last in ((80,273,294),(81,274,288),(82,282,293)):
        differences,touch,grid=trace(d,save=True)
        assert differences==list(range(first,last+1)) and touch and grid==(0,0)
    differences,touch,grid=trace(83,save=True)
    assert differences[0]==286 and grid==(16,10)
    differences,touch,grid=trace(84,save=True)
    assert not differences and touch and grid==(0,0)
    differences,touch,grid=trace(480)
    assert not differences and not touch and grid==(0,0)


if __name__=='__main__':
    main()
