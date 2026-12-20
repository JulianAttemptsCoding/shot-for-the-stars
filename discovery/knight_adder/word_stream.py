"""Compile finite batches of binary additions with no intervention after tick zero."""
from pathlib import Path
import sys

import arithmetic as b
import independent as a
from stream_bound import spacing

HERE = Path(__file__).parent


def compile_batch(n,words,gap=None):
    """Return the live grid, readout tick and actual spacing. Override only to test."""
    if gap is None:
        gap = spacing(n)
    if not words or n<1 or gap<1:
        raise ValueError('need at least one addition, positive width and positive gap')
    if not all(0<=x<2**n and 0<=y<2**n for x,y in words):
        raise ValueError('operand outside width')
    grids = [b.assemble(x,y,n,-29-j*gap) for j,(x,y) in enumerate(words)]
    grid = a.EMPTY.union(*grids)
    assert len(grid) == sum(map(len,grids))
    return grid,497+a.T*(n-1)+gap*(len(words)-1),gap


def channels(n,count,gap,elapsed):
    return [b.outputs(elapsed-29-j*gap,n) for j in range(count)]


def decode_batch(live,n,count,gap,elapsed):
    """Read complete lane patterns from the actual output. Does not use operands."""
    rows = channels(n,count,gap,elapsed)
    slots = [p for row in rows for p in row]
    assert sum(map(len,slots)) == len(a.EMPTY.union(*slots))
    seen = a.EMPTY.union(*(p for p in slots if p<=live))
    if seen != live:
        raise ValueError('stray or incomplete output')
    return [sum(1<<i for i,p in enumerate(row) if p<=live) for row in rows]


def check(n,words,gap=None,fail=None,raw=False,export=None):
    live,ticks,M = compile_batch(n,words,gap)
    if export:
        caption = f'{n} bits. {words}. Gap {M}. Check after {ticks} ticks.'
        if fail:
            caption = 'Deliberate failure. '+caption
        data = b.encode(live,caption)
        path = HERE/('stream-'+export+'.rle')
        if '--emit' in sys.argv:
            path.write_text(data,encoding='ascii')
        packet = path.read_text(encoding='ascii')
        assert packet == data
        bits,points = b.read(packet)
        assert tuple(map(int,bits)) == a.TABLE
        shifted = b.move(points,(min(x for x,y in live),min(y for x,y in live)))
        assert shifted == live
        live = shifted
    expect = [x+y for x,y in words]
    step = a.advance if raw else b.step
    first = None
    if fail:
        singles = [b.assemble(x,y,n,-29-j*M) for j,(x,y) in enumerate(words)]
    for tick in range(1,ticks+1):
        live = step(live)
        if fail and first is None:
            singles = [step(s) for s in singles]
            if a.EMPTY.union(*singles)!=live:
                first = tick
    rows = channels(n,len(words),M,ticks)
    want = a.EMPTY.union(*(p for result,row in zip(expect,rows)
                           for i,p in enumerate(row) if (result>>i)&1))
    stats = first,len(live-want),len(want-live)
    if fail:
        assert stats == fail,(stats,fail)
        print('Counterexample',n,words,'gap',M,'read tick',ticks,
              'first differing file tick, extra, missing',stats,flush=True)
    else:
        assert live == want
        for delay in range(17):
            assert decode_batch(live,n,len(words),M,ticks+delay)==expect
            if delay<16:
                live = step(live)
        print('Clean',n,words,'gap',M,'read tick',ticks,'answers',expect,flush=True)


def main():
    check(2,[(3,1),(0,0)])
    check(3,[(0,0)]*3,480,(475,24,0),True,'three-zero-fail')
    check(3,[(0,0)]*3,export='three-zero')
    check(5,[(0,0),(31,1)],480)
    check(5,[(1,0),(0,16)],480,(861,6,25),export='two-fail')
    check(5,[(1,0),(0,16)],export='two')
    check(6,[(63,1),(0,0)],480,(80,36,14))
    check(6,[(63,1),(0,0),(37,50)],export='carry-zero-mixed')


if __name__=='__main__':
    main()
