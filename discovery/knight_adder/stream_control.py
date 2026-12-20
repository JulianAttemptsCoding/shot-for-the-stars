"""All ordered neighboring input pairs in one stream with separated starts."""
import arithmetic as b
import independent as a
import batch_readout as tiles
from recovery import history, WORDS
from itertools import product

# A cyclic order with each of the 16 ordered adjacent pairs once.
SEQ=(0,0,1,0,2,0,3,1,1,2,1,3,2,2,3,3,0)
assert set(zip(SEQ,SEQ[1:]))==set(product(range(4),repeat=2))


def run(gap):
    words=[WORDS[j] for j in SEQ]
    ticks=497+(len(words)-1)*gap
    state=a.EMPTY
    for j,w in enumerate(words):
        s=b.assemble(*w,1,-29-j*gap)
        assert not state&a.halo(s)
        state |= s
    result=tiles.evolve([dict(start=sorted(state),ticks=ticks)])[0]
    def expected(f):
        return a.EMPTY.union(*(a.target((*w,0),f-29-j*gap) for j,w in enumerate(words)))
    print(gap,ticks,'extra',len(result-expected(ticks)),'missing',len(expected(ticks)-result),flush=True)
    if result!=expected(ticks):
        return False
    for i in range(1,17):
        result=a.advance(result)
        assert result==expected(ticks+i)
    for j,w in enumerate(words):
        assert all((s<=result)==bool((sum(w)>>k)&1)
                   for k,s in enumerate(b.outputs(ticks+16-29-j*gap,1)))
    return True


if __name__=='__main__':
    assert run(120)
    assert run(168)
    assert not run(121)
