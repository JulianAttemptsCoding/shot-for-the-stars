"""Compare all five independently simulated additions to the whole grid."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'knight_adder'))
import arithmetic as b
import independent as a
import batch_readout as tiles


def check(gap,i=5):
    case,want,dups,shared=tiles.start(i,'A',gap)
    assert not dups and not shared
    words=[b.assemble(1<<i if j==3 else 0,0,i+1,-29-j*gap) for j in range(5)]
    live=a.EMPTY.union(*words)
    first=last=None
    for tick in range(1,case['ticks']+1):
        live=b.step(live)
        words=[b.step(w) for w in words]
        if live!=a.EMPTY.union(*words):
            first=first or tick
            last=tick
    assert a.EMPTY.union(*words)==want
    assert live==tiles.evolve([case])[0]
    clean=live==want
    for t in range(1,17):
        live=a.advance(live)
        clean=clean and live==a.site('P',case['ticks']-29-3*gap+t,i)
    print(gap,i+1,first,last,case['ticks'],clean,flush=True)
    return first,last,clean


if __name__=='__main__':
    for gap in [897,898,899,903]:
        check(gap)
