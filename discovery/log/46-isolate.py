"""Check which incoming or outgoing pulses first couple in three failed trains."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'knight_adder'))
import independent as a
import arithmetic as b

# Tuple fields are lane, digit index, addition index (both zero-based).
def compare(n, words, f, old, new, expected):
    grids = [b.assemble(x,y,n,-29-i*480) for i,(x,y) in enumerate(words)]
    for _ in range(f-1):
        grids = [b.step(s) for s in grids]

    def pulse(k,i,j):
        # File tick f-1 corresponds to local word time f-30-480*j.
        z = a.site(k,f-30-480*j,i)
        assert z <= grids[j]
        return z

    u,v = pulse(*old),pulse(*new)
    observed = a.advance(a.EMPTY.union(*grids)) ^ a.EMPTY.union(*(a.advance(s) for s in grids))
    isolated = a.advance(u|v) ^ (a.advance(u)|a.advance(v))
    assert observed == isolated == expected
    print(n,'bits at file tick',f,old,new,sorted(observed))


if __name__ == '__main__':
    compare(3,[(0,0)]*3,475,('H',2,0),('F',0,2),{(253,-220)})
    compare(5,[(1,0),(0,16)],861,('P',0,0),('B',4,1),
            {(183,101),(184,101),(186,101),(187,101)})
    compare(6,[(63,1),(0,0)],80,('E',5,0),('D',2,1),{(126,-412)})
