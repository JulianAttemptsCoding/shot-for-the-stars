"""Cross-check safe gaps by solving both coordinate inequalities on finite widths.

This audit shares the lane definitions but does not use the proof's residue
tests to exclude any pair. For each gap it solves for actual candidate times,
then tests the occupied cells at those times. The theorem covers larger gaps.
"""
import sys
from itertools import product
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'knight_adder'))
import independent as a
import arithmetic as b
from stream_bound import spacing


def bounds(points,scale=1):
    return tuple((scale*min(p[i] for p in points),scale*max(p[i] for p in points))
                 for i in (0,1))


def envelopes():
    cases = [a.initial(w,0) for w in product((0,1),repeat=3)]
    states = []
    for _ in range(a.T):
        states.append(a.EMPTY.union(*cases))
        cases = [b.step(s) for s in cases]
    return states


states = envelopes()
boxes = [bounds(s,8) for s in states]
offsets = {k:bounds(a.offset[k]) for k in a.LANES}


def free_times(u,r,D,k,lo,hi):
    # +/- infinity are represented by None. The component of separation
    # on each axis is coef*t + shift + offset_old - offset_new.
    for i in (0,1):
        coef = a.velocity[u][i] - a.velocity[r][i]
        shift = D*a.velocity[r][i] - 8*k*a.S[i]
        b0,b1 = offsets[u][i]
        c0,c1 = offsets[r][i]
        left,right = c0-b1-16-shift,c1-b0+16-shift
        if coef < 0:
            coef,left,right = -coef,-right,-left
        if coef:
            lower,upper = -(-left//coef),right//coef
            lo = lower if lo is None else max(lo,lower)
            hi = upper if hi is None else min(hi,upper)
        elif not left <= 0 <= right:
            return
    if a.velocity[u] == a.velocity[r]:
        # Relative positions repeat exactly every eight ticks.
        if lo is None:
            lo = hi-7
        hi = lo+7 if hi is None else min(hi,lo+7)
    assert lo is not None and hi is not None
    yield from range(lo,hi+1)


def contact(k,d):
    D = d+k*a.T
    old = 'P' if k>0 else 'PG'
    new = 'P' if k<0 else 'PG'
    # Both incoming, one incoming and one outgoing, or both outgoing.
    for lo,hi,left,right in ((None,min(0,D)-1,a.LANES,a.LANES),
                             (a.T,D-1,old,a.LANES),(D+a.T,-1,a.LANES,new),
                             (max(0,D)+a.T,None,old,new)):
        if lo is not None and hi is not None and hi<lo:
            continue
        for u,r in product(left,right):
            for t in free_times(u,r,D,k,lo,hi):
                if a.halo(a.lane(u,t)) & a.shift(a.lane(r,t-D),k):
                    return u,r,t,t-D
    # One active site on either side. Enumerate its time explicitly.
    for shift,dt,exits in ((k,D,new),(-k,-D,old)):
        for t in range(a.T):
            z = t-dt
            if 0 <= z < a.T:
                if dt>=0 and a.halo(states[t]) & a.shift(states[z],shift):
                    return 'active','active',t,z
                continue
            for r in (a.LANES if z<0 else exits):
                for i in (0,1):
                    low,high = boxes[t][i]
                    f,g = offsets[r][i]
                    c = 8*shift*a.S[i] + z*a.velocity[r][i]
                    if c+g<low-16 or c+f>high+16:
                        break
                else:
                    if a.halo(states[t]) & a.shift(a.lane(r,z),shift):
                        return 'active',r,t,z
    return None


if __name__ == '__main__':
    # Controls from three failures, including a non-adjacent pair.
    for k,d in [(-2,960),(4,480),(-3,480)]:
        hit = contact(k,d)
        assert hit is not None
        print('Control',k,d,hit,flush=True)
    total = 0
    for n in (1,2,3,5,7,8,16,32,64,128):
        M = spacing(n)
        count = 0
        for m in range(1,max(918,814+567*(n-1))//M+1):
            for k in range(1-n,n):
                hit = contact(k,M*m)
                assert hit is None,(n,M,m,k,hit)
                count += 1
        total += count
        print('Width, period, comparisons',n,M,count,flush=True)
    assert total == 1542
    print('PASS',total,'gap and site difference combinations')
