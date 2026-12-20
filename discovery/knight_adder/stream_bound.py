"""A sufficient word period for every finite width. See STREAMS.md for the proof.
Only the standard library and the local independent MAP implementation are needed.
"""
from itertools import product
from math import gcd
import independent as a


def allowed(d):
    # m*d mod 359 and mod 567, respectively. Higher multiples exceed the strips.
    return (all(not 180 <= m*d % 359 <= 329 for m in (1, 2))
            and all(not (269 <= m*d % 567 <= 315 or 376 <= m*d % 567 <= 422)
                    for m in (1, 2, 3)))


def spacing(n):
    if not isinstance(n, int) or n < 1:
        raise ValueError('positive integer width required')
    if n <= 2:
        return 480
    lower = max(918, 95 + (469*(n-1))//3)
    return next(d for d in range(lower, lower+322) if allowed(d))


def scaled_stride(v):
    return tuple(8*x-a.T*y for x,y in zip(a.S,v))


def normal(v):
    x,y = scaled_stride(v)
    h = (y,-x) if y*v[0] > x*v[1] else (-y,x)
    assert a.dot(h, (x,y)) == 0 and a.dot(h,v) > 0
    return h


def interval(u, r):
    # Older lane u at site i vs younger r at j. If there is contact at gap d
    # then lo <= d - (j-i)*s/q <= hi, with integer bounds after scaling by q.
    v,w = a.velocity[u],a.velocity[r]
    h = normal(v) if v == w else (v[0]+w[0],v[1]+w[1])
    q,s = a.dot(h,v),a.dot(h,a.stride[r])
    assert q == a.dot(h,w) > 0 and s == a.dot(h,a.stride[u])
    pad = 16*sum(map(abs,h))
    x = [a.dot(h,p) for p in a.offset[u]]
    y = [a.dot(h,p) for p in a.offset[r]]
    return q,s,min(y)-max(x)-pad,max(y)-min(x)+pad


def verify_free():
    # Each row covers all ordered lane pairs with these velocity types.
    # Constraints are on d - (j-i)*s/q. Integer slopes use rounded endpoints.
    groups = {'U':'AEP','V':'BG','W':'DH','F':'F'}
    velocities = dict(U=(2,1),V=(2,-1),W=(1,2),F=(-1,2))
    limits = {'UV':(97,1,167),'VU':(97,1,167),
              'UW':(-469,3,94),'WU':(-469,3,94),
              'VW':(861,5,72),'WV':(861,5,195),
              'VF':(473,1,814),'FV':(473,1,84),
              'FU':(-359,1,179),'FW':(-567,1,298),
              'UF':(-359,1,-30),'WF':(-567,1,-145)}
    assert set().union(*map(set,groups.values())) == set(a.LANES)
    for g,lanes in groups.items():
        assert all(a.velocity[k] == velocities[g] for k in lanes)
    for g,l in product(groups,repeat=2):
        for u,r in product(groups[g],groups[l]):
            q,s,lo,hi = interval(u,r)
            if g == l:
                assert s == 0 and hi//q <= 148
                continue
            num,den,top = limits[g+l]
            assert s*den == q*num and hi < (top+1)*q
            # UW/WU use the exact upper bound even for nonintegral slopes.
            if den == 3:
                assert hi <= 94*q
            if g+l in ('UF','WF'):
                assert s%q == 0
                low = -((-lo)//q)
                if g == 'U':
                    assert low >= -179 and hi//q <= -30
                else:
                    assert (-298 <= low <= hi//q <= -252 or
                            -191 <= low <= hi//q <= -145)
    for g,(x0,x1) in dict(U=(-194,24),V=(-6,124),W=(114,242),F=(1510,1549)).items():
        assert all(x0<=p[0]<=x1 for u in groups[g] for p in a.offset[u])
    assert [scaled_stride(velocities[g])[0] for g in 'UVWF']==[194,194,665,1607]
    # d >= 97*N+168 follows by a finite base check and 469/3 > 97.
    for N in range(3):
        assert max(918,95+(469*N)//3) >= 97*N+168
    assert 469 > 3*97 and 469 > 359 and 4*469 > 3*567
    # For VW with k>=1, d < 861*k/5+73 implies old x - new x < -16.
    assert 861 < 5*665 and 10*5+861+73*5-665*5 < -16*5
    print('64 free-lane projections checked')


def active_states():
    cases = [a.initial(bits,0) for bits in product((0,1),repeat=3)]
    states = []
    for t in range(a.T):
        states.append(frozenset().union(*cases))
        cases = [a.advance(s) for s in cases]
    return states


def verify_active(states):
    # Use the other cell's velocity as a coordinate system for either transient.
    ceilings = []
    for v in sorted(set(a.velocity.values())):
        h = normal(v)
        q = a.dot(h,v)
        pad = 16*sum(map(abs,h))
        f = [a.dot(h,p) for u in a.LANES if a.velocity[u]==v for p in a.offset[u]]
        z = [8*a.dot(h,p)-t*q for t,live in enumerate(states) for p in live]
        ceilings.append(tuple((max(y)-min(x)+pad)//q+1 for x,y in ((z,f),(f,z),(z,z))))
    assert ceilings == [(509,376,824),(141,542,632),(307,918,1077),(114,681,681)]
    assert max(max(row[:2]) for row in ceilings)==918
    assert min(row[2] for row in ceilings)==632
    print('Transient separations',ceilings)


def verify_short(states):
    # d = 480 at width <= 2. For m >= 2, d >= 960 and all residue strips
    # lie strictly below 567*N <= 567. The general proof covers these gaps.
    def envelope(t, terminal):
        if t < 0:
            return a.initial((1,1,0),t)
        if t < a.T:
            return states[t]
        return a.lane('P',t) | (a.lane('G',t) if terminal else a.EMPTY)
    candidates = set()
    checks = 0
    for k in (-1,0,1):
        D = 480+k*a.T
        assert D > 0
        for u,r in product(a.LANES,repeat=2):
            q,s,lo,hi = interval(u,r)
            if lo <= 480*q-k*s <= hi:
                candidates.add((u,r,k))
        for t in range(a.T+D):
            left = envelope(t,k<=0)
            right = a.shift(envelope(t-D,k>=0),k)
            assert not a.halo(left) & right,(k,t)
            checks += 1
    # Before 0 each candidate has an F on one side. At t<0 its scaled
    # x separation already exceeds 16. After both finish no F is possible.
    assert candidates == {('F','A',-1),('F','E',-1),('F','G',1),('G','F',1)}
    for u,r,k in candidates:
        v,w = a.velocity[u],a.velocity[r]
        dx = [p[0]-z[0]+480*w[0]-k*a.stride[r][0]
              for p in a.offset[u] for z in a.offset[r]]
        assert (v[0]<w[0] and min(dx)>16) or (v[0]>w[0] and max(dx)<-16)
    assert checks == 2853
    print('Width 1 and 2 at 480 ticks, finite checks',checks)


def verify():
    verify_free()
    states = active_states()
    verify_active(states)
    verify_short(states)
    period = 359*567
    assert gcd(359,567)==1
    hits = [d for d in range(period) if allowed(d)]
    assert hits[0]==0 and len(hits)==38794
    assert max(b-a0 for a0,b in zip(hits,hits[1:]+[period]))==322
    print('Residues',len(hits),'of',period,'max wait 321')
    print('Widths and sufficient gaps',[(n,spacing(n)) for n in (1,2,3,5,7,8,16,32,64,128,1024)])


if __name__=='__main__':
    verify()
