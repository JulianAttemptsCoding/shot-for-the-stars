"""Finite certificate for the failure of exact word superposition. See LIMIT.md."""
from functools import lru_cache
import independent as a
from stream_bound import interval


def choose(M):
    m = (387+M)//M
    if 21 <= m*M % 97 <= 23:
        m *= 2
    q,r = divmod(m*M,97)
    if r >= 71:
        q,r = q+1,r-97
    return m,q-1,'B' if r<=20 else 'G',r


def times(k,l):
    start = 188*k+(85 if l=='B' else 400)
    return range(start,start+(50 if l=='B' else 60))


def witness(k,l,r):
    d = 97*(k+1)+r
    for t in times(k,l):
        assert t>=471 and t-d-471*k<0
        u,v = a.lane('P',t), a.site(l,t-d,k)
        if a.halo(u)&v and (a.advance(u|v) != a.advance(u)|a.advance(v)):
            return t
    raise AssertionError((k,l,r))


@lru_cache(None)
def blank(n,t):
    return a.EMPTY.union(*(a.shift(zero(t-i*a.T),i) for i in range(n)))


@lru_cache(None)
def zero(t):
    if t<0:
        return a.initial((0,0,0),t)
    return active[t] if t<a.T else a.EMPTY


active = [a.initial((0,0,0),0)]
for _ in range(a.T):
    active.append(a.advance(active[-1]))
assert not active[-1]


def small(M):
    m,k,l,r = choose(M)
    t = witness(k,l,r)
    def combined(s):
        # The low bit has already emitted P. Other sites add zero, except
        # a possible final B pulse which is still strictly incoming.
        grid = a.lane('P',s) | blank(k+1,s)
        for j in range(1,m+1):
            grid |= blank(k+1,s-j*M)
        if l=='B':
            grid |= a.site('B',s-m*M,k)
        return grid
    return a.advance(combined(t)) != combined(t+1)


def verify():
    # d=97(k+1)+r. Increasing k by two shifts t by 376, P by
    # (94,47), and the incoming lane by two sites minus 760 local ticks.
    assert a.T==471 and a.S==(142,-24)
    for l in 'BG':
        assert a.velocity[l]==(2,-1) and a.velocity['P']==(2,1)
        assert (376-2*97-2*a.T)==-760
        assert (2*142-95*2,2*(-24)+95)==(94,47)==(47*2,47)
    for k in (3,4):
        for l,band in [('B',range(-26,21)),('G',range(24,71))]:
            for r in band:
                t = witness(k,l,r)
                assert t+1<97*(k+1)+r+471*k
                assert witness(k+2,l,r)==t+376
        # See each joint phase on the exact 97-tick resonance.
        phases = set()
        for t in times(k,'B'):
            u,v = a.lane('P',t),a.site('B',t-97*(k+1),k)
            if a.advance(u|v)!=a.advance(u)|a.advance(v):
                phases.add(t%8)
        assert len(phases)==8
    print('188 residue and parity cases, both parity translations, all eight exact phases')
    # If m=2 for large M, the intervening zero word is clear of P.
    # Nonpositive site slopes or the two remaining V-lane intervals.
    for l in a.LANES:
        q,s,lo,hi = interval('P',l)
        if l in 'BG':
            assert s==97*q
            assert (lo,hi)==((71*q,117*q) if l=='B' else (121*q,167*q))
        else:
            assert s<=0 and hi<681*q
    h = (663,194)
    q = a.dot(h,(2,1))
    assert a.dot(h,a.stride['P'])==0
    high = max(8*a.dot(h,p)-t*q for t,live in enumerate(active[:-1]) for p in live)
    low = min(a.dot(h,p) for p in a.offset['P'])
    assert high-low+16*sum(h)<681*q
    for M in range(681,681+97):
        m,k,l,r = choose(M)
        assert m in (1,2) and k>=3 and m*M==97*(k+1)+r
        assert -26<=r<=20 or 24<=r<=70
        assert (m==2)==(21<=M%97<=23)
    for M in range(1,681):
        assert small(M),M
    print('All 680 smaller gaps break exact superposition')
    from word_stream import check
    check(5,[(1,0),(0,16)],485,(867,4,23))
    check(5,[(1,0),(0,16)],1063)


if __name__=='__main__':
    verify()
