"""Exact trajectory lower bound. No assertion of general failure at readout."""
from collections import Counter
from itertools import product
from pathlib import Path
import csv
import io
import sys

import independent as a
import audit_slope as au
from stream_bound import interval, spacing
from stream_limit import blank, active, choose, witness

ROOT=Path(__file__).resolve().parent
MIN_X={k:min(p[0] for p in a.offset[k]) for k in a.LANES}


def grids(d,i,u,t):
    # Prepend three zero words. The only possible data pulse is in word 4
    # at digit i. That pulse is still incoming on both frames being checked.
    time=t+471*i
    assert t<0 and time-d<0
    parts=[blank(i+1,time+(3-j)*d) for j in range(5)]
    if u=='A':
        parts[3] |= a.shift(a.lane('A',t),i)
    return parts


def difference(d,i,u,t):
    return au.evolve(a.EMPTY.union(*grids(d,i,u,t))) ^ a.EMPTY.union(*grids(d,i,u,t+1))


def audit_old():
    counts=Counter()
    rows=list(csv.DictReader((ROOT/'separation-witnesses.csv').read_text().splitlines()))
    for d,row in enumerate(rows,469):
        assert d==int(row['gap'])
        i,t=int(row['digit']),int(row['older_time'])
        u,w=row['older_lane'],row['younger_lane']
        center=(int(row['center_x']),int(row['center_y']))
        actual=difference(d,i,u,t)
        p=a.shift(a.lane(u,t),i)
        q=a.lane(w,t+471*i-d)
        local=au.evolve(p|q)^(au.evolve(p)|au.evolve(q))
        counts[bool(actual),bool(local&actual),center in actual]+=1
        blank.cache_clear()
    assert counts=={(True,True,True):139,(True,True,False):210,
                    (True,False,False):8,(False,False,False):112}
    print('Original times, changed anywhere / at pair / at center',dict(counts),flush=True)


def find(d):
    # Seek an actual output mismatch for two incoming pulses. The x drift
    # is one scaled unit per tick. The bounds need only locate a witness.
    for i,u,w in product(range(1,7),'AEP','DH'):
        q,s,lo,hi=interval(u,w)
        if not lo<=q*d+i*s<=hi:
            continue
        x=[p[0] for p in a.offset[u]]
        y=[p[0] for p in a.offset[w]]
        for t in range(min(y)-max(x)-16-d-665*i,max(y)-min(x)+17-d-665*i):
            z=t+471*i-d
            if max(t,z)>=-1:
                continue
            p=a.shift(a.lane(u,t),i)
            v=a.lane(w,z)
            if not a.halo(p)&v:
                continue
            delta=au.evolve(p|v)^(au.evolve(p)|au.evolve(v))
            if delta:
                return i,u,w,t,z,min(delta)
    raise AssertionError(('unresolved',d))


def cover():
    assert (a.T,a.S)==(471,(142,-24))
    assert all(a.stride[k][0]>0 for k in 'DEHPFG')
    active_left=min(x for state in active for x,y in state)
    rows=[]
    margin=10**9
    for d in range(469,938):
        i,u,w,t,z,(x,y)=find(d)
        assert z==t+471*i-d and max(t,z)<-1 and i<=6
        tick=29+3*d+471*i+t
        assert tick>=0 and tick==29+4*d+z
        assert 469*i-3*d<=212
        # Full five-word check, including all earlier words and clocks.
        assert (x,y) in difference(d,i,u,t)
        parts=grids(d,i,u,t)
        a0=a.shift(a.lane(u,t),i)
        b0=a.lane(w,z)
        assert a0<=parts[3] and b0<=parts[4]
        patch={(x+dx,y+dy) for dx,dy in product(range(-1,2),repeat=2)}
        assert patch&a.EMPTY.union(*parts)==patch&(a0|b0)
        assert (x,y) in (a.advance(a0|b0)^(a.advance(a0)|a.advance(b0)))
        # d+469, i+3 shifts both witnesses by (-190,-380).
        assert a.velocity[u]==(2,1) and a.velocity[w]==(1,2)
        assert a.shift(a.lane(u,t-2464),i+3)==a.shift(a0,1,(-190,-380))
        assert a.lane(w,z-1520)==a.shift(b0,1,(-190,-380))
        assert (t-2464)+471*(i+3)-(d+469)==z-1520
        assert 29+3*(d+469)+471*(i+3)+t-2464==tick+356
        # The first three words are all zero. After activation the only
        # possible cells are transient. Before it every lane moves freely.
        assert active_left>x+1
        for earlier,k in product((1,2,3),'DEHPFG'):
            vx=a.velocity[k][0]
            lower=vx*(t+471*i+earlier*d)+MIN_X[k]-8*x
            margin=min(margin,lower)
            assert lower>8
            assert vx*(-1051+469*earlier)+8*190>0
        # Positive control. Keep the file tick but give every word safe spacing.
        safe=spacing(i+1)
        assert safe>d and not difference(safe,i,u,t+3*(d-safe))
        rows.append((d,i,u,w,t,z,tick,x,y))
        blank.cache_clear()
    assert margin==112 and max(469*r[1]-3*r[0] for r in rows)==212
    print('Changed transitions',len(rows),'minimum prefix clearance in eighths',margin,
          'leftmost transient x',active_left,'minimum file tick',min(r[6] for r in rows),flush=True)
    return rows


def padded_small(M):
    # Extend the earlier exact-trajectory counterexamples by any number
    # of high zero digits. Only finitely many could affect a chosen center.
    m,k,l,r=choose(M)
    t=witness(k,l,r)
    assert t+1<(k+1)*471 and t+1<k*471+m*M

    def union(s):
        g=a.EMPTY.union(a.lane('P',s),*(blank(k+1,s-j*M) for j in range(m+1)))
        return (g|a.site('B',s-m*M,k)) if l=='B' else g

    def clear(x,y):
        for j in range(m+1):
            u=t-j*M
            for lane in 'DEHPFG':
                last=(8*x+8-u*a.velocity[lane][0]-MIN_X[lane])//a.stride[lane][0]
                for i in range(k+1,last+1):
                    if any(abs(X-x)<=1 and abs(Y-y)<=1 for X,Y in a.site(lane,u,i)):
                        return False
        return True

    delta=au.evolve(union(t))^union(t+1)
    assert any(clear(*p) for p in sorted(delta)),M
    blank.cache_clear()
    return k+1


def main():
    audit_old()
    rows=cover()
    sizes=Counter(padded_small(M) for M in range(1,469))
    assert max(sizes)==14 and sum(sizes.values())==468
    print('Padded smaller periods by width',dict(sizes),flush=True)
    buf=io.StringIO()
    writer=csv.writer(buf,lineterminator='\n')
    writer.writerow('gap,digit,older_lane,younger_lane,older_time,younger_time,file_tick,center_x,center_y'.split(','))
    writer.writerows(rows)
    path=ROOT/'update-witnesses.csv'
    if '--emit' in sys.argv:
        path.write_text(buf.getvalue(),encoding='ascii')
    assert buf.getvalue()==path.read_text(encoding='ascii')


if __name__=='__main__':
    main()
