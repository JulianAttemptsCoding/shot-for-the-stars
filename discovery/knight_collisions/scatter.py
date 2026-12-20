"""All first encounters of free J/J, J/axial and axial/axial pairs."""
from collections import Counter
from itertools import combinations
import csv
from kinetics import (A, FAMILY, ROOT, Track, components, math, mul, norm,
                      path, shift, step, sub, touching, trans, transform)
from witness import THRUST

C = Track(path(THRUST,4),(2,0))
MOVERS = {k:('J',g,q,t) for k,(g,q,t) in FAMILY.items()}
for g in (0,1,2,5):
    for q in range(5):
        track = Track(tuple(transform(C(t+q),g) for t in range(5)),trans(C.d,g))
        MOVERS[norm(track(0))] = ('C',g,q,track)
assert len(MOVERS)==84

def catalogue():
    for kind,a,other in [('JJ',A,'J'),('JC',A,'C'),('CC',C,'C')]:
        seen = set()
        count = 0
        for sym,g,q,b in MOVERS.values():
            if sym!=other or (kind=='JC' and q) or (kind!='JC' and not g):
                continue
            for t,r,u,v in a.encounters(b):
                count += 1
                k = key(u,v)
                if k not in seen:
                    seen.add(k)
                    yield kind,a,b,g,q,t,r,u,v
        print(kind,'ordered after setting first orientation',count,'unordered with all symmetries',len(seen),flush=True)

def key(u,v):
    """Two labelled sets at first contact, modulo exchange and D4."""
    def k(g):
        a,b = transform(u,g),transform(v,g)
        x,y = zip(*(a|b))
        off = (-min(x),-min(y))
        return tuple(sorted((tuple(sorted(shift(a,off))),tuple(sorted(shift(b,off))))))
    return min(k(g) for g in range(8))

def split_forever(a,b):
    """Exact pairwise check by least common time block and relative drift."""
    n = math.lcm(a.p,b.p)
    d = sub(mul(b.d,n//b.p),mul(a.d,n//a.p))
    for i in range(n):
        u,v = a(i),b(i)
        if not any(d):
            if touching(u,v): return False
            continue
        axis = 0 if abs(d[0])>=abs(d[1]) else 1
        sign = 1 if d[axis]>0 else -1
        edge = max(sign*p[axis] for p in u)+2
        while min(sign*p[axis] for p in v)<=edge:
            if touching(u,v): return False
            v = shift(v,d)
    return True

def cycle(s,pmax=48):
    hist = [s]
    for _ in range(pmax):
        t = step(hist[-1])
        if t == s: return Track(hist)
        hist.append(t)
    return None

def identify(s):
    """A moving component includes its physical position and current phase."""
    if norm(s) in MOVERS:
        kind,g,q,ref=MOVERS[norm(s)]
        d = sub(min(s),min(ref(0)))
        return kind,Track(tuple(shift(p,d) for p in ref.states),ref.d)

def classify(s):
    by,history = {},[]
    for i in range(201):
        if not s: return i,[],None,history+[s]
        k = norm(s)
        if k in by:
            j = by[k]
            if s == history[j]:
                return j,[],Track(history[j:]),history
            m = identify(history[j])
            if m: return j,[m],None,history
            raise AssertionError(('other translating repeat',i,j,s))
        by[k]=i
        history.append(s)
        if i%32 in range(0,5) and i>=64:
            free = []
            rest = s
            for comp in components(s):
                m = identify(comp)
                if m:
                    free.append(m)
                    rest = rest-comp
            if free:
                fixed = cycle(rest) if rest else None
                if not rest or fixed:
                    parts = [v for k,v in free] + ([fixed] if rest else [])
                    if all(split_forever(a,b) for a,b in combinations(parts,2)):
                        return i,free,fixed,history
        s=step(s)
    raise AssertionError(('unresolved',s))

def outcome(a,b,t,r,u,v):
    i,free,rest,history = classify(u|v)
    ghost = [a(t+i),shift(b(t+i),r)]
    ships = ''.join(sorted(k for k,_ in free))
    status = ships+('S' if rest else '') or 'empty'
    velocities = sorted((k,*p.d) for k,p in free)
    kept = ''.join('AB'[j] for j,item in enumerate(ghost) if any(p(0)==item for k,p in free))
    if len(kept)==2 and not rest:
        kept = ('transparent' if all(w==a(t+h)|shift(b(t+h),r) for h,w in enumerate(history[:i+1])) else 'restored')
    return status,i,rest.p if rest else 0,len(rest(0)) if rest else 0,kept,' '.join(f'{k}({x},{y})' for k,x,y in velocities)

def main():
    counts = {key:Counter() for key in ('JJ','JC','CC')}
    with (ROOT/'scattering.csv').open('w',newline='') as f:
        out = csv.writer(f)
        out.writerow(['pair','g','q','t','rx','ry','result','tick','rest_period','rest_pop','unchanged','displacements'])
        for kind,a,b,g,q,t,r,u,v in catalogue():
            try: data = outcome(a,b,t,r,u,v)
            except AssertionError:
                print('failed:',kind,g,q,t,r,flush=True)
                raise
            counts[kind][data[0],data[2]]+=1
            out.writerow([kind,g,q,t,*r,*data])
    for kind,d in counts.items():
        print(kind,sorted(d.items()))
    print('PASS')

if __name__ == '__main__':
    main()
