"""Finite enumeration with no assumed initial diameter. Standard Python 3.10+."""
from verify import D, REP, certificate, neighborhood, norm, orbit, shift, step


def connected(n):
    cases = {frozenset({(0,0)})}
    yield cases
    for _ in range(1,n):
        cases = {norm(s|{(x+a,y+b)}) for s in cases for x,y in s for a,b in D
                 if (x+a,y+b) not in s}
        yield cases


def small(s,rule,seen):
    # Split only when the 3x3 neighborhood reads a still-unknown output.
    # Every branch must die or revisit exactly the same absolute configuration.
    while s and s not in seen:
        assert len(seen)<256 and len(s)<256
        codes = {p:REP[k] for p,k in neighborhood(s).items()}
        unknown = set(codes.values())-rule.keys()
        if unknown:
            k = min(unknown)
            return sum(small(s,{**rule,k:v},seen.copy()) for v in (0,1))
        seen.add(s)
        s = frozenset(p for p,k in codes.items() if rule[k])
    return 1


def offsets(a,b):
    # Translation of b putting at least one of its points within range of a.
    return {(x-u+i,y-v+j) for x,y in a for u,v in b for i,j in D}


def split(pairs,others,base):
    # A first joint neighborhood must occur on these two unperturbed paths.
    out = set()
    for a in pairs:
        for b in others:
            u,v = a,b
            visited = set()
            candidates = set()
            while u and v and (u,v) not in visited:
                assert len(visited)<256
                visited.add((u,v))
                candidates.update(offsets(u,v))
                u,v = step(u,base),step(v,base)
            for d in candidates-offsets(a,b):
                out.add(norm(a|shift(b,*d)))
    return out


def movers(cases,base):
    pending,found = set(cases),set()
    while pending:
        seed = pending.pop()
        group = orbit(seed)
        assert group<=cases
        pending.difference_update(group)
        s = seed
        seen = {}
        while s:
            key = norm(s)
            if key in seen:
                if s!=seen[key]:
                    found.update(group)
                break
            assert len(seen)<256 and len(s)<256
            seen[key] = s
            s = step(s,base)
    return found


def main():
    base,rule,short,long = certificate()
    assert all(rule[REP[i]]==0 for i in range(512) if i.bit_count()<=1)
    cases = [None,*connected(5)]
    for n in range(1,4):
        shapes = {min(tuple(sorted(t)) for t in orbit(s)) for s in cases[n]}
        leaves = sum(small(frozenset(t),rule,set()) for t in shapes)
        print("family check, population / shapes / leaves",n,len(shapes),leaves)
    for n in (4,5):
        separate = split(cases[2],cases[n-2],base)
        assert not cases[n]&separate
        a = movers(cases[n],base)
        b = movers(separate,base)
        print("fixed rule, population / connected / later contact / movers",
              n,len(cases[n]),len(separate),len(a),len(b))
        assert not b
        if n==4:
            assert not a
        else:
            assert len(cases[n])==51870 and len(separate)==7480
            assert a==orbit(short)|orbit(long) and len(a)==16
    print("PASS")


if __name__=="__main__":
    main()
