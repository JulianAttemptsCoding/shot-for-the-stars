"""Independent finite-box check. Only the raw RLEs and NumPy are inputs."""
from base64 import b64decode
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import comb
from pathlib import Path
import re
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent


def read_rle(path):
    header, body = [s for s in path.read_text().splitlines() if s and s[0]!='#']
    width,height,code = re.fullmatch(r'x = (\d+), y = (\d+), rule = MAP(\S+)',header).groups()
    rule = b64decode(code+'==',validate=True)
    assert len(rule)==64 and body.endswith('!')
    s=set()
    x=y=num=0
    for c in body[:-1]:
        if c.isdigit():
            num=10*num+int(c)
            continue
        assert c in 'bo$'
        count,num=num or 1,0
        if c=='$':
            y+=count
            x=0
        else:
            if c=='o':
                s.update((x+j,y) for j in range(count))
            x+=count
    assert not num and max(x for x,y in s)+1==int(width) and max(y for x,y in s)+1==int(height)
    return tuple(int(c) for c in f'{int.from_bytes(rule,"big"):0512b}'),s


RULE,J=read_rle(ROOT.parent/'julian/julian.rle')
SHORT,S=read_rle(ROOT/'short.rle')
LONG,L=read_rle(ROOT/'long.rle')
REVERSE=(0,4,2,6,1,5,3,7)


def encode(points):
    rows=[0]*(max(y for x,y in points)+1)
    for x,y in points:
        rows[y] |= 1<<x
    return tuple(rows)


def decode(rows):
    return {(x,y) for y,r in enumerate(rows) for x in range(r.bit_length()) if r>>x&1}


@lru_cache(64000)
def horizontal(a,b,c):
    # LSB is the leftmost cell. Output has an extra margin on each side.
    a,b,c=a<<2,b<<2,c<<2
    i=result=0
    while a or b or c:
        key=(REVERSE[a&7]<<6)+(REVERSE[b&7]<<3)+REVERSE[c&7]
        result |= RULE[key]<<i
        i+=1
        a,b,c=a>>1,b>>1,c>>1
    return result


@lru_cache(80000)
def update(state):
    rows=(0,0)+state+(0,0)
    out=[horizontal(a,b,c) for a,b,c in zip(rows,rows[1:],rows[2:])]
    if not any(out):
        return (),0,0
    top=next(i for i,r in enumerate(out) if r)
    while not out[-1]:
        out.pop()
    left=min((r&-r).bit_length()-1 for r in out if r)
    return tuple(r>>left for r in out[top:]),left-1,top-1


def trace(initial):
    seen={}
    s,x,y=initial,0,0
    for t in range(256):
        if not s:
            return seen,('empty',0,0,0)
        if s in seen:
            t0,u,v=seen[s]
            return seen,('moves' if (x,y)!=(u,v) else 'fixed site',t-t0,x-u,y-v)
        seen[s]=(t,x,y)
        s,dx,dy=update(s)
        x+=dx
        y+=dy
    raise AssertionError('unresolved orbit')


def symmetries(points):
    for swap,i,j in product((False,True),(-1,1),(-1,1)):
        s={(i*p[swap],j*p[not swap]) for p in points}
        a=min(x for x,y in s)
        b=min(y for x,y in s)
        yield encode({(x-a,y-b) for x,y in s})


def raw_checks():
    assert RULE==SHORT==LONG and len(S)==len(L)==5
    for k in range(512):
        a,b,c=(REVERSE[k>>i&7] for i in (6,3,0))
        assert horizontal(a,b,c)>>2&1==RULE[k]
        if k.bit_count()<=1:
            assert RULE[k]==0
        for r in range(4):
            # Rotate the eight neighbours and centre together. Reflection plus
            # quarter-turns generate every orientation used by the witnesses.
            assert RULE[k]==RULE[(k&7)<<6 | (k&56) | (k>>6)]
            k=sum(((k>>(3*x+y))&1)<<(3*y+2-x) for x,y in product(range(3),repeat=2))
    for pts,entry,display in [(J,0,0),(S,2,6),(L,9,13)]:
        track,(kind,p,x,y)=trace(encode(pts))
        assert kind=='moves' and p==8 and sorted([abs(x),abs(y)])==[1,2]
        assert len(track)-p==entry
        assert list(track)[display] in set(symmetries(J))
        if pts==L:
            assert list(track)[7] in set(symmetries(S))


def component_table(n,edges):
    # -1 means an isolated vertex, 0 means connected, positive is a split.
    labels=np.full(1<<len(edges),-1,dtype=np.int16)
    for g in range(len(labels)):
        parts=[1<<i for i in range(n)]
        for k,(i,j) in enumerate(edges):
            if g>>k&1:
                merged=parts[i]|parts[j]
                parts=[merged if p&merged else p for p in parts]
        if min(p.bit_count() for p in parts)>1:
            labels[g]=0 if parts[0]==(1<<n)-1 else parts[0]
        # Independent local degree check on every possible graph, realizable or not.
        vertices={i for k,edge in enumerate(edges) if g>>k&1 for i in edge}
        assert (labels[g]<0)==(len(vertices)!=n)
    return labels


def box(n,side):
    # Lexicographic point order: all sorted x tuples starting at zero, all
    # y tuples touching zero, strictly increasing y within equal-x runs.
    edges=list(combinations(range(n),2))
    labels=component_table(n,edges)
    ys=np.array(list(product(range(side),repeat=n)),dtype=np.int16)
    ys=ys[ys.min(axis=1)==0]
    yflags=sum((abs(ys[:,i]-ys[:,j])<=2).astype(np.int16)<<k
               for k,(i,j) in enumerate(edges))
    masks={}
    total=0
    for tail in combinations_with_replacement(range(side),n-1):
        xs=(0,)+tail
        ties=tuple(i for i in range(n-1) if xs[i]==xs[i+1])
        if ties not in masks:
            ok=np.ones(len(ys),dtype=bool)
            for i in ties:
                ok &= ys[:,i]<ys[:,i+1]
            masks[ties]=ys[ok].tolist(),yflags[ok]
        candidates,flags=masks[ties]
        total+=len(candidates)
        xflags=sum(1<<k for k,(i,j) in enumerate(edges) if xs[j]-xs[i]<=2)
        groups=labels[flags & xflags]
        for idx in np.flatnonzero(groups>=0):
            yield tuple(zip(xs,candidates[idx])),int(groups[idx])
    assert total==comb(side**2,n)-2*comb(side*(side-1),n)+comb((side-1)**2,n)
    print('n, side, placements before isolate removal',n,side,total,flush=True)


def envelope(n):
    bound=0
    for pts,split in box(n,2*n-1):
        states,(kind,_,_,_)=trace(encode(pts))
        assert not split and kind!='moves'
        for rows,(_,x,y) in states.items():
            for i,j in decode(rows):
                for axis,v in enumerate((i+x,j+y)):
                    bound=max(bound,v,max(p[axis] for p in pts)-v)
    return bound


@lru_cache(4096)
def isolated(pts):
    x=min(i for i,j in pts)
    y=min(j for i,j in pts)
    state=encode([(i-x,j-y) for i,j in pts])
    seen={}
    seq=[]
    while (state,x,y) not in seen:
        seen[state,x,y]=len(seq)
        cells={(i+x,j+y) for i,j in decode(state)}
        near={(i+a,j+b) for i,j in cells for a,b in product(range(-2,3),repeat=2)}
        seq.append((cells,near))
        state,dx,dy=update(state)
        x+=dx
        y+=dy
        assert len(seq)<256
    return seq,seen[state,x,y]


def contact(pts,group):
    a,ia=isolated(tuple(p for i,p in enumerate(pts) if group>>i&1))
    b,ib=isolated(tuple(p for i,p in enumerate(pts) if not group>>i&1))
    u=v=0
    visited=set()
    while (u,v) not in visited:
        if not a[u][1].isdisjoint(b[v][0]):
            assert visited
            return len(visited)
        visited.add((u,v))
        u=u+1 if u+1<len(a) else ia
        v=v+1 if v+1<len(b) else ib
    return None


def census(stress=False):
    raw_checks()
    pair,triple=envelope(2),envelope(3)
    print('maximum reach from either initial extreme',pair,triple,flush=True)
    for n,reach in [(4,pair),(5,triple)]:
        side=1+max(2*(n-1),pair+2+reach)
        counts,contacts,movers=Counter(),Counter(),set()
        beyond=0
        width=max(side+1,9) if stress else side
        for pts,split in box(n,width):
            initial=encode(pts)
            # Always simulate the entire pattern, regardless of the contact test.
            _,(kind,period,x,y)=trace(initial)
            key='connected'
            if split:
                t=contact(pts,split)
                contacts[t]+=1
                key='separate' if t is None else 'contact'
            if max(max(p) for p in pts)>=side:
                beyond+=1
                assert key=='separate' and kind!='moves'
            counts[key,kind,period]+=1
            if kind=='moves':
                assert n==5 and not split and period==8 and sorted([abs(x),abs(y)])==[1,2]
                movers.add(initial)
        print('outcomes',sorted(counts.items()),'first contact',contacts,flush=True)
        print('retained',sum(counts.values()),'outside derived box',beyond,flush=True)
        if stress and n==4:
            assert sum(counts.values())==14544
        if n==5:
            assert movers==set(symmetries(S))|set(symmetries(L)) and len(movers)==16
            assert sum(v for k,v in contacts.items() if k is not None)==7480


if __name__=='__main__':
    census('--stress' in sys.argv)
