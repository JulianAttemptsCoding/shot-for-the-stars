"""Replay the 2026 GlidINT snapshot. No database code or submissions are needed."""
from collections import Counter, defaultdict
import csv
import hashlib
from functools import lru_cache
from pathlib import Path

import numpy as np
import requests

from precedent import CLASSES, decode, shape
from knight_box import read_rle
from family_search import fixed
from seeds import anchor, variants

ROOT=Path(__file__).resolve().parent
URL='https://sim.zpsou.eu/interna242/~mamaral/gliders/GlidINT.txt'
SHA='f5a1ce877c5a455e9adf1b9105030f89b944fb632ad4b181e90722018c3eaab4'
FILE=ROOT.parent/'search/groups/GlidINT.txt'
STRIDE=1<<17
NEAR=np.array([i+j*STRIDE for j in range(-1,2) for i in range(-1,2)])


@lru_cache(8192)
def table(name):
    rule=np.zeros(512,dtype=bool)
    rule[decode(name)]=True
    return rule


def pack(cells):
    assert cells and max(max(abs(x),abs(y)) for x,y in cells)<STRIDE//3
    return np.array([x+y*STRIDE for x,y in cells],dtype=np.int64)


def norm(p):
    x=(p+STRIDE//2)%STRIDE-STRIDE//2
    y=(p-x)//STRIDE
    return anchor(list(zip(x.tolist(),y.tolist())))


def advance(p,rule,visited):
    # Sort sparse cell addresses once and OR the contributing bits at each address.
    cells=(p[:,None]+NEAR).ravel()
    order=cells.argsort()
    keys=cells[order]
    starts=np.r_[0,np.flatnonzero(keys[1:]!=keys[:-1])+1]
    codes=np.bitwise_or.reduceat(1<<(order%9),starts)
    visited[codes]=True
    return keys[starts[rule[codes]]]


def references():
    patterns=defaultdict(set)
    rules={}
    for name,count in [('short',10),('long',17),('mover58',59),('puffer36',60)]:
        raw,cells=read_rle(ROOT/(name+'.rle'))
        rules[name]=np.array(raw,dtype=bool)
        p=pack(cells)
        for t in range(count):
            label=name+' seed' if t==0 else name+' path'
            if name in ('short','long') and t>=count-8:
                label='J orbit'
            for key in variants(norm(p)[0]):
                patterns[key].add(label)
            p=advance(p,rules[name],np.zeros(512,dtype=bool))
    rule,j=read_rle(ROOT.parent/'julian/julian.rle')
    assert tuple(rules['short'])==rule==tuple(rules.pop('long'))
    assert 'J orbit' in patterns[norm(pack(j))[0]]
    assert 'short seed' in patterns[norm(pack({(29-y,x-13) for x,y in read_rle(ROOT/'short.rle')[1]}))[0]]
    assert 'long seed' in patterns[norm(pack({(-x+5,y-8) for x,y in read_rle(ROOT/'long.rle')[1]}))[0]]
    assert 'short seed' not in patterns.get(norm(pack(j))[0],())
    return patterns,rules


def compatible(lo,hi,target,mask):
    return not np.any(((lo & ~target) | (target & ~hi)) & mask)


def replay(cells,rule,steps,speed,patterns,sizes):
    p=pack(cells)
    original,x,y=norm(p)
    visited=np.zeros(512,dtype=bool)
    visited[0]=True
    found=set()
    minimum=len(p)
    for t in range(steps):
        assert 0<len(p)<30000
        minimum=min(minimum,len(p))
        if len(p) in sizes:
            for label in patterns.get(norm(p)[0],()):
                found.add((label,t))
        p=advance(p,rule,visited)
    end,u,v=norm(p)
    ok=end==original and sorted([abs(x-u),abs(y-v)])==speed
    return ok,visited,found,minimum,len(p)


def main():
    if not FILE.exists():
        res=requests.get(URL,timeout=60)
        res.raise_for_status()
        assert hashlib.sha256(res.content).hexdigest()==SHA
        FILE.write_bytes(res.content)
    data=FILE.read_bytes()
    assert hashlib.sha256(data).hexdigest()==SHA
    patterns,rules=references()
    sizes={len(s) for s in patterns}
    mask=np.ones(512,dtype=bool)
    fixed_bits=np.array([CLASSES[i] in fixed for i in range(512)])
    glider=table('B3/S23')
    counts=Counter()
    hits=[]
    for record in data.decode('ascii').splitlines():
        dx,dy,duration,pop,lower,upper,rle,idx=record.rstrip(',').split(' : ')
        speed=sorted([abs(int(dx)),abs(int(dy))])
        steps=int(duration)
        counts['rows']+=1
        if speed[0]*8==steps and speed[1]==2*speed[0]:
            counts['J speed']+=1
        if speed[0]==0 and speed[1]*29==steps:
            counts['mover speed']+=1
            hits.append((idx,'same axial speed','mover58',steps))
        lo,hi=table(lower),table(upper)
        assert not lo[0]
        if idx=='1':
            assert compatible(lo,hi,glider,mask)
            assert not compatible(lo,hi,np.zeros(512,dtype=bool),mask)
        if (lo & ~hi).any():
            counts['inconsistent endpoints']+=1
        for label,target in rules.items():
            if compatible(lo,hi,target,mask):
                hits.append((idx,'interval',label,''))
            if label=='short' and compatible(lo,hi,target,fixed_bits):
                hits.append((idx,'family interval',label,''))
        cells=shape(rle)
        if len(cells)!=int(pop):
            counts['population mismatch']+=1
        ok,visited,found,minimum,endpop=replay(cells,lo,steps,speed,patterns,sizes)
        chosen=lo
        if not ok:
            hits.append((idx,'lower failed',f'{len(cells)} to {endpop}',steps))
        if np.any(visited & (lo^hi)):
            counts['upper differs on path']+=1
            other,seen,extra,small,final=replay(cells,hi,steps,speed,patterns,sizes)
            hits.append((idx,'upper replay',f'return={other} min={small} end={final}',steps))
            found |= extra
            if not ok and other:
                chosen,visited,minimum,ok=hi,seen,small,True
            elif ok and other:
                assert not any(not np.any((target^hi)&seen) for target in rules.values())
        assert ok,idx
        if len(cells)!=int(pop):
            hits.append((idx,'population',f'listed={pop} start={len(cells)} min={minimum}',steps))
        counts['replayed']+=1
        counts['steps']+=steps
        for label,t in sorted(found):
            hits.append((idx,'phase',label,t))
        for label,target in rules.items():
            if not np.any((target^chosen)&visited):
                hits.append((idx,'orbit compatible',label,''))
            if label=='short' and not np.any((target^chosen)&visited&fixed_bits):
                hits.append((idx,'family orbit compatible',label,''))
        if counts['rows']%5000==0:
            print(counts,flush=True)
    print(counts,Counter(x[1:3] for x in hits))
    with (ROOT/'glidint_audit.csv').open('w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['id','kind','label','tick'])
        out.writerows(hits)


if __name__=='__main__':
    main()
