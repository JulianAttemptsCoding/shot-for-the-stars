"""Deterministic search for three-cell starts entering the given J orbit.

Only the original eight J transitions are required. The finite branch limits
constrain the examples found. They are not needed for the minimum proof.
"""
import argparse
import csv
import sys
from itertools import combinations
from pathlib import Path
from collections import Counter

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"knight_review"))
from verify import read, path, REP, neighborhood, orbit, norm
from census import connected, offsets

J, BASE = read("julian")
HELD = set()
JSTATES = path(J, BASE, 8, HELD)
PHASES = set().union(*(orbit(s) for s in JSTATES[:8]))
VARIABLE = set(REP)-HELD
assert len(VARIABLE)==44 and not any(BASE[i] for i in VARIABLE)
assert len(PHASES)==64 and 16 in VARIABLE


def shape(s):
    return min(tuple(sorted(t)) for t in orbit(s))


def isolated(pairs):
    # S0 off removes the remote singleton. Otherwise evolve the pair alone.
    # The first approach to the stationary singleton must be on this path.
    out = set()
    single = {(0,0)}
    def walk(s,seen,on,off):
        if not s or s in seen:
            return
        assert len(s)<256 and len(seen)<256
        q = {p:REP[c] for p,c in neighborhood(s).items()}
        free = set(q.values())-HELD-on-off
        if free:
            k = min(free)
            walk(s,seen,on|{k},off)
            walk(s,seen,on,off|{k})
            return
        for p in offsets(s,single)-offsets(pair,single):
            out.add(shape(pair|{p}))
        follow = frozenset(p for p,k in q.items() if BASE[k] or k in on)
        walk(follow,seen|{s},on,off)
    for pair in sorted({shape(s) for s in pairs}):
        pair = frozenset(pair)
        walk(pair,set(),{16},set())
    return out


def search(seed, switches, ticks, pop):
    result = []
    counts = Counter()
    def run(s,t,seen,on,off):
        state = norm(s)
        if state in PHASES:
            result.append((str(seed),t," ".join(map(str,sorted(on)))," ".join(map(str,sorted(off)))))
            counts["hit"]+=1
            return
        if state in seen or len(s)<3:
            counts["resolved"]+=1
            return
        if t>=ticks or len(s)>pop:
            counts["cut"]+=1
            return
        # A nontrivial symmetry would persist but the J has none.
        if t<3 and len(orbit(s))<8:
            counts["symmetric"]+=1
            return
        code = {p:REP[k] for p,k in neighborhood(s).items()}
        free = sorted(set(code.values())-HELD-on-off)
        live = {p for p,k in code.items() if BASE[k] or k in on}
        seen.add(state)
        for weight in range(min(len(free),switches-len(on))+1):
            for extra in combinations(free,weight):
                more = set(extra)
                nxt = live|{p for p,k in code.items() if k in more} if more else live
                run(nxt,t+1,seen,on|more,off|(set(free)-more))
        seen.remove(state)
    run(frozenset(seed),0,set(),set(),set())
    return result,counts


if __name__=="__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--switches",type=int,default=6)
    cli.add_argument("--ticks",type=int,default=40)
    cli.add_argument("--pop",type=int,default=96)
    cli.add_argument("--all",action="store_true")
    params = cli.parse_args()
    _,pairs,triples = connected(3)
    a = {shape(s) for s in triples}
    b = isolated(pairs)
    assert len(a)==31 and len(b)==8 and not a&b
    seeds = sorted(a|b) if params.all else [((0,0),(0,2),(1,4))]
    results = []
    total = Counter()
    for seed in seeds:
        hits,count = search(seed,params.switches,params.ticks,params.pop)
        total.update(count)
        results.extend(hits)
        if hits:
            print(seed,len(hits),min(r[1] for r in hits),flush=True)
    print(len(seeds),total,flush=True)
    key = f"{len(seeds)}-{params.switches}-{params.ticks}-{params.pop}"
    with (HERE/f"paths-{key}.csv").open("w",newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["seed","tick","enabled","disabled"])
        writer.writerows(results)
