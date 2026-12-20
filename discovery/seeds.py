"""Enumerate all shapes of up to five cells in a 5 by 5 box, modulo D4."""
import base64
import csv
import itertools as it
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MAP = 'BCleWGEkSjNgEeiBhDCAJEijSDKxzDLJFECBsDBAJJAohOiAAyKBJJIIgAJAoBBIBiKBJAgIooIA4BJAqAAIoA'
RULE = tuple(int(x) for x in f'{int.from_bytes(base64.b64decode(MAP+"=="),"big"):0512b}')
J = {(0,0),(1,0),(2,0),(3,0),(2,1),(2,2),(0,3),(2,3),(1,4)}


def step(shape):
    lookup = {}
    for x,y in shape:
        for bit,(dy,dx) in enumerate(it.product((-1,0,1),repeat=2)):
            p = x+dx,y+dy
            lookup[p] = lookup.get(p,0) | (1<<bit)
    return {(x,y) for (x,y),mask in lookup.items() if RULE[mask]}


def anchor(shape):
    x0 = min(x for x,y in shape)
    y0 = min(y for x,y in shape)
    return tuple(sorted((x-x0,y-y0) for x,y in shape)), x0, y0


def variants(shape):
    for swap,xs,ys in it.product([0,1],[-1,1],[-1,1]):
        yield anchor([(xs*p[swap],ys*p[1-swap]) for p in shape])[0]


def run():
    phases = set()
    shape = J
    for _ in range(8):
        phases.update(variants(shape))
        shape = step(shape)
    assert len(phases)==64 and shape=={(x+2,y+1) for x,y in J}
    counts = Counter()
    examples = {}
    grid = list(it.product(range(5),repeat=2))
    for size in range(1,6):
        for seed in it.combinations(grid,size):
            if seed[0][0] or min(y for x,y in seed) or seed != min(variants(seed)):
                continue
            shape = set(seed)
            seen = {}
            for t in range(17):
                if not shape:
                    outcome = 'extinct'
                    break
                pattern,x,y = anchor(shape)
                if pattern in phases:
                    outcome = 'J orbit'
                    break
                if pattern in seen:
                    pre,px,py = seen[pattern]
                    period = t-pre
                    dx,dy = x-px,y-py
                    outcome = ('mover' if dx or dy else 'stationary') + f' p{period} ({dx},{dy})'
                    break
                seen[pattern] = t,x,y
                if t == 16:
                    outcome = 'unresolved'
                else:
                    shape = step(shape)
            key = size,outcome
            counts[key] += 1
            examples.setdefault(key,(seed,t))
    with (ROOT/'seeds.csv').open('w',newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['cells','outcome','classes','first_seed','first_detection_tick'])
        for k in sorted(counts):
            writer.writerow([*k,counts[k],*examples[k]])
    print(sum(counts.values()),'classes',len(counts),'bins')
    print([(k,v) for k,v in counts.items() if k[1].startswith(('mover','J'))][:15])


if __name__=='__main__':
    run()
