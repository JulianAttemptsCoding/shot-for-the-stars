"""Extend the open four-cell leaves while retaining their exact rule constraints."""
import ast
import csv
from collections import Counter
from itertools import product
from math import comb

from family_search import ROOT, bits, connected, walk, anchor, variants, J, RULE, free
from more_paths import union, inclusion
from seeds import step
from test_light import independent_tick

LIMIT = 5
OLD = (50, 80)
EXTENDED = (512, 512)
OFFSETS = [(i,j,1 << (4-3*j-i)) for i,j in product(range(-1,2), repeat=2)]


def weight(mask, enabled):
    return sum(comb(32-mask.bit_count(), k) for k in range(LIMIT-enabled.bit_count()+1))


def follow(start, mask, enabled, bounds):
    # Replay from tick zero in absolute coordinates. Only fork on a new bit.
    pending = [(mask,enabled)]
    while pending:
        m,a = pending.pop()
        cells = start
        seen = {}
        x = y = period = 0
        for t in range(bounds[0]+1):
            if not cells:
                kind = 'empty'
                break
            shape,i,j = anchor(cells)
            if shape in seen:
                t0,i0,j0 = seen[shape]
                period,x,y = t-t0,i-i0,j-j0
                kind = 'move' if x or y else 'fixed'
                break
            if t == bounds[0] or len(cells)>bounds[1]:
                kind = 'open'
                break
            seen[shape] = t,i,j
            local = {}
            for u,v in cells:
                for dx,dy,b in OFFSETS:
                    p = u+dx,v+dy
                    local[p] = local.get(p,0) | b
            nxt = []
            for p,k in local.items():
                b = bits[k]
                if b and not m & b:
                    m |= b
                    if a.bit_count()<LIMIT:
                        pending.append((m,a|b))
                if RULE[k] or b & a:
                    nxt.append(p)
            cells = nxt
        yield kind,m,a,t,len(cells),period,x,y


def phases():
    result = set()
    cells = J
    for _ in range(8):
        result.update(variants(cells))
        cells = step(cells)
    return result


def verify(start, leaf, orbit):
    kind,mask,enabled,end,_,period,x,y = leaf
    assert kind=='move' and (x or y)
    off = {k for k in range(512) if RULE[k] or bits[k]&enabled}
    on = off | {k for k in range(512) if bits[k] and not bits[k]&mask}
    cells,seen,entry,required = set(start),{},None,0
    for t in range(end+1):
        shape,u,v = anchor(cells)
        if entry is None and shape in orbit:
            entry = t
        if shape in seen:
            t0,i,j = seen[shape]
            assert (t,t-t0,u-i,v-j)==(end,period,x,y)
            assert required==mask
            return entry
        seen[shape] = t,u,v
        for i,j in {(a+dx,b+dy) for a,b in cells for dx,dy,_ in OFFSETS}:
            k = sum(1<<n for n in range(9) if (i+n%3-1,j+n//3-1) in cells)
            required |= bits[k]
        nxt = independent_tick(cells,off)
        assert nxt==independent_tick(cells,on)
        cells = nxt
    raise AssertionError('missing repeat')


def main():
    with (ROOT/'more_paths.csv').open() as f:
        old = list(csv.DictReader(f))
    orbit = phases()
    # Replay every earlier mover, requiring agreement on every queried bit.
    for row in old:
        start = ast.literal_eval(row['start'])
        mask,enabled = int(row['mask']),int(row['enabled'])
        leaf, = follow(start,mask,enabled,OLD)
        assert leaf[1:3]==(mask,enabled)
        assert leaf[-3:]==tuple(int(row[k]) for k in ('period','dx','dy'))
        assert verify(start,leaf,orbit)==(int(row['J_entry']) if row['J_entry'] else None)
    assert len(old)==39
    parents = [(s,m,a) for s in sorted(connected(4))
               for kind,m,a,*_ in walk(s,0,0,{},limit=LIMIT) if kind=='open']
    assert len(parents)==133
    rows = []
    for idx,(start,mask,enabled) in enumerate(parents):
        control, = follow(start,mask,enabled,OLD)
        assert control[:3]==('open',mask,enabled)
        leaves = list(follow(start,mask,enabled,EXTENDED))
        assert sum(weight(m,a) for _,m,a,*_ in leaves)==weight(mask,enabled)
        for leaf in leaves:
            entry = verify(start,leaf,orbit) if leaf[0]=='move' else None
            rows.append((idx,start,mask,enabled,*leaf,entry))
    with (ROOT/'knight_leaves.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow('parent start old_mask old_enabled kind mask enabled ticks cells period dx dy J_entry'.split())
        writer.writerows(rows)
    print(len(parents), 'parents',len(rows),'leaves',Counter(r[4] for r in rows))
    for label,j_only in [('J',True),('any',False)]:
        known = {(int(r['mask']),int(r['enabled'])) for r in old if not j_only or r['J_entry']}
        more = {(r[5],r[6]) for r in rows if r[4]=='move' and (not j_only or r[-1] is not None)}
        new = {c for c in more if not any(c[0]&m==m and c[1]&m==a for m,a in known)}
        print(label,len(more),'motion cubes,',len(new),'outside single-cube coverage')
        if new:
            total = union(frozenset(known|new))
            assert total==inclusion(known|new)
            print(label,total,'gain',total-union(frozenset(known)))


if __name__=='__main__':
    main()
