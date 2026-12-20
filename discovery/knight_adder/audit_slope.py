"""Check the 469 geometric witnesses from the rule and coordinates alone.

Python 3.10+. No project imports. Use --emit to rebuild the witness table.
This concerns the independently predicted cell positions, before any assumption
that the simultaneous evolution agrees with that prediction.
"""
from base64 import b64decode
import csv
from functools import lru_cache
from io import StringIO
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError('Enable assertions')

HERE = Path(__file__).resolve().parent
RULE = (HERE/'word-2-0-0.rle').read_text(encoding='ascii').splitlines()[2].split('MAP')[1]
TABLE = ''.join(format(x,'08b') for x in b64decode(RULE+'==',validate=True))
assert len(TABLE)==512 and TABLE[0]=='0'
SEED = {(0,0),(1,0),(2,0),(3,0),(2,1),(2,2),(0,3),(2,3),(1,4)}


def evolve(live):
    # Scatter a contribution from every live cell to the nine affected sites.
    bits = {}
    for x,y in live:
        for j in range(-1,2):
            for i in range(-1,2):
                point = (x+i,y+j)
                bits[point] = bits.get(point,0) | (1 << (4+3*j+i))
    return {p for p,mask in bits.items() if TABLE[mask]=='1'}


phases = [SEED]
for _ in range(8):
    phases.append(evolve(phases[-1]))
assert phases[8] == {(x+2,y+1) for x,y in SEED}


def pulse(key,t):
    dt,dx,dy,flip = {
        'A': (0,0,0,False), 'E': (1,-12,-4,False),
        'P': (-182,22,15,False), 'D': (1,15,-24,True),
        'H': (-182,49,-5,True)
    }[key]
    cycles,phase = divmod(t+dt,8)
    points = [(x+2*cycles,y+cycles) for x,y in phases[phase]]
    return {(dx+(y if flip else x),dy+(x if flip else y)) for x,y in points}


@lru_cache(None)
def differences(old,new,p,q):
    # At a fixed phase pair consider the horizontal and vertical differences.
    return sorted({(x-u,y-v) for x,y in pulse(old,p) for u,v in pulse(new,q)})


def witness(d):
    # Limit digit choice exactly as the proposed theorem requires. No
    # velocity projection or time bound from the original search is used.
    for i in range(1,7):
        if 469*i-3*d>199:
            continue
        for old in 'AEP':
            for new in 'DH':
                for p in range(8):
                    b,q = divmod(p-d+471*i,8)
                    # t=p+8r, z=q+8(r+b). Scaled in ordinary cells, the
                    # difference is (X+r,Y-r). Both times must be negative.
                    for x,y in differences(old,new,p,q):
                        X = x+142*i-b
                        Y = y-24*i-2*b
                        r = max(-2-X,Y-2)
                        if r<=min(2-X,Y+2,-1,-1-b):
                            return i,old,new,p+8*r,q+8*(r+b)
    raise AssertionError(('No witness at gap',d))


def contact(d,i,old,new,t,z):
    assert z==t-d+471*i and t<0 and z<0
    older = {(x+142*i,y-24*i) for x,y in pulse(old,t)}
    newer = pulse(new,z)
    # Enumerate possible output centers instead of testing an offset interval.
    def centers(live):
        return {(x+dx,y+dy) for x,y in live for dx in (-1,0,1) for dy in (-1,0,1)}
    shared = centers(older)&centers(newer)
    assert shared,(d,i,old,new,t,z)
    return min(shared)


def verify():
    for key in 'AEPDH':
        for t in range(8):
            assert evolve(pulse(key,t)) == pulse(key,t+1)
    rows = []
    for d in range(469,938):
        i,old,new,t,z = witness(d)
        center = contact(d,i,old,new,t,z)
        later = contact(d+469,i+3,old,new,t-2464,z-1520)
        assert later==(center[0]-190,center[1]-380)
        # Prepend three all-zero additions. The two words in the witness
        # are numbers 4 and 5. Extend with higher zero bits if needed.
        tick = 29+3*d+471*i+t
        assert tick>=0 and tick==29+4*d+z
        assert 29+3*(d+469)+471*(i+3)+t-2464 == tick+356
        assert 469*i-3*d<=199 and i<=6
        rows.append((d,i,old,new,t,z,tick,*center))
    assert len(rows)==469
    return rows


def main():
    rows = verify()
    buf = StringIO()
    table = csv.writer(buf,lineterminator='\n')
    table.writerow('gap,digit,older_lane,younger_lane,older_time,younger_time,file_tick,center_x,center_y'.split(','))
    table.writerows(rows)
    path = HERE/'separation-witnesses.csv'
    if '--emit' in sys.argv:
        path.write_text(buf.getvalue(),encoding='ascii')
    assert path.read_text(encoding='ascii')==buf.getvalue()
    print('Independent separation audit',len(rows),'rows, file ticks',
          min(r[6] for r in rows),max(r[6] for r in rows),
          'maximum excess',max(469*r[1]-3*r[0] for r in rows))


if __name__=='__main__':
    main()
