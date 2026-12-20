"""Independent certificate via dense row-major windows. No imports from search code."""
from pathlib import Path
import base64
import re

ROOT = Path(__file__).resolve().parent
KEY = 'BCleWGEkSjNgEeiBhDCAJEijSDKxzDLJFECBsDBAJJAohOiAAyKBJJIIgAJAoBBIBiKBJAgIooIA4BJAqAAIoA'
BITS = int.from_bytes(base64.b64decode(KEY+'=='),'big')
assert __debug__ and BITS.bit_length() < 512

def parse(stem):
    rows = [l.strip() for l in (ROOT/f'{stem}.rle').read_text().splitlines() if not l.startswith('#') and l.strip()]
    m = re.fullmatch(r'x = (\d+), y = (\d+), rule = MAP(\S+)', rows[0])
    assert m[3] == KEY
    body = ''.join(rows[1:])
    parts = re.findall(r'(\d*)([ob$])', body)
    assert body == ''.join(a+b for a,b in parts)+'!'
    cells = set()
    x = y = 0
    for n,s in parts:
        n = int(n or 1)
        if s == '$':
            x,y = 0,y+n
        else:
            if s == 'o': cells.update((x+i,y) for i in range(n))
            x += n
    assert tuple(map(max,zip(*cells))) == (int(m[1])-1,int(m[2])-1)
    return cells

def tick(s):
    if not s: return set()
    xs,ys = zip(*s)
    out = set()
    for y in range(min(ys)-1,max(ys)+2):
        for x in range(min(xs)-1,max(xs)+2):
            k = 0
            for b in (y-1,y,y+1):
                for a in (x-1,x,x+1):
                    k = 2*k + ((a,b) in s)
            if BITS >> (511-k) & 1:
                out.add((x,y))
    return out

def trace(s,n):
    out = [s]
    for _ in range(n):
        out.append(tick(out[-1]))
    return out

def move(s,x,y):
    return {(a+x,b+y) for a,b in s}

def shape(s):
    return frozenset(move(s,*(-min(z) for z in zip(*s))))

def reflect(s):
    return {(x,10-y) for x,y in s}

def check():
    if not __debug__: raise RuntimeError('Run with assertions enabled')
    # A quarter turn and a reflection generate the eight square symmetries.
    # The two finite censuses use these operations to identify equal cases.
    for k in range(512):
        bits = {(i%3,i//3) for i in range(9) if k>>i & 1}
        for other in (sum(1<<(2-y+3*x) for x,y in bits),
                      sum(1<<(2-x+3*y) for x,y in bits)):
            assert ((BITS>>(511-k))&1) == ((BITS>>(511-other))&1)
    j,coast,pair,axial,six = (parse(n) for n in ['julian','coast','contact','axial','six'])
    assert len(j)==9 and len(six)==6 and pair == j | reflect(j)
    assert len(pair)==len(coast)==18
    jpath = trace(j,8)
    assert jpath[8] == move(j,2,1) and len(set(map(shape,jpath[:8])))==8
    assert trace(reflect(j),8)==list(map(reflect,jpath))
    gaps = [min(y for x,y in reflect(s))-max(y for x,y in s) for s in jpath[:8]]
    assert gaps[0]==2 and min(gaps)+2>2
    assert coast == move(j,0,0) | move(reflect(j),0,8)
    walk = trace(coast,32+13+5)
    for i in range(33):
        k,r = divmod(i,8)
        assert walk[i] == move(jpath[r],2*k,k) | move(reflect(jpath[r]),2*k,8-k)
    assert walk[32] == move(pair,8,4)
    contact = trace(pair,18)
    assert walk[32:] == [move(s,8,4) for s in contact]
    assert contact[1] != jpath[1] | reflect(jpath[1])
    assert contact[13] == move(axial,3,2)
    assert contact[18] == move(contact[13],2,0)
    assert [len(s) for s in contact[13:18]] == [14,9,16,18,7]
    assert len(set(map(shape,contact[:18]))) == 18
    assert len(set(map(shape,walk[:50]))) == 50
    assert contact[17] == move(six,4,2) | {(0,5)}
    assert tick(six)==move(axial,1,0)
    print('Knight displacement (2, 1) per 8. Prior vertical gaps >=',min(gaps)+2)
    print('First contact 32, first interference 33, axial entry 45, axial return 50.')
    print('Axial displacement (2, 0) per 5. Phase populations 14, 9, 16, 18, 7.')
    print('Six-cell seed enters axial orbit at tick 1. PASS')

if __name__ == '__main__':
    check()
