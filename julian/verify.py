"""Check the infinite grid without assuming the solver's moving box."""
import base64, json
from pathlib import Path
from itertools import product
root=Path(__file__).resolve().parent
s=json.loads((root/'solution.json').read_text())
seed={(x,y) for y,line in enumerate(s['seed']) for x,c in enumerate(line) if c=='J'}
def orbit(k):
    grid=[format(k,'09b')[i:i+3] for i in (0,3,6)]
    for i in range(4):
        for m in [grid,grid[::-1]]:
            yield int(''.join(m),2)
        grid=[''.join(row) for row in zip(*grid[::-1])]
def encode(bits):
    return 'MAP'+base64.b64encode(int(bits,2).to_bytes(64,'big')).decode().rstrip('=')
life=''.join(str(int(k.bit_count()==3 or (k.bit_count()==4 and k&16!=0))) for k in range(512))
assert encode(life)=='MAPARYXfhZofugWaH7oaIDogBZofuhogOiAaIDogIAAgAAWaH7oaIDogGiA6ICAAIAAaIDogIAAgACAAIAAAAAAAA'
def tick(a,rule):
    points={(x+i,y+j) for x,y in a for i,j in product(range(-1,2),repeat=2)}
    def key(x,y):
        return int(''.join('1' if (x+i,y+j) in a else '0' for j in range(-1,2) for i in range(-1,2)),2)
    return {(x,y) for x,y in points if key(x,y) in rule}
def move(a,x,y):
    return {(i+x,j+y) for i,j in a}
def normal(a):
    return move(a,-min(x for x,y in a),-min(y for x,y in a))
def expand(keys):
    return {v for k in keys for v in orbit(k)}
rule=expand(s['live'])
assert len(seed)==9 and len(s['live'])==25 and all(k.bit_count()>=2 for k in rule)
p=seed
frames=[]
for i in range(8):
    frames.append(sorted(p))
    assert all(0<=x-i*2//8<4 and 0<=y-i//8<5 for x,y in p)
    if i:assert normal(p)!=normal(seed)
    p=tick(p,rule)
assert p==move(seed,2,1)
for k in s['live']:
    p=seed
    for i in range(8):
        p=tick(p,rule-set(orbit(k)))
    assert p!=move(seed,2,1)
seen={0}
for frame in frames:
    a=set(map(tuple,frame))
    for x,y in {(x+i,y+j) for x,y in a for i,j in product(range(-1,2),repeat=2)}:
        mask=int(''.join('1' if (x+i,y+j) in a else '0' for j in range(-1,2) for i in range(-1,2)),2)
        seen.add(min(orbit(mask)))
assert len(seen)==58 and len(seen|{1,2,16})==59 and set(s['live'])<=seen
bits=''.join(str(int(i in rule)) for i in range(512))
code=encode(bits)
print(code, [len(x) for x in frames])
(root/'julian.rle').write_text('#N Julian\'s Knight\n#C AI-assisted construction, December 2026. Custom isotropic rule.\nx = 4, y = 5, rule = '+code+'\n4o$2bo$2bo$obo$bo!\n')
(root/'orbit.json').write_text(json.dumps(dict(frames=frames,rule=code,bits=bits))+'\n')

(root/'knight.html').write_text((root/'display.in').read_text().replace('__DATA__',(root/'orbit.json').read_text().strip()),encoding='utf8',newline='\n')
