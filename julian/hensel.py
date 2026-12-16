"""Canonical Hensel notation and D4/phase search keys. Run after verify.py."""
import base64
import json
import re
from pathlib import Path
from itertools import groupby

root = Path(__file__).resolve().parent
data = json.loads((root / "orbit.json").read_text())
# Neighborhood representatives in Golly order, gollybase/liferules.cpp lines 21-34.
letters = "ceaiknjqrytwz"
reps = [[0], [1,2], [5,10,3,40,33,68], [69,42,11,7,98,13,14,70,41,97],
        [325,170,15,45,99,71,106,102,43,101,105,78,108]]

def transforms(points):
    for _ in range(4):
        yield points
        yield [(-x,y) for x,y in points]
        points = [(-y,x) for x,y in points]

def indices(mask):
    points = [(i%3-1,i//3-1) for i in range(9) if mask >> i & 1]
    return {sum(1 << (4+x+3*y) for x,y in p) for p in transforms(points)}

groups = {}
for n in range(9):
    for ch, mask in zip(letters, reps[min(n,8-n)]):
        if n>4:
            mask ^= 495
        for state,center in [('B',0),('S',16)]:
            groups.setdefault((state,n),{})[ch] = indices(mask|center)
all_groups = [v for g in groups.values() for v in g.values()]
assert len(all_groups)==102 and sum(map(len,all_groups))==512
assert set.union(*all_groups)==set(range(512))

def canonical(bits):
    halves = []
    for state in 'BS':
        text = state
        for n in range(9):
            g = groups[state,n]
            assert all(len({bits[i] for i in k})==1 for k in g.values())
            keep = {ch for ch,k in g.items() if bits[min(k)]=='1'}
            if not keep:
                continue
            text += str(n)
            if len(keep)<len(g):
                pos = ''.join(sorted(keep))
                neg = '-'+''.join(sorted(g.keys()-keep))
                text += min([pos,neg],key=len)
        halves.append(text)
    return '/'.join(halves)

def decode(text):
    on = set()
    for half in text.split('/'):
        for num,minus,chars in re.findall(r'(\d)(-?)([a-z]*)',half):
            for ch,subset in groups[half[0],int(num)].items():
                if (not chars or ch in chars) != bool(minus):
                    on |= subset
    return ''.join('1' if k in on else '0' for k in range(512))

def rle(p):
    x0,y0 = min(x for x,y in p),min(y for x,y in p)
    live = {(x-x0,y-y0) for x,y in p}
    rows = [''.join('o' if (x,y) in live else 'b' for x in range(max(a for a,b in live)+1)).rstrip('b')
            for y in range(max(b for a,b in live)+1)]
    def run(c,g):
        n = len(list(g))
        return (str(n) if n>1 else '')+c
    return ''.join(run(c,g) for c,g in groupby('$'.join(rows)))+'!'

assert canonical(decode('B3/S23'))=='B3/S23'
assert canonical(decode('B2ceikn/S'))=='B2-a/S'
assert canonical(decode('B4-qjrtwz/S'))=='B4aceikny/S'
rule = canonical(data['bits'])
bits = decode(rule)
assert bits == data['bits']
assert 'MAP'+base64.b64encode(int(bits,2).to_bytes(64,'big')).decode().rstrip('=')==data['rule']
keys = {rle(p) for frame in data['frames'] for p in transforms(frame)}
assert len(keys)==64
(root/'equivalents.txt').write_text('\n'.join(sorted(keys))+'\n',newline='\n')
(root/'hensel.rle').write_text("#N Julian's Knight\nx = 4, y = 5, rule = "+rule+'\n'+rle(data['frames'][0])+'\n',newline='\n')
print(rule,len(keys))
