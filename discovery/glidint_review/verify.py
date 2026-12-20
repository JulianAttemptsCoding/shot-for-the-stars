"""Reproduce the GlidINT sample audit with Python 3.10+ and no package installs."""
import argparse
import csv
import hashlib
import io
from pathlib import Path
import re
import sys
import tarfile
from urllib.request import urlopen

DATA = {
    "GlidINT.txt": (
        "https://sim.zpsou.eu/interna242/~mamaral/gliders/GlidINT.txt",
        "f5a1ce877c5a455e9adf1b9105030f89b944fb632ad4b181e90722018c3eaab4"),
    "python-lifelib-2.5.6.tar.gz": (
        "https://files.pythonhosted.org/packages/f0/49/a1f2212a54627d199f9e7516131568b7169c547cb068ceb2ea65bcf2cb10/python-lifelib-2.5.6.tar.gz",
        "25cad90d0bfc4354914d2c89951ab2221ab942add84d07e1470c109a1726d2c0")
}
CASES = {7622:10, 8530:80, 14214:498, 15480:156, 18221:432, 19336:126}
CORRECT = {
    14214: ("B245-iq6-n/S", "B23a456/S2n4w5-eijry6cn78"),
    18221: ("B245-i6-n/S", "B24567c8/S3i4cw5acqy6n78")
}


def get(folder, name, download):
    path = folder / name
    url, digest = DATA[name]
    if path.exists():
        data = path.read_bytes()
    elif download:
        with urlopen(url, timeout=60) as response:
            data = response.read(12000000)
    else:
        raise FileNotFoundError(f'{path} missing. Use --download to fetch the public snapshot.')
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f'{name} differs from the reviewed snapshot. Compare versions separately.')
    if not path.exists():
        folder.mkdir(exist_ok=True, parents=True)
        with path.open('xb') as f:
            f.write(data)
    return data


def labels(data):
    # Read only the 512 lookup characters. Never import or run third-party code.
    with tarfile.open(fileobj=io.BytesIO(data)) as tf:
        code = tf.extractfile('python-lifelib-2.5.6/lifelib/genera/isotropic.py').read().decode()
    section = code.split('def squarelord():')[1].split('return lord')[0]
    letters = ''.join(re.findall(r'lord \+= "([^"]+)"',section))
    assert len(letters)==512
    keys = [('S' if i&16 else 'B')+str((i&495).bit_count())+letter.strip('_')
            for i,letter in enumerate(letters)]
    assert len(set(keys))==102
    return keys


def parse(rule, keys):
    out = set()
    for part in rule.split('/'):
        assert part[0] in 'BS'
        tokens = re.findall(r'[0-8]-?[a-z]*',part[1:])
        assert ''.join(tokens)==part[1:]
        for tok in tokens:
            pool = {k for k in keys if k[:2]==part[0]+tok[0]}
            names = {part[0]+tok[0]+l for l in tok[1:] if l!='-'}
            assert names<=pool
            out |= pool-names if '-' in tok or not names else names
    assert 'B0' not in out
    return out


def cells(body):
    assert body.endswith('!') and re.fullmatch(r'[0-9bo$]+!',body)
    text = re.sub(r'([0-9]+)([bo$])',lambda m:m[2]*int(m[1]),body[:-1])
    return {complex(x,y) for y,row in enumerate(text.split('$'))
            for x,c in enumerate(row) if c=='o'}


def replay(seed, live, keys, period):
    offsets = [complex(x,y) for y in (-1,0,1) for x in (-1,0,1)]
    path = [seed]
    encountered = {'B0'}
    for _ in range(period):
        s = path[-1]
        nxt = set()
        for p in {v+d for v in s for d in offsets}:
            key = keys[sum(1<<i for i,d in enumerate(offsets) if p+d in s)]
            encountered.add(key)
            if key in live:
                nxt.add(p)
        path.append(nxt)
    return path,encountered


def confirm(row,keys):
    dx,dy,p,n,lo,hi,rle,index = row
    index,p,n = int(index),int(p),int(n)
    seed = cells(rle)
    shifts = {complex(x,y)*d for x,y in [(int(dx),int(dy)),(int(dy),int(dx))] for d in [-1,1]}
    assert int(dy)==0 and int(dx)==p
    endpoints = CORRECT.get(index,(lo,hi))
    lower,upper = (parse(r,keys) for r in endpoints)
    trajectory,queried = replay(seed,lower,keys,p)
    assert replay(seed,upper,keys,p)[0]==trajectory
    move, = [d for d in shifts if {v+d for v in seed}==trajectory[-1]]
    norm = lambda s: frozenset(x-min(s,key=lambda z:(z.real,z.imag)) for x in s)
    first = norm(seed)
    assert all(norm(s)!=first for s in trajectory[1:-1])
    if index in CORRECT:
        # A compatible rule fixes exactly the outputs queried on this orbit.
        assert lower<=queried and upper==lower|(set(keys)-queried)
    counts = [len(s) for s in trajectory[:-1]]
    assert min(counts)==CASES[index] and n!=min(counts)
    bad = []
    for role,rule in [('lower',lo),('upper',hi)]:
        trial,_ = replay(seed,parse(rule,keys),keys,p)
        if trial!=trajectory:
            assert all({v+d for v in seed}!=trial[-1] for d in shifts)
            tick = next(t for t,s in enumerate(trial) if s!=trajectory[t])
            bad.append((role,tick,len(trial[-1])))
    expected = {14214:[('upper',16,492)],18221:[('lower',15,440)]}
    assert bad==expected.get(index,[])
    return [index,p,n,min(counts),int(move.real),int(move.imag),
            *(bad[0] if bad else ('','','')),*endpoints,' '.join(map(str,counts))]


def main():
    if not __debug__:
        raise RuntimeError('Run without -O. Validation uses assertions.')
    parser = argparse.ArgumentParser()
    parser.add_argument('--cache',type=Path,default=Path('data'))
    parser.add_argument('--download',action='store_true')
    args = parser.parse_args()
    keys = labels(get(args.cache,'python-lifelib-2.5.6.tar.gz',args.download))
    rows = get(args.cache,'GlidINT.txt',args.download).decode('ascii').splitlines()
    # Positive and negative controls independent of GlidINT's notation.
    glider = cells('bo$2bo$3o!')
    assert replay(glider,parse('B3/S23',keys),keys,4)[0][-1]=={v+1+1j for v in glider}
    assert not replay(glider,set(),keys,1)[0][-1]
    assert parse('B2-a/S',keys)==parse('B2ceikn/S',keys)
    results = [confirm(r,keys) for line in rows if (r:=line.rstrip(',').split(' : '))
               and int(r[-1]) in CASES]
    assert len(results)==len(CASES) and {r[0] for r in results}==set(CASES)
    out = csv.writer(sys.stdout,lineterminator='\n')
    out.writerow('id period stated_min actual_min dx dy failing_endpoint first_difference final_population lower upper phase_populations'.split())
    out.writerows(results)


if __name__=='__main__':
    main()
