"""Position-agnostic check of a public early LifeWiki pattern collection and Lepa."""
from pathlib import Path
import hashlib
import re
import runpy
import zipfile

import verify as v
ROOT = Path(__file__).resolve().parent
CACHE = ROOT.parents[1]/"search/groups"
LIB = runpy.run_path(str(ROOT.parent/"glidint_review/verify.py"))
COMMIT = "da960825fd04aab401d040912d01ce1029172b18"


def decode(t):
    cells=set()
    x=y=0
    for count,kind in re.findall(r"(\d*)([ob$])",t):
        n=int(count or 1)
        if kind=="$":
            x,y=0,y+n
        else:
            if kind=="o":
                if len(cells)+n>14:
                    return None
                cells.update((x+i,y) for i in range(n))
            x+=n
    return frozenset(cells)


def check():
    data=(CACHE/"python-lifelib-2.5.6.tar.gz").read_bytes()
    assert hashlib.sha256(data).hexdigest()=="25cad90d0bfc4354914d2c89951ab2221ab942add84d07e1470c109a1726d2c0"
    keys=LIB["labels"](data)
    lepa=LIB["parse"]("B2n3/S23-q",keys)
    rule=[int(k in lepa) for k in keys]
    star=decode("2b2o2$o2bo2$3o!")
    phases,_=v.trajectory(star,rule,8)
    assert len({v.norm(s) for s in phases[:-1]})==8
    delta=[d for d in ((a,b) for a in range(-2,3) for b in range(-2,3))
           if v.translate(star,*d)==phases[-1]]
    assert len(delta)==1 and sorted(map(abs,delta[0]))==[1,2]
    seed,fast=v.read("tick6")
    trail,_=v.trajectory(seed,fast,13)
    target={v.shape(s) for s in trail}
    assert not target & {v.shape(s) for s in phases}
    under_leap,_=v.trajectory(seed,rule,8)
    print("Lepa period 8, displacement",delta[0],"our seed under LeapLife",list(map(len,under_leap)))
    print("MAP change labels",[keys[i] for i in sorted(v.SOLUTIONS[6])])
    print("excluded free outputs",[keys[i] for i in (41,69,87)])
    short="B2-a3e4aijy5any/S01c2ackn3ae4eijqr5aiknr6c"
    for code in (short,short.replace("2-a","2ceikn")):
        enabled=LIB["parse"](code,keys)
        assert [int(k in enabled) for k in keys]==fast
    assert decode('obo2$4bo!')==seed
    assert v.shape(decode("o2$o2$2bo!"))==v.shape(seed)
    assert v.shape(decode("4o$2bo$2bo$obo$bo!"))==v.shape(v.J)
    source=CACHE/"thomasdunn_patterns.zip"
    if not source.exists():
        import requests
        resp=requests.get("https://codeload.github.com/thomasdunn/cellular-automata-patterns/zip/"+COMMIT,timeout=40)
        resp.raise_for_status()
        source.write_bytes(resp.content)
    records=[]
    hits=[]
    skip=total=0
    with zipfile.ZipFile(source) as z:
        assert z.comment.decode()==COMMIT
        for k in sorted(z.namelist()):
            if not k.lower().endswith(".rle"):
                continue
            total+=1
            lines=[s.strip() for s in z.read(k).decode('latin-1').splitlines() if s.strip() and not s.lstrip().startswith("#")]
            body="".join("".join(lines[1:]).split()).split("!")[0]
            if not re.fullmatch(r"(?:[0-9]*[ob$])+",body):
                skip+=1
                continue
            pattern=decode(body)
            if pattern is None:
                continue
            if len(pattern)==3:
                records.append((Path(k).name,v.shape(pattern)))
            if v.shape(pattern) in target:
                hits.append(Path(k).name)
    assert ("blinker.rle",v.shape(decode("3o!"))) in records
    assert ("preblock.rle",v.shape(decode("2o$o!"))) in records
    print("files, unsupported, 3-cell records, matching shapes",total,skip,len(records),hits)
    print(records)
    assert total==2382


if __name__=="__main__":
    check()
