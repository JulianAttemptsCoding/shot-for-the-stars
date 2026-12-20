"""Replay every archived 5S oblique speed equivalent to (2,1)/8."""
import csv
from hashlib import sha256
from pathlib import Path
import re
import requests

from seeds import ROOT, RULE, J, step, anchor, variants

CACHE = ROOT.parent / 'search/groups'
SOURCES = [
    ('apaap','76c493e17115089709414b38774409324c318adf','cbbf720105d57c968a4d7f56522e6d2f9261d7fdfea9f8d3519c18fddca63a5a'),
    ('AforAmpere','dd9a9be1efc54395d57124d6945f4cb9503c18c6','f136c3632e1bcba5b9cdad0177a1fa3c31ae1d9e651980ab5d3a3d095e91e7a9')]


def classes():
    masks=[[0],[1,2],[5,10,3,40,33,68],[69,42,11,7,98,13,14,70,41,97],
           [325,170,15,45,99,71,106,102,43,101,105,78,108]]
    lookup={}
    for n in range(9):
        for ch,rep in zip('ceaiknjqrytwz',masks[min(n,8-n)]):
            mask=rep if n<=4 else rep^495
            for swap in (0,1):
                for a in (-1,1):
                    for b in (-1,1):
                        pts=[(k%3-1,k//3-1) for k in range(9) if mask>>k&1]
                        k=sum(1<<(4+a*p[swap]+3*b*p[1-swap]) for p in pts)
                        lookup[k]=(0,n,ch)
                        lookup[k+16]=(1,n,ch)
    assert len(lookup)==512
    return lookup


CLASSES=classes()


def decode(rule):
    allowed=set()
    for side,part in enumerate(rule.upper().split('/')):
        assert part[0]=='BS'[side]
        for digit,minus,chars in re.findall(r'(\d)(-?)([a-z]*)',part.lower()):
            n=int(digit)
            for k in 'ceaiknjqrytwz':
                if (not chars or k in chars)!=bool(minus):
                    allowed.add((side,n,k))
    return [i for i in range(512) if CLASSES[i] in allowed]


def shape(code):
    s=set()
    x=y=0
    for n,op in re.findall(r'(\d*)([bo$])',code):
        count=int(n or 1)
        if op=='$':
            x=0
            y+=count
        else:
            if op=='o':
                s.update((x+i,y) for i in range(count))
            x+=count
    return s


def evolve(s,allowed):
    counts={}
    for x,y in s:
        for j in range(-1,2):
            for i in range(-1,2):
                cell=(x+i,y+j)
                counts[cell]=counts.get(cell,0)|(1<<(4+3*j+i))
    return {p for p,m in counts.items() if m in allowed}


def survey():
    target='B2cek3e4aijy5any/S1c2-ei3ae4jr5aikr6c'
    assert decode(target)==[i for i,x in enumerate(RULE) if x]
    phases=set()
    state=J
    for _ in range(8):
        phases.update(variants(state))
        assert step(state)==evolve(state,set(decode(target)))
        state=step(state)
    generators=set()
    for name in ('short','long'):
        generators.update(variants(shape((ROOT/(name+'.rle')).read_text().splitlines()[-1])))
    assert len(phases)==64 and len(generators)==16
    summary=[]
    speeds=[]
    shapes=[]
    for owner,rev,digest in SOURCES:
        path=CACHE/f'{owner}-{rev}.sss'
        if not path.exists():
            url=f'https://raw.githubusercontent.com/{owner}/sssss/{rev}/data/Oblique%20ships.sss.txt'
            response=requests.get(url,timeout=120)
            response.raise_for_status()
            assert sha256(response.content).hexdigest()==digest
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_bytes(response.content)
        assert sha256(path.read_bytes()).hexdigest()==digest
        rule_count=stored_count=speed_count=0
        with path.open(encoding='ascii') as f:
            for row,line in enumerate(f,1):
                pop,rule,x,y,p,code=map(str.strip,line.split(',',5))
                pop,x,y,p=map(int,(pop,x,y,p))
                if rule.lower()==target.lower():
                    rule_count+=1
                if pop in (5,9,10,11,14):
                    key=anchor(shape(code))[0]
                    if key in phases or key in generators:
                        stored_count+=1
                same_speed=x*4==y*8==p
                same_shape=pop in (5,9,10,11,14) and (key in phases or key in generators)
                if not same_speed and not same_shape:
                    continue
                speed_count+=same_speed
                s=shape(code)
                rulebits=set(decode(rule))
                assert len(s)==pop and 0 not in rulebits
                first=anchor(s)
                hits=[]
                for i in range(p):
                    key=anchor(s)[0]
                    if key in phases or key in generators:
                        hits.append(i)
                    s=evolve(s,rulebits)
                last=anchor(s)
                displacement=sorted((abs(last[1]-first[1]),abs(last[2]-first[2])))
                assert first[0]==last[0] and displacement==[y,x],(owner,row,displacement)
                details=[owner,row,p,x,y,pop,rule,code,' '.join(map(str,hits))]
                if same_speed:
                    speeds.append(details)
                if same_shape:
                    shapes.append(details)
        summary.append([owner,rev,row,rule_count,stored_count,speed_count])
    for filename,header,rows in [('speed_audit','archive line period dx dy cells rule seed matching_ticks',speeds),
                                 ('shape_audit','archive line period dx dy cells rule seed matching_ticks',shapes),
                                 ('archive_audit','archive revision records literal_rule stored_hits speed_records',summary)]:
        with (ROOT/(filename+'.csv')).open('w',newline='') as file:
            writer=csv.writer(file)
            writer.writerow(header.split())
            writer.writerows(rows)
    print(summary,len(set(tuple(x[2:-1]) for x in speeds)),'unique records',sum(x[2] for x in speeds),'ticks')
    print('hits',sum(bool(x[-1]) for x in speeds))


if __name__=='__main__':
    survey()
