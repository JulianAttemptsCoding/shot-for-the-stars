"""Full one-bit two-addition timing census in the unmodified J rule.
The masks check every update for disagreement, even if the grid later heals.
"""
from collections import Counter, defaultdict
import csv
from functools import lru_cache
from itertools import product, groupby
from pathlib import Path
import sys
import io

import arithmetic as b
import independent as a
from batch_readout import evolve
from audit_slope import evolve as scatter

if not __debug__:
    raise RuntimeError("Enable assertions")
ROOT=Path(__file__).resolve().parent
MAX=480
WORDS=list(product((0,1),repeat=2))
GAPS=(1<<(MAX+1))-2


def masks(live):
    packed={}
    for x,y in live:
        for dx,dy in product((-1,0,1),repeat=2):
            center=x+dx,y+dy
            packed[center]=packed.get(center,0)|(1<<(4+dx+3*dy))
    return packed


@lru_cache(None)
def history(word):
    live=a.initial((*word,0),-29-MAX)
    rows={}
    for t in range(-29-MAX,468+MAX+17):
        rows[t]=live
        if t<=0:
            assert live==a.initial((*word,0),t)
        if t>=468:
            assert live==a.target((*word,0),t)
        live=b.step(live)
    return rows


def index(old):
    # Bit t+29 marks the presence of this neighborhood at this output site.
    windows=defaultdict(dict)
    for t in range(-29,468+MAX):
        bit=1<<(t+29)
        for p,n in masks(history(old)[t]).items():
            d=windows[p]
            d[n]=d.get(n,0)|bit
    return windows


def events(windows,new):
    touch=bad=0
    for u in range(-29-MAX,468):
        shift=u+29
        for p,m in masks(history(new)[u]).items():
            if p not in windows:
                continue
            for n,times in windows[p].items():
                gaps=(times>>shift if shift>=0 else times<<(-shift)) & GAPS
                touch |= gaps
                if gaps and a.TABLE[n|m]!=(a.TABLE[n]|a.TABLE[m]):
                    bad |= gaps
    return touch,bad


def compare(old,new,windows):
    touch,bad=events(windows,new)
    cases=[]
    gaps=[]
    p=history(old)[-29]
    near=a.halo(p)
    for d in range(1,MAX+1):
        q=history(new)[-29-d]
        if near&q:
            continue
        gaps.append(d)
        cases.append(dict(start=sorted(p|q),ticks=497+d))
    results=evolve(cases)
    for d,live in zip(gaps,results):
        want=history(old)[468+d]|history(new)[468]
        extra,missing=len(live-want),len(want-live)
        changed=bool((bad>>d)&1)
        shared=bool((touch>>d)&1)
        assert changed or live==want
        assert shared or not changed
        branch='failed' if live!=want else 'recovered' if changed else 'silent' if shared else 'clear'
        stable=live==want
        if stable:
            for delay in range(1,17):
                live=scatter(live)
                stable &= live==(history(old)[468+d+delay]|history(new)[468+delay])
        yield (''.join(map(str,old)),''.join(map(str,new)),d,branch,len(want),extra,missing,int(stable))


def census():
    rows=[]
    for old in WORDS:
        windows=index(old)
        for new in WORDS:
            part=list(compare(old,new,windows))
            rows.extend(part)
            print(old,new,len(part),dict(Counter(r[3] for r in part)),
                  [r[2] for r in part if r[3]=='recovered'][:12],flush=True)
        del windows
    buf=io.StringIO()
    writer=csv.writer(buf,lineterminator='\n')
    writer.writerow('earlier,later,gap,category,expected_cells,extra,missing,clean_plus_16'.split(','))
    writer.writerows(rows)
    path=ROOT/'recovery-census.csv'
    if '--emit' in sys.argv:
        path.write_text(buf.getvalue(),encoding='ascii')
    assert path.read_text(encoding='ascii')==buf.getvalue()
    print(len(rows),'qualified',Counter(r[3] for r in rows))
    print('clean at read only',sum(not r[7] and r[3]!='failed' for r in rows))
    good=[g for g in range(1,MAX+1) if sum(r[2]==g and r[7] for r in rows)==16]
    print('first universal readouts',good[:5], 'last bad or invalid',max(set(range(1,MAX+1))-set(good)))
    return rows


if __name__=='__main__':
    census()
