"""Direct finite-batch readouts. Requires Node.js. No periodic boundaries."""
import csv
import io
import json
from pathlib import Path
from random import Random
import subprocess
import sys

import arithmetic as b
import independent as a
import audit_slope as au
from stream_bound import spacing

HERE=Path(__file__).resolve().parent


def evolve(cases):
    raw=json.dumps(dict(rule=au.TABLE,cases=cases),separators=(',',':'))
    out=subprocess.run(['node',str(HERE/'batch_tiles.js')],input=raw,
                       text=True,capture_output=True,check=True)
    results=[frozenset(map(tuple,json.loads(line))) for line in out.stdout.splitlines()]
    assert len(results)==len(cases)
    return results


def start(i,old,gap):
    words=[(0,0)]*5
    if old=='A':
        words[3]=(1<<i,0)
    grids=[b.assemble(x,y,i+1,-29-j*gap) for j,(x,y) in enumerate(words)]
    grid=a.EMPTY.union(*grids)
    shared=sum(map(len,grids))-len(grid)
    # Check every pair of distinct words at launch. Within each word the
    # independent proof already covers the entire incoming regime.
    seen=set()
    close=False
    for g in grids:
        if not seen.isdisjoint(g):
            close=True
            break
        seen.update(a.halo(g))
    ticks=497+471*i+4*gap
    expected=a.site('P',ticks-29-3*gap,i) if old=='A' else a.EMPTY
    return dict(start=sorted(grid),ticks=ticks),expected,shared,int(close)


def quality():
    assert au.TABLE==''.join(map(str,a.TABLE))
    rng=Random(469)
    trials=[]
    truth=[]
    for t in range(33):
        seed={(rng.randrange(-17,18),rng.randrange(-13,14)) for _ in range(180)}
        trials.append(dict(start=sorted(seed),ticks=t))
        for _ in range(t):
            seed=a.advance(seed)
        truth.append(seed)
    assert evolve(trials)==truth
    print('Thirty-three exact whole-grid comparisons passed',flush=True)


def measure(rows,control):
    cases=[]
    info=[]
    for row in rows:
        d,i,old=int(row['gap']),int(row['digit']),row['older_lane']
        gap=spacing(i+1) if control else d
        case,expected,shared,close=start(i,old,gap)
        cases.append(case)
        info.append((d,i,old,gap,case['ticks'],shared,close,expected))
    for result,record in zip(evolve(cases),info):
        d,i,old,gap,ticks,shared,close,expected=record
        if control:
            assert result==expected and not close
        yield (d,i+1,old,gap,ticks,shared,close,len(result-expected),len(expected-result))


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    quality()
    rows=list(csv.DictReader((HERE/'separation-witnesses.csv').read_text().splitlines()))
    assert len(rows)==469
    controls=list({(r['digit'],r['older_lane']=='A'):r for r in rows}.values())
    sample=list(measure(rows[:1],False))[0]
    assert sample[-2:]==(101,9),sample
    print('Four-bit full simulation matches raw grid comparison',sample,flush=True)
    safe=list(measure(controls,True))
    print('Clean controls',len(safe),flush=True)
    if '--quick' in sys.argv:
        return
    data=[]
    for offset in range(0,len(rows),32):
        data.extend(measure(rows[offset:offset+32],False))
        print('checked',len(data),flush=True)
    assert len(data)==469
    report=io.StringIO()
    table=csv.writer(report,lineterminator='\n')
    table.writerow('gap,width,older_lane,period,file_tick,duplicate_cells,shared_window,extra,missing'.split(','))
    table.writerows(data)
    path=HERE/'batch-readouts.csv'
    if '--emit' in sys.argv:
        path.write_text(report.getvalue(),encoding='ascii')
    assert path.read_text(encoding='ascii')==report.getvalue()
    for name,group in [('all',data),('separate',[r for r in data if not r[6]]),
                       ('distinct',[r for r in data if not r[5]])]:
        print(name,len(group),'different',sum(bool(r[-2] or r[-1]) for r in group),
              'missing',sum(bool(r[-1]) for r in group))
    clean=[r[0] for r in data if r[-2:]==(0,0)]
    print('Clean gaps',clean)
    assert clean==[556,557,558] and [r[0] for r in data if r[6]]==[936,937]
    assert all(not r[5] for r in data)
    # Selected after the initial test. Keep the original outcomes visible.
    # One family of four-bit batches fills the three clean and two touching cases.
    patches=list(measure([dict(gap=d,digit=3,older_lane='A')
                          for d in clean+[936,937]],False))
    assert [r[-2:] for r in patches]==[(10,11),(10,9),(38,9),(61,14),(23,9)]
    eligible={r[0] for r in data+patches if not r[6] and (r[-2] or r[-1])}
    assert eligible==set(range(469,938))
    print('Separate launch counterexamples',len(eligible))
    if '--fixed' in sys.argv:
        fixed=[dict(gap=d,digit=5,older_lane='A') for d in range(469,938)]
        outcomes=[]
        for offset in range(0,len(fixed),32):
            outcomes.extend(measure(fixed[offset:offset+32],False))
        assert [r[0] for r in outcomes if r[-2:]==(0,0)]==[897,898,899,903]
        assert sum(r[6] for r in outcomes)==50
        print('Fixed six-bit 32+0 experiment, 465 changed, 50 shared windows at launch')


if __name__=='__main__':
    main()
