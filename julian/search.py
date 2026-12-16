"""Find a translating letter J under a binary, rotation/reflection symmetric rule."""
from itertools import product
from pathlib import Path
import json
from pysat.card import CardEnc
from pysat.solvers import Solver

def canonical(mask):
    cells=[(i%3-1,i//3-1) for i in range(9) if mask>>i&1]
    return min(sum(1<<((a*x+1)+3*(b*y+1)) for x,y in (cells if not flip else [(v,u) for u,v in cells]))
               for a,b,flip in product((-1,1),(-1,1),(0,1)))

def search(period,dx,dy,w,h,letter):
    classes=[canonical(m) for m in range(512)]
    assert len(set(classes))==102
    rule=[x+1 for x in classes]
    with Solver(name="cadical195") as solver:
        add=solver.add_clause
        for m,k in enumerate(rule):
            if m.bit_count()<2:
                add([-k])
        def cell(t,x,y):
            x-=t*dx//period
            y-=t*dy//period
            if 0<=x<w and 0<=y<h:
                return 513+(t%period)*w*h+y*w+x
            return 0
        for x,y in product(range(w),range(h)):
            state=y<len(letter) and x<len(letter[y]) and letter[y][x]=='J'
            add([cell(0,x,y)*(1 if state else -1)])
        for t in range(period):
            for i,j in product(range(-1,w+1),range(-1,h+1)):
                x,y=i+t*dx//period,j+t*dy//period
                n=[cell(t,x+u,y+v) for v in (-1,0,1) for u in (-1,0,1)]
                out=cell(t+1,x,y)
                active=[k for k,v in enumerate(n) if v]
                for bits in product((0,1),repeat=len(active)):
                    k=rule[sum(b<<idx for b,idx in zip(bits,active))]
                    clause=[-n[idx] if b else n[idx] for b,idx in zip(bits,active)]
                    if out:
                        add(clause+[-k,out])
                        add(clause+[k,-out])
                    else:
                        add(clause+[-k])
        print("searching",period,dx,dy,w,h,flush=True)
        if not solver.solve():
            print('unsatisfiable')
            return False
        while True:
            model=set(solver.get_model())
            best=sorted(k for k in set(rule) if k in model)
            print('live classes',len(best),flush=True)
            solver.append_formula(CardEnc.atmost(sorted(set(rule)),bound=len(best)-1,top_id=solver.nof_vars()).clauses)
            if not solver.solve():
                break
        if best:
            result=dict(period=period,dx=dx,dy=dy,seed=letter,live=sorted({k-1 for k in rule if k in model}))
            print(result)
            Path('solution.json').write_text(json.dumps(result,indent=2)+'\n')
            return True

if __name__=='__main__':
    for p in range(2,9):
        if search(p,2,1,4,5,['JJJJ','..J.','..J.','J.J.','.J..']):break
