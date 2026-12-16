"""Alternate SAT check with a fixed larger grid, exact exterior zeros and totalizer bound."""
from pysat.solvers import Solver
from pysat.card import CardEnc,EncType
from itertools import product
from verify import seed,orbit,rule,tick
from pathlib import Path
import json
def check(period,bound):
    keys={m:min(orbit(m))+1 for m in range(512)}
    with Solver(name='glucose42') as sat:
        for m in range(512):
            if m.bit_count()<=1:sat.add_clause([-keys[m]])
        def var(t,x,y):
            return 513+42*t+7*y+x
        for t in range(period+1):
            for y,x in product(range(6),range(6)):
                if t==0 or t==period:
                    dx,dy=(2,1) if t else (0,0)
                    sat.add_clause([var(t,x,y)*(1 if (x-dx,y-dy) in seed else -1)])
                elif not (t*2//period<=x<t*2//period+4 and y<5):
                    sat.add_clause([-var(t,x,y)])
        for t in range(period):
            x0=t*2//period
            for y,x in product(range(-1,6), range(x0-1,x0+5)):
                domain=[(1<<(8-3*j-i),var(t,x+i-1,y+j-1)) for j,i in product(range(3),repeat=2)
                        if x0<=x+i-1<x0+4 and 0<=y+j-1<5]
                for digit in range(1<<len(domain)):
                    v=keys[sum(k for i,(k,_) in enumerate(domain) if digit>>i&1)]
                    mismatch=[-u if digit>>i&1 else u for i,(_,u) in enumerate(domain)]
                    if y<0 or x<0 or x>=6:
                        sat.add_clause(mismatch+[-v])
                    else:
                        target=var(t+1,x,y)
                        sat.add_clause(mismatch+[v,-target])
                        sat.add_clause(mismatch+[-v,target])
        if bound is not None:
            sat.append_formula(CardEnc.atmost(list(set(keys.values())),bound=bound,top_id=sat.nof_vars(),encoding=EncType.totalizer).clauses)
        result=sat.solve()
        print(period,bound,result,flush=True)
        if result:
            model=set(sat.get_model())
            active={m for m,k in keys.items() if k in model}
            print("same rule",active==rule)
            sat.add_clause([-k if k in model else k for k in set(keys.values())])
            print('second optimal rule',sat.solve(),flush=True)
        return result

if __name__=='__main__':
    for i in range(2,8):
        assert not check(i,None)
    assert not check(8,24)
    assert check(8,25)
