"""Generate RUP certificates for every negative case and replay without search."""
from pathlib import Path
import gzip,sys
from pysat.solvers import Solver
from bounds import constraints,rule

root=Path(__file__).resolve().parent
def build(sat,period):
    keys=constraints(sat,period,25 if period==8 else None)
    if period==8:
        # Exclude exactly the published rule. A smaller rule would survive.
        sat.add_clause([-k if k-1 in rule else k for k in sorted(set(keys.values()))])

def generate(period,path):
    with Solver(name='glucose42',with_proof=True) as sat:
        build(sat,period)
        if sat.solve() is not False:
            raise ValueError('Counterexample at period '+str(period))
        proof=sat.get_proof()
        if period==2:
            # In this case the input itself has a unit propagation conflict.
            proof=['0']
    with gzip.open(path,'wt',encoding='ascii',newline='\n') as dst:
        for line in proof:
            if not line.startswith('d '):
                dst.write(line.strip()+'\n')
        if not proof or proof[-1].strip()!='0':
            dst.write('0\n')

def replay(period,path):
    # Ignore clause deletions. RUP remains valid with more proven clauses.
    with Solver(name='minisat22') as sat, gzip.open(path,'rt',encoding='ascii') as src:
        build(sat,period)
        limit=sat.nof_vars()
        for number,line in enumerate(src,1):
            clause=list(map(int,line.split()))
            if not clause or clause.pop()!=0 or any(not 1<=abs(x)<=limit for x in clause):
                raise ValueError('Malformed line '+str(number))
            # A clause follows if its negation conflicts by unit propagation.
            ok,_=sat.propagate(assumptions=[-x for x in clause])
            if ok:
                raise ValueError(f'Unproved clause {number} at p={period}')
            if not clause:
                if src.read().strip():
                    raise ValueError('Trailing proof data')
                return number
            sat.add_clause(clause)
    raise ValueError('No contradiction')

if __name__=='__main__':
    for period in range(2,9):
        path=root/'proofs'/f'p{period}.rup.gz'
        if '--generate' in sys.argv:
            path.parent.mkdir(exist_ok=True)
            generate(period,path)
        print(period,path.stat().st_size,replay(period,path),flush=True)
