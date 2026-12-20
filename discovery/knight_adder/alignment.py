"""Optional full two-bit negative controls for the independent certificate."""
from independent import S, stress
from itertools import product
from pathlib import Path
import csv,sys

def main():
    rows=[]
    for offset in (S,(143,-24),(142,-23)):
        bad=[]
        for x,y in product(range(4),repeat=2):
            ok,pop,diff=stress(offset,x,y)
            rows.append((*offset,x,y,x+y,x%2*y%2,int(ok),pop,diff))
            if not ok:bad.append((x,y))
        print(offset,'mismatches',bad,flush=True)
    if '--emit' in sys.argv:
        with Path(__file__).with_name('alignment.csv').open('w',encoding='ascii',newline='') as f:
            w=csv.writer(f)
            w.writerow('dx dy x y sum carry_to_high correct live_at_read wrong_cells'.split())
            w.writerows(rows)
    else:
        records=Path(__file__).with_name('alignment.csv').read_text().splitlines()[1:]
        assert [tuple(map(int,s.split(','))) for s in records]==rows
    assert all(r[6] for r in rows[:16])
    assert all(bool(r[6])==(not bool(r[5])) for r in rows[16:])
    print('PASS 48 layouts and operands. Both one-cell shifts fail exactly on the carry cases.')

if __name__=='__main__':main()
