"""One-time pull of public epoch velocities. Work in per-pair temporary cache directories."""
from pathlib import Path
import subprocess,sys,tempfile,os
import pandas as pd
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'epochs'
CODE="""
from pathlib import Path
import sys
sys.path.insert(0,sys.argv[1])
from doubles import fetch_epoch as rv
rv.targets[:]=[int(x) for x in sys.argv[3:]]
rv.fields.extend(['rv_assumed_sb2','raw_radial_velocity_error','emission_lines'])
Path('cache').mkdir()
parts=list(rv.fetch())
if not parts: raise RuntimeError("No epoch measurements")
t=rv.pa.concat_tables(parts).to_pandas()
assert set(t.source_id).issubset(set(rv.targets))
assert not t.duplicated(['source_id','transit_id']).any()
t.sort_values(['source_id','obs_time_rv']).to_csv(sys.argv[2],index=False)
"""

def main():
    OUT.mkdir(exist_ok=True)
    t=pd.read_csv(ROOT/'prior_screen.csv',dtype={'source1':str,'source2':str})
    first=[12,28,15,18,20,0]
    for i in first+[i for i in t.row if i not in first]:
        row=t.loc[i]
        path=OUT/f'p{i:02d}.csv'
        temp=path.with_suffix('.tmp')
        if path.exists():continue
        try:
            with tempfile.TemporaryDirectory() as folder:
                subprocess.run([sys.executable,'-c',CODE,str(ROOT.parents[1]),str(temp),row.source1,row.source2],
                    cwd=folder,check=True,timeout=360,stdout=subprocess.DEVNULL)
            frame=pd.read_csv(temp,dtype={'source_id':str})
            print(i,frame.groupby('source_id').size().to_dict(),flush=True)
            temp.replace(path)
        except (subprocess.SubprocessError,OSError,ValueError) as exc:
            print('incomplete',i,type(exc).__name__,flush=True)
if __name__=='__main__':
    main()
