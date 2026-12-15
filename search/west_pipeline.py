"""Optional western field and close-pair checks after the main input fetch."""
from pathlib import Path
import sys
import subprocess
import pandas as pd
import six_cones, six_vizier, west
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'cassiopeia'))
import epochs
if '--fetch' in sys.argv:
    epochs.fetch()
    six_cones.fetch()
    west.fetch()
    west.extra()
    west.further()
epochs.check()
six_vizier.check()
for name in ('six_analysis','west_test','west_shuffle'):
    subprocess.run([sys.executable,str(root/'search'/(name+'.py'))],check=True)
def read(name):
    return pd.read_csv(root/'search'/(name+'.csv'))
fields=read('six_fields')
assert len(fields)==97 and fields.groupby('patch').field_size.first().sum()==506322
for k,n in [(35447,12),(91779,13)]:
    overlap=read('six_overlaps').query('seed==@k')
    assert len(overlap)==10 and overlap.matches.sum()==0
    counts=read('west_controls').query('seed==@k and cut==2.5 and radius==6').sort_values('low')
    sims=read('west_shuffle').query('seed==@k and quality==1').sort_values('low')
    assert counts.observed.tolist()==sims.observed.tolist() and counts.observed.iloc[0]==n
    assert sims.joint_ge.iloc[0]==0 and sims.local_ge.iloc[1]>100
print('Western and epoch checks passed')
