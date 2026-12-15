"""Run packaged offline verifications in a clean Python process for each stage."""
from pathlib import Path
import subprocess
import sys
import pandas as pd
base=Path(__file__).resolve().parent
for step in ['auriga/recover.py','auriga/diagnostics.py','auriga/catalog_checks.py','auriga/spectra.py','auriga/figure.py','search/summary.py','cassiopeia/stress.py','cassiopeia/figure.py','cassiopeia/ps.py','cassiopeia/velocities.py','cassiopeia/parallax.py','cassiopeia/fit.py','cassiopeia/model_plot.py','cassiopeia/dust.py','cassiopeia/noc.py','search/member_audit.py','cassiopeia/vizier_members.py','cassiopeia/neighbours.py','cassiopeia/faint.py','search/extra_fields.py','cassiopeia/stack.py','cassiopeia/pair_plot.py','cassiopeia/associations.py','cassiopeia/wdss.py','cassiopeia/matched.py','cassiopeia/recover_pairs.py','cassiopeia/recovery_plot.py']:
    path=base/step
    print(step,flush=True)
    subprocess.run([sys.executable,path.name],check=True,cwd=path.parent)
p=base/'auriga/results'
a=pd.read_csv(p/'counts.csv')
assert list(a.loc[a.radius_arcmin==9,'count'])==[21,12,42,24,35,114]
assert len(pd.read_csv(p/'lamost.csv'))==2
assert len(pd.read_csv(p/'bright.csv'))==16
assert (p/'auriga.png').stat().st_size>30000
print('All local checks passed.')
