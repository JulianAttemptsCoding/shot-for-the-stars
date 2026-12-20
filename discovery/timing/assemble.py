"""Assemble the local timing review packet, including a frozen TESS template."""
from pathlib import Path
import shutil
import hashlib
import inspect
import tempfile
import sys
import zipfile
import contextlib
import io
import numpy as np

ROOT=Path(__file__).resolve().parent
REV=ROOT/'review'
H=ROOT/'historical'
sys.path.insert(0,str(ROOT.parent))
import timing_clock as tc
sys.path.insert(0,str(tc.TRAIN))
import timing


def build(out):
    for name in ('replay.py','plot.py','README.md','eclipse-test.png'):
        shutil.copyfile(REV/name,out/name)
    for p in list(H.glob('*.txt'))+[H/x for x in ('gaia_rv.csv','recheck.py','velocity.py',
             'velocity_map.py','protocol.md')]:
        shutil.copyfile(p,out/p.name)
    for name in ('primary_times.csv','gaia_offsets.csv','model.py'):
        shutil.copyfile(tc.TRAIN/name,out/name)
    # Use the same equations with the packet root as the training directory.
    imports="""import io,sys,tempfile,shutil,os,runpy
from pathlib import Path
from contextlib import redirect_stdout
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.utils import iers
iers.conf.auto_download=False
TRAIN=Path(__file__).resolve().parent
TARGET=SkyCoord(171.9493514,-72.1907623,unit='deg').cartesian.xyz.value
"""
    funcs=[inspect.getsource(f) for f in (tc.original,tc.design,tc.predict)]
    (out/'timing_clock.py').write_text(imports+'\n'.join(funcs),encoding='utf8')
    timing.C=str(tc.TRAIN/'../../search/groups/alias_454543162_')
    with contextlib.redirect_stdout(io.StringIO()):
        _,tpl=timing.run('cut')
    np.savetxt(out/'template.csv',np.c_[tpl.x,tpl.y],delimiter=',',header="abs_days,normalized_flux")
    # Only replace the pixel-extraction step by the tabulated profile.
    raw=(H/'asas.py').read_text(encoding='utf8')
    raw=raw[:raw.index('sys.path.insert')]+'import timing_clock as tc\nfrom scipy.interpolate import interp1d\n'+raw[raw.index('TARGET='):]
    raw=raw.replace('_,tpl=timing.run("cut")',
           'tpl=interp1d(*np.loadtxt(HERE/"template.csv",delimiter=",").T,bounds_error=False,fill_value=1.)')
    assert 'timing.run' not in raw
    (out/'asas.py').write_text(raw,encoding='utf8')
    (out/'results').mkdir()
    for name in ('tested','scores','best','core','velocity_test','velocity_residuals','timing_velocity_grid'):
        shutil.copyfile(H/(name+'.csv'),out/'results'/(name+'.csv'))
    files=sorted(f for f in out.rglob('*') if f.is_file())
    (out/'SHA256SUMS').write_bytes(''.join(hashlib.sha256(f.read_bytes()).hexdigest()+'  '+
        f.relative_to(out).as_posix()+'\n' for f in files).encode())


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        folder=Path(tmp)
        build(folder)
        with zipfile.ZipFile(ROOT.parent/'TIC454543162-review.zip','w',compression=zipfile.ZIP_DEFLATED) as archive:
            for p in sorted(folder.rglob('*')):
                if p.is_file():
                    archive.write(p,p.relative_to(folder).as_posix())
