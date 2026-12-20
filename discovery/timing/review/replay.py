"""Replay without changing the delivered input files. Standard scientific Python stack."""
import hashlib
from pathlib import Path
import subprocess
import sys
import shutil
import tempfile

import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")


def main():
    for line in (ROOT/'SHA256SUMS').read_text().splitlines():
        h,name=line.split('  ')
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=h:
            raise ValueError("Changed file "+name)
    with tempfile.TemporaryDirectory() as work:
        root=Path(work)
        for f in ROOT.iterdir():
            if f.is_file() and f.suffix in ('.txt','.py','.csv'):
                shutil.copyfile(f,root/f.name)
        for name in ['asas','recheck','velocity','velocity_map','plot']:
            subprocess.run([sys.executable,name+'.py'],cwd=root,check=True)
        d=pd.read_csv(root/'tested.csv')
        assert len(d)==783 and not d.duplicated(['field','FRAME']).any()
        assert (d.MAG_0==d.mag).all()
        for name in ('scores','velocity_test','core'):
            old=pd.read_csv(ROOT/'results'/(name+'.csv'))
            new=pd.read_csv(root/(name+'.csv'))
            assert list(old.columns)==list(new.columns)
            np.testing.assert_allclose(old.select_dtypes('number'),new.select_dtypes('number'),
                                       rtol=2.e-4,atol=2.e-5)
        table=pd.read_csv(root/'best.csv')
        assert len(table)==15
        for _,g in table.groupby('test'):
            loss=g.set_index('model').loss
            assert loss.circular<loss.jump<loss.linear
        assert (root/'eclipse-test.png').stat().st_size>30000
        print("PASS: raw ASAS reduction, TESS/Gaia fit, timing stress tests, velocity checks, plot")


if __name__=='__main__':
    main()
