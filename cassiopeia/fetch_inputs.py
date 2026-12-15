"""Retrieve only public survey tables. Run from the repository root."""
from pathlib import Path
import sys
import shutil
import subprocess
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from fetch import download
target=root/'cassiopeia/data'
from panstarrs import fetch_ps
from model_inputs import additional
from noc import fetch_noc
from associations import fetch as fetch_associations
from imaging import cutouts
from wdss import get_wdss
from vizier_members import fetch_tables

def get():
    fetch_ps(download,target)
    additional(download,target)
    fetch_noc(target)
    fetch_associations()
    get_wdss()
    cutouts()
    fetch_tables()
    members=root/'search/groups/UCC_members.parquet'
    members.parent.mkdir(exist_ok=True)
    download('https://zenodo.org/records/20705026/files/UCC_members.parquet?download=1',members,allowed=[b'PAR1'])
    for q in sorted(target.glob('*.txt')):
        url='https://gea.esac.esa.int/tap-server/tap/sync'
        if q.stem.startswith('sim'):url='https://simbad.harvard.edu/simbad/sim-tap/sync'
        if q.stem.startswith('infra'):url='https://irsa.ipac.caltech.edu/TAP/sync'
        download(url,q.with_suffix('.csv'),params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=200000,QUERY=q.read_text(encoding='utf-8-sig')),allowed=[b'ra,',b'source_id',b'postcard_url',b'designation',b'main_id',b'solution_id',b'"'])
    if not (target/'outer120_12_0_0.csv').exists():
        subprocess.run([sys.executable,'-c','from newsky import load_region;load_region(120,12)'],cwd=root/'search',check=True)
        shutil.copyfile(root/'search/groups/outer120_12_0_0.csv',target/'outer120_12_0_0.csv')
if __name__=='__main__':get()
