from pathlib import Path
import requests
g=Path(__file__).resolve().parent/'groups'
for f in g.glob('*.txt'):
    if f.with_suffix('.csv').exists():continue
    res=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',FORMAT='csv',LANG='ADQL',QUERY=f.read_text(encoding='utf-8-sig')),timeout=180)
    res.raise_for_status()
    assert res.content.startswith(b'source_id')
    f.with_suffix('.csv').write_bytes(res.content)
