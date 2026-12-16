"""Check survey coverage of both pairs with coordinate and positive controls."""
from pathlib import Path
import csv
import requests

root = Path(__file__).resolve().parent
cache = root.parent / 'search/groups'
catalogs = {
    'ls5': ('V/164/dr5', (79.4724, 54.0337, 900)),
    'rave6': ('III/283/ravedr6', (75.0, -45.0, 3600)),
    'galah3': ('J/MNRAS/508/4202/table1', (222.88208, -60.93078, 60)),
}
targets = {'puppis': (113.77813192, -12.20947425, 60), 'north': (79.4724, 54.0337, 60)}

def check(tag, catalog, field, ra, dec, radius):
    path = cache / f'{tag}_{field}.tsv'
    if not path.exists():
        r = requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv', params={
            '-source':catalog, '-c':f'{ra} {dec:+}', '-c.rs':radius,
            '-out.max':40, '-out.add':'_r'}, timeout=45)
        r.raise_for_status()
        if '#Name: '+catalog not in r.text:
            raise ValueError(catalog)
        path.write_bytes(r.content)
    lines = path.read_text(encoding='utf8').splitlines()
    assert f'#Name: {catalog}' in lines
    assert any(f'-c={ra:010.6f}{dec:+010.6f},rs={radius}.' in l for l in lines)
    assert not any('error' in l.lower() for l in lines if l.startswith('#INFO'))
    distances = [float(l.split('\t')[0]) for l in lines if l.strip()[:1].isdigit()]
    assert all(0<=d<=radius for d in distances)
    if field not in targets:
        assert distances
    return [catalog, field, ra, dec, radius, len(distances), min(distances, default=''), sum(d<=10 for d in distances)]

if __name__=='__main__':
    cache.mkdir(parents=True,exist_ok=True)
    rows = []
    for tag,(catalog,control) in catalogs.items():
        rows.append(check(tag,catalog,'positive' if tag=='galah3' else 'control',*control))
        for name,coords in targets.items():
            rows.append(check(tag,catalog,name,*coords))
    with (root/'coverage.csv').open('w',newline='') as dst:
        w=csv.writer(dst,lineterminator='\n')
        w.writerow(['catalog','field','ra_deg','dec_deg','radius_arcsec','rows_max_40','nearest_returned_arcsec','returned_within_10_arcsec'])
        w.writerows(rows)
