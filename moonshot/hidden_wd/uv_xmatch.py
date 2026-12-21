"""Cross-match circular Gaia DR4 SB1 orbits (data/sb1_circular.csv) with GALEX GUVcat AIS (VizieR II/335) via CDS XMatch."""
import pandas as pd, numpy as np
from astropy.table import Table
from astroquery.xmatch import XMatch
import astropy.units as u
s = pd.read_csv('data/sb1_circular.csv'); print('SB1 circular', len(s))
t = Table.from_pandas(s[['source_id', 'ra', 'dec']])
x = XMatch.query(cat1=t, cat2='vizier:II/335/gaiscat' if False else 'vizier:II/335/guvcat', max_distance=3 * u.arcsec, colRA1='ra', colDec1='dec').to_pandas()
print('matches', len(x)); print([c for c in x.columns][:40])
x.to_csv('data/sb1_guvcat.csv', index=False)
