"""Check existing spectral coverage of all 22 candidates and rank follow-up targets."""
import io
import numpy as np
import pandas as pd
from astropy.io.votable import parse_single_table
from priority_check import sky, ROOT, CACHE, FIELDS, save


def catalogs():
    for name in ['west_spec','west_medspec']:
        t = parse_single_table(str(CACHE/f'{name}.xml')).to_table(use_names_over_ids=True)
        yield name, sky(t['ra_obs'].data, t['dec_obs'].data)
    for name in ['west_lamost','west_apogee']:
        lines = [line for line in (CACHE/f'{name}.tsv').read_text(encoding='utf8').splitlines()
                 if line and not line.startswith('#')]
        t = pd.read_csv(io.StringIO('\n'.join([lines[0]]+lines[3:])), sep='\t')
        yield name, sky(t._RAJ2000, t._DEJ2000)


def main():
    d = pd.read_csv(ROOT/'west_shortlist.csv', dtype={'region':str})
    w = d[d.region=='91779'].copy()
    assert len(w)==22 and w.source_id.is_unique
    rows = []
    for name, coords in catalogs():
        sep = sky(w.ra,w.dec).match_to_catalog_sky(coords)[1].arcsec
        rows.append(dict(catalogue=name, rows=len(coords), nearest_arcsec=min(sep),
                         within5=int(sum(sep<5))))
    print(save(rows,'spectra'))
    _, _, x, y, pl = FIELDS['west']
    w['gap'] = np.hypot(w.pmra-x,w.pmdec-y)
    cols = 'source_id ra dec phot_g_mean_mag teff ruwe pl parallax_error gap'.split()
    targets = w[(w.gap<.10) & (abs(w.pl-pl)<.05) & (w.ruwe<1.2) & w.radial_velocity.isna()]
    print(save(targets.nsmallest(6,'phot_g_mean_mag')[cols], 'targets').to_string(index=False))
    print('Gaia RV count', w.radial_velocity.count())


if __name__ == '__main__':
    main()
