"""Local comparisons for the western Cassiopeia overdensity."""
import io
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from astropy.coordinates import SkyCoord
from priority_inputs import ROOT, CACHE, FIELDS


def sky(ra, dec):
    return SkyCoord(ra, dec, unit='deg')


def save(rows, name):
    frame = pd.DataFrame(rows)
    frame.to_csv(ROOT/f'priority_{name}.csv', index=False, float_format='%.7g', lineterminator='\n')
    return frame


def audit():
    shortlist = pd.read_csv(ROOT/'west_shortlist.csv', dtype={'region':str})
    w = shortlist[shortlist.region == '91779']
    assert len(w) == w.source_id.nunique() == 22
    links = pd.read_csv(ROOT/'west_links.csv')
    links = links[links.source_id.isin(w.source_id)]
    u = pd.read_csv(CACHE/'ucc.csv')
    m = pd.read_parquet(CACHE/'UCC_members.parquet',
                        columns=['name','Source','RA_ICRS','DE_ICRS','pmRA','pmDE','Plx'])
    s = pd.read_csv(CACHE/'priority_simbad.csv')
    ra, dec, x, y, _ = FIELDS['west']
    center = sky(ra, dec)
    u['sep'] = center.separation(sky(u.RA_ICRS, u.DE_ICRS)).deg
    s['sep'] = center.separation(sky(s.ra, s.dec)).deg
    nearby = u[u.sep <= 2]
    rows = []
    for t in nearby.itertuples():
        a = m[m.name.isin(t.fnames.split(';'))]
        rows.append(dict(catalogue='UCC', name=t.Name, sep_deg=t.sep, pmra=a.pmRA.median(),
                         pmdec=a.pmDE.median(), raw_plx=a.Plx.median(), members=len(a)))
    for t in s.itertuples():
        rows.append(dict(catalogue='SIMBAD', name=t.main_id, sep_deg=t.sep,
                         pmra=t.pmra, pmdec=t.pmdec, raw_plx=t.plx_value))
    for row in rows:
        row['motion_gap'] = np.hypot(row['pmra']-x, row['pmdec']-y)
    table = save(sorted(rows, key=lambda t:t['sep_deg']), 'neighbors')
    print(table.head(5).to_string(index=False))
    # The bounding box fully encloses the 8 arcmin aperture plus the match radius.
    local = m[(abs(m.RA_ICRS-ra)<1) & (abs(m.DE_ICRS-dec)<1)]
    idx, sep, _ = sky(w.ra,w.dec).match_to_catalog_sky(sky(local.RA_ICRS,local.DE_ICRS))
    matches = w[['source_id']].copy()
    matches['nearest_ucc'] = local.name.to_numpy()[idx]
    matches['arcsec'] = sep.arcsec
    matches['dr4_id_hit'] = w.source_id.isin(m.Source)
    links = links.assign(dr3_id_hit=links.dr3_source_id.isin(m.Source))
    out = matches.merge(links[['source_id','dr3_source_id','probable_match','dr3_id_hit']].astype(
        {'dr3_source_id':'string'}), how='left')
    save(out, 'members')
    print(len(u),len(m),len(nearby),len(s),len(links),links.probable_match.sum(),
          sep.arcsec.min(),out.dr3_id_hit.sum(),out.dr4_id_hit.sum())
    catalogs = pd.read_csv(ROOT/'six_overlaps.csv')
    viz = []
    for i, t in enumerate(catalogs[catalogs.seed == 91779].itertuples()):
        text = (CACHE/f'vscan0_{i}.tsv').read_text(encoding='utf8')
        assert '#Name: '+t.table in text and 'rm=49.' in text and '#Column' in text
        lines = [line for line in text.splitlines() if line and not line.startswith('#')]
        assert max(0,len(lines)-3) == t.field_rows
        distances = np.array([])
        if lines:
            data = pd.read_csv(io.StringIO('\n'.join([lines[0]]+lines[3:])), sep='\t')
            coords = sky(data._RAJ2000, data._DEJ2000)
            distances = sky(w.ra,w.dec).match_to_catalog_sky(coords)[1].arcsec
        viz.append(dict(table=t.table, rows=t.field_rows, checked=len(w),
                        nearest_arcsec=distances.min() if lines else np.nan,
                        within5=int(sum(distances<5))))
    print(save(viz,'vizier').to_string(index=False))
    return set(w.source_id), set(links.dr3_source_id)


def evaluate(label, exclude):
    d = pd.read_csv(CACHE/f'priority_{label}.csv')
    assert d.source_id.is_unique and 1000 < len(d) < 50000
    old = label == 'dr3'
    ra, dec, x, y, pl = FIELDS['west' if old else label]
    radius = sky(ra,dec).separation(sky(d.ra,d.dec)).arcmin
    motion = np.hypot(d.pmra-x, d.pmdec-y)
    corrected = d.parallax - d.get('tentative_parallax_bias', -.02)
    base = (d.ruwe<1.4) & (abs(corrected-pl)<np.hypot(.06,2*d.parallax_error))
    for lo, hi in [(12,18.5),(18.5,19 if old else 20.5)]:
        mask = base & (d.phot_g_mean_mag>=lo) & (d.phot_g_mean_mag<hi)
        for r in [6,8,10]:
            inside = radius < r
            annulus = (radius>=r) & (radius<3*r)
            control = mask & (motion>=.30) & (motion<.55)
            for tol in [.10,.16,.25]:
                signal = mask & (motion<tol)
                a,b,c,e = [int(sum(k & zone)) for zone in (inside,annulus)
                           for k in (signal,control)]
                test = fisher_exact([[a,b],[c,e]],alternative='greater')
                yield dict(field=label, min_g=lo, max_g=hi, radius=r, tolerance=tol,
                           inside=a, ring=c, expected=c/8, control_inside=b, control_ring=e,
                           original=int(sum(signal & inside & d.source_id.isin(exclude))),
                           odds=test.statistic, local_p=test.pvalue)


if __name__ == '__main__':
    ids, old_ids = audit()
    data = save([row for label in [*FIELDS,'dr3']
                 for row in evaluate(label, old_ids if label=='dr3' else ids)], 'controls')
    print(data[(data.radius==8)&(data.tolerance==.16)].round(5).to_string(index=False))
