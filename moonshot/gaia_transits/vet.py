"""Contamination and history checks for transit leads.

Usage: python vet.py <source_id>[,...] [--period P] (P defaults to the Gaia period)
Per lead:
 * Gaia DR4 neighbours within 120": separation, G, flux ratio, and the minimum eclipse depth a
   neighbour would need to mimic the observed depth (depth / flux share); > 1 means impossible.
 * Gaia DR4 eclipsing binaries within 120" whose period matches P (or 2P, P/2) to 0.5%.
 * VSX objects within 120".
 * SPOC TCE/DV products for the TIC (MAST), which imply earlier pipeline vetting.
Writes data/vet_<source_id>.json and prints a summary.
"""
import argparse, json, warnings
import numpy as np, pandas as pd, requests
warnings.filterwarnings('ignore')
TAP = 'https://gea.esac.esa.int/tap-server/tap/sync'


def adql(q):
    r = requests.get(TAP, params=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q), timeout=120)
    from io import StringIO
    return pd.read_csv(StringIO(r.text))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('ids'); ap.add_argument('--period', type=float); ap.add_argument('--depth', type=float)
    a = ap.parse_args()
    g = pd.read_csv('data/xmatch.csv', dtype={'source_id': str}).set_index('source_id')
    for sid in a.ids.split(','):
        c = g.loc[sid]; P = a.period or float(c.transit_period)
        depth = a.depth or (1 - 10 ** (-0.4 * float(c.transit_depth) / 1000))
        out = dict(source_id=sid, P=P, depth=depth)
        nb = adql(f"SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, ruwe, DISTANCE(POINT({c.ra},{c.dec}), POINT(ra,dec))*3600 AS sep "
                  f"FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec), CIRCLE({c.ra},{c.dec},{120/3600})) ORDER BY sep")
        nb['source_id'] = nb.source_id.astype(str)
        tgt = nb[nb.source_id == sid]
        Gt = float(tgt.phot_g_mean_mag.iloc[0]) if len(tgt) else float(c.phot_g_mean_mag)
        nb['flux_ratio'] = 10 ** (-0.4 * (nb.phot_g_mean_mag - Gt))
        # flux share inside a ~1.5-pixel (31") aperture, crude: neighbours within 42" counted
        inap = nb[(nb.sep < 42)]
        tot = inap.flux_ratio.sum()
        nb['needed_depth'] = depth * tot / nb.flux_ratio
        out['dilution_total_flux_rel_target'] = tot
        out['neighbours'] = nb[(nb.source_id != sid) & (nb.needed_depth < 1)][['source_id', 'sep', 'phot_g_mean_mag', 'flux_ratio', 'needed_depth']].round(4).to_dict('records')
        eb = adql(f"SELECT e.source_id, 1/e.frequency AS period, e.derived_primary_ecl_depth, e.g_median, e.model_type, "
                  f"DISTANCE(POINT({c.ra},{c.dec}), POINT(s.ra,s.dec))*3600 AS sep FROM gaiadr4.vari_eclipsing_binary AS e "
                  f"JOIN gaiadr4.gaia_source AS s USING(source_id) WHERE 1=CONTAINS(POINT(s.ra,s.dec), CIRCLE({c.ra},{c.dec},{120/3600}))")
        if len(eb):
            eb['source_id'] = eb.source_id.astype(str)
            eb['ratio'] = eb.period / P
            eb['match'] = eb.ratio.apply(lambda x: any(abs(x - k) < 0.005 * k for k in (0.5, 1, 2)))
        out['gaia_ebs'] = eb.round(5).to_dict('records')
        v = requests.get(f'https://vsx.aavso.org/index.php?view=api.list&ra={c.ra}&dec={c.dec}&radius={120/3600}&format=json', timeout=60).json()
        out['vsx'] = [(o['Name'], o.get('VariabilityType'), o.get('Period'), o.get('RA2000'), o.get('Declination2000'))
                      for o in (v.get('VSXObjects') or {}).get('VSXObject', [])]
        try:
            from astroquery.mast import Catalogs, Observations
            tic = Catalogs.query_region(f'{c.ra} {c.dec}', radius=0.0008, catalog='TIC').to_pandas()
            ticid = str(tic.sort_values('dstArcSec').ID.iloc[0])
            out['tic'] = ticid
            o = Observations.query_criteria(target_name=ticid, obs_collection='TESS')
            out['spoc_2min_obs'] = len(o)
            if len(o):
                p = Observations.get_product_list(o)
                out['spoc_dv_reports'] = int(sum(str(x).endswith('_dvr.xml') for x in p['productFilename']))
            else:
                out['spoc_dv_reports'] = 0
        except Exception as e:
            out['mast_error'] = str(e)[:100]
        json.dump(out, open(f'data/vet_{sid}.json', 'w'), indent=1, default=str)
        print(f"== {sid} TIC {out.get('tic')} P={P:.5f} depth={depth*1e3:.2f} ppt | SPOC 2-min obs {out.get('spoc_2min_obs')} DV {out.get('spoc_dv_reports')}")
        print('   neighbours able to mimic (needed depth<1):', [(n['source_id'], round(n['sep'], 1), round(n['phot_g_mean_mag'], 2), round(n['needed_depth'], 3)) for n in out['neighbours']][:8])
        print('   Gaia EBs within 120":', [(e['source_id'], round(e['sep'], 1), round(e['period'], 5), e['match']) for e in out['gaia_ebs']])
        print('   VSX within 120":', out['vsx'][:6])


if __name__ == '__main__':
    main()
