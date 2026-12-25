"""Bound resolved pairs of Gaia DR4 (nss_resolved_pair) with a bright primary (G < 10.5) at 0.4-4 arcsec.
The archive stops anonymous jobs after 60 s, so the work is cut into magnitude slices, and the companion
rows are fetched by an uploaded ID list. Every slice is checked against COUNT(*) (an earlier one-piece
download came back with exactly 50,000 rows, i.e. cut by the server, and was thrown away)."""
import sys, os, io, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from astropy.table import Table
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tap import run
OUT = sys.argv[1]; D = OUT + '.parts'; os.makedirs(D, exist_ok=True)
S = lambda g, k: ', '.join(f'{g}.{c} AS {n}{k}' for c, n in [('ra','ra'),('dec','dec'),('phot_g_mean_mag','g'),('bp_rp','c'),('parallax','plx'),
    ('parallax_error','e_plx'),('pmra','pmra'),('pmdec','pmde'),('pmra_error','e_pmra'),('pmdec_error','e_pmde'),('ruwe','ruwe'),
    ('ipd_frac_multi_peak','mp'),('astrometric_params','ap'),('visibility_periods_used','vp'),('teff','teff'),('radial_velocity','rv')])
COL = """p.source_id AS id1, p.source_id_secondary AS id2, p.solution_type, p.separation, p.position_angle, p.separation_au, p.parallax AS plx,
p.parallax_error AS e_plx, p.pmra_diff, p.pmdec_diff, p.pmra_diff_error, p.pmdec_diff_error, p.total_mass_from_separation_au AS mtot_rel,
p.gof_with_astrometric_jitter AS gof, g1.ref_epoch AS ep, g1.b AS glat, """ + S('g1', '1')
FR = """FROM gaiadr4.gaia_source AS g1 JOIN gaiadr4.nss_resolved_pair AS p ON g1.source_id = p.source_id
WHERE g1.phot_g_mean_mag >= {a} AND g1.phot_g_mean_mag < {b} AND p.separation BETWEEN 400 AND 4000"""
q = lambda s: pd.read_csv(io.StringIO(run(s)))
def piece(ab, depth=0):
    a, b = ab; f = f'{D}/{a:.4f}_{b:.4f}.csv'
    if os.path.exists(f): return [f]
    try:
        d = q('SELECT ' + COL + ' ' + FR.format(a=a, b=b)); n = int(q('SELECT COUNT(*) AS n ' + FR.format(a=a, b=b)).n[0])
        print(f'G {a:.3f}-{b:.3f}: COUNT(*) {n}, rows received {len(d)}', flush=True)
        if len(d) == n: d.to_csv(f, index=False); return [f]
    except Exception as e: print(f'G {a:.3f}-{b:.3f}: {str(e)[:90]}', flush=True)
    if depth > 3: raise SystemExit(f'slice {a}-{b} failed')
    m = (a + b) / 2; return piece((a, m), depth + 1) + piece((m, b), depth + 1)
E = [0, 8, 8.8, 9.3, 9.65, 9.95, 10.15, 10.35, 10.5]
with ThreadPoolExecutor(3) as ex: fs = sum(ex.map(piece, list(zip(E[:-1], E[1:]))), [])
d = pd.concat([pd.read_csv(f) for f in fs], ignore_index=True); print('pairs', len(d), flush=True)
ids = sorted(set(d.id2)); ch = [ids[i:i + 6000] for i in range(0, len(ids), 6000)]
def sec(k):
    f = f'{D}/sec_{k}.csv'
    if not os.path.exists(f):
        v = f'{D}/up_{k}.vot'; Table({'sid': ch[k]}).write(v, format='votable', overwrite=True)
        pd.read_csv(io.StringIO(run('SELECT u.sid AS id2, ' + S('g', '2') + ' FROM TAP_UPLOAD.u AS u JOIN gaiadr4.gaia_source AS g ON g.source_id = u.sid', upload=('u', v)))).to_csv(f, index=False)
    return pd.read_csv(f)
with ThreadPoolExecutor(3) as ex: s = pd.concat(ex.map(sec, range(len(ch))), ignore_index=True)
print('companion rows', len(s), 'of', len(ids))
d = d.merge(s, on='id2', how='left'); d.to_csv(OUT, index=False)
print('total', len(d), 'unique', d.drop_duplicates(['id1', 'id2']).shape[0], 'companion missing', d.g2.isna().sum(), '->', OUT)
