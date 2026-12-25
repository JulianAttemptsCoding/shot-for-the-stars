"""Does the un-rescaled significance also separate real from false orbits in Daniel's own phase measurements (Zenodo 25245690)?  Fetches gof and epoch numbers of his stars once.
usage: python daniel_sig0.py <nov dir> <cache.csv>"""
import sys, os, io, requests, numpy as np, pandas as pd
from scipy.stats import beta
N, F = sys.argv[1:3]; a = pd.read_csv(N + '/25245690_sb1_tess_transit_search.csv'); b = pd.read_csv(N + '/25245690_sb1_tess_phase_curves_spoc.csv').merge(a[['tic', 'source_id', 'visual_verdict']].drop_duplicates('tic'), on='tic', how='left')
if not os.path.exists(F):
    L = []; I = b.source_id.dropna().astype('int64').unique().tolist()
    import re, time; U = 'https://gea.esac.esa.int/tap-server/tap/async'                       # asynchronous: the synchronous queue is often full
    q = f"SELECT source_id, period, significance, gof, rv_n_good_obs_primary, eccentricity FROM {sys.argv[3]} WHERE solution_type LIKE '%SB1%' AND source_id IN ({','.join(map(str, I))})"
    r = requests.post(U, data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', PHASE='RUN', QUERY=q), timeout=100, allow_redirects=False); J = r.headers.get('Location', ''); assert J, (r.status_code, r.text[:200])
    for _ in range(40):
        ph = requests.get(J + '/phase', timeout=60).text.strip()
        if ph in ('COMPLETED', 'ERROR', 'ABORTED'): break
        time.sleep(3)
    assert ph == 'COMPLETED', ph; pd.read_csv(io.StringIO(requests.get(J + '/results/result', timeout=100).text)).to_csv(F, index=False)
g = pd.read_csv(F).rename(columns={'rv_n_good_obs_primary': 'n'}); m = b.merge(g, on='source_id', suffixes=('', '_g')); m = m[abs(m.period_g / m.period - 1) < .01]; x = 2 / (9 * (m.n - 6)); m['chi2r'] = np.clip(m.gof * np.sqrt(x) + 1 - x, 0.02, None) ** 3; m['sig0'] = m.significance * np.sqrt(m.chi2r)
nz = np.sqrt((m.s_a2 ** 2 + m.s_b2 ** 2) / 2); m['snr'] = np.hypot(m.a2, m.b2) / nz; m['sens'] = np.hypot(m.e_a2, m.e_b2) / nz; m['locked'] = (m.snr > 4) & (np.abs(np.degrees(np.arctan2(m.b2, m.a2)) % 360 - 180) < 45)
m = m[(m.sig_phase < .08) & (m.a_over_rstar > 1.2) & (m.toi_host != 'yes') & ~m.visual_verdict.fillna('').str.contains('eclipse') & (m.sens >= 30)]; print('his stars with sens >= 30 and Gaia fit data:', len(m), '| median catalogue significance', m.significance.median().round(1), '| un-rescaled', m.sig0.median().round(1), '| chi2_red', m.chi2r.median().round(2))
def row(l, q): k, n = int(q.locked.sum()), len(q); print(f'  {l:34s} {k:3d}/{n:3d} = {k/max(n,1):.2f} [{beta.ppf(.025, k, n-k+1) if k else 0:.2f}, {beta.ppf(.975, k+1, n-k) if k < n else 1:.2f}]')
for lo, hi in ((0, 10), (10, 15), (15, 20), (20, 30), (30, 1e9)): row(f'un-rescaled {lo}-{hi:g}', m[m.sig0.between(lo, hi, inclusive='left')])
for lo, hi in ((15, 20), (20, 1e9)):
    q = m[m.significance.between(lo, hi, inclusive='left')]; row(f'catalogue {lo}-{hi:g}, un-rescaled < 15', q[q.sig0 < 15]); row(f'catalogue {lo}-{hi:g}, un-rescaled >= 15', q[q.sig0 >= 15])
r = m.rstar.fillna(1); row('R < 1.6, un-rescaled < 15', m[(r < 1.6) & (m.sig0 < 15)]); row('R < 1.6, un-rescaled >= 15', m[(r < 1.6) & (m.sig0 >= 15)]); row('R >= 1.6, un-rescaled < 15', m[(r >= 1.6) & (m.sig0 < 15)]); row('R >= 1.6, un-rescaled >= 15', m[(r >= 1.6) & (m.sig0 >= 15)])
m[['source_id', 'tic', 'period', 'significance', 'gof', 'n', 'chi2r', 'sig0', 'rstar', 'sens', 'snr', 'locked']].round(3).to_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'daniel_sig0.csv'), index=False)
