"""Daniel (Zenodo 25245690) per-star phase results, reproduced from his table and split by stellar radius, period and significance; then the same for our dwarfs.
His rules: phase error < 0.08 cycles, a/R* > 1.2, no eclipsing system or TOI host, P/2 signal > 4 x noise, locked within 45 deg of 180 deg. usage: daniel_match.py <nov dir>"""
import sys, os, numpy as np, pandas as pd
N = sys.argv[1]; H = os.path.dirname(os.path.abspath(__file__)); a = pd.read_csv(N + '/25245690_sb1_tess_transit_search.csv'); b = pd.read_csv(N + '/25245690_sb1_tess_phase_curves_spoc.csv')
b = b.merge(a[['tic', 'source_id', 'visual_verdict']].drop_duplicates('tic'), on='tic', how='left'); nz = np.sqrt((b.s_a2 ** 2 + b.s_b2 ** 2) / 2); b['snr'] = np.hypot(b.a2, b.b2) / nz; b['sens'] = np.hypot(b.e_a2, b.e_b2) / nz
b['locked'] = (b.snr > 4) & (np.abs(np.degrees(np.arctan2(b.b2, b.a2)) % 360 - 180) < 45); b['signal'] = b.snr > 4
ok = (b.sig_phase < 0.08) & (b.a_over_rstar > 1.2) & (b.toi_host != 'yes') & ~b.visual_verdict.fillna('').str.contains('eclipse'); d = b[ok]; print('all physical', len(d), 'signals', d.signal.sum(), 'locked', d.locked.sum(), '(paper: 591, 217, 189)')
def row(l, q): print(f'{l:44s} N {len(q):3d} signal {q.signal.sum():3d} locked {q.locked.sum():3d} ({q.locked.mean():.2f})')
s = d[d.sens >= 30]; row('sens >= 30 (paper: 182, 126, 120)', s)
for lo, hi in ((0, 1.6), (1.6, 2.5), (2.5, 99)): row(f'  sens >= 30, R {lo}-{hi}', s[s.rstar.fillna(1).between(lo, hi, inclusive='left')]); row(f'  sens >= 30, R {lo}-{hi}, P < 2 d', s[s.rstar.fillna(1).between(lo, hi, inclusive='left') & (s.period < 2)])
S = pd.read_csv(H + '/../transit_rate.csv'); D = S[S.dwarf & (S.n_sectors > 0) & (S.period < 2)][['source_id', 'radius_flame']]; m = b.merge(D, on='source_id'); print('our 537 in his search table', D.source_id.isin(a.source_id).sum(), '| in his phase table', len(m), '| phase error < 0.08', (m.sig_phase < .08).sum())
m = m[m.sig_phase < 0.08]
for t in (10, 20, 30):
    q = m[m.sens >= t]; row(f'our dwarfs, sens >= {t}', q)
    for l, k in (('P < 1', q.period < 1), ('P 1-2', q.period >= 1), ('sig 15-20', q.significance < 20), ('sig > 20', q.significance >= 20), ('R < 1.2', q.radius_flame < 1.2), ('R 1.2-1.6', q.radius_flame >= 1.2)): row(f'     {l}', q[k])
m[['source_id', 'tic', 'period', 'significance', 'radius_flame', 'sig_phase', 'sens', 'snr', 'a2', 'b2', 'locked']].round(3).to_csv(H + '/daniel_match.csv', index=False)
