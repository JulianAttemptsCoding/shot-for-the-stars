"""Parse tess_confirm.py logs (rvf_out*.log) into tess_check_results.csv and flag dips at the predicted conjunction."""
import re, glob, pandas as pd
rows = []
for f in sorted(glob.glob('../../.moonshot-local/rvf_out*.log')):
    for l in open(f, encoding='utf-8', errors='ignore'):
        m = re.search(r'^(\d+): G ([\d.]+) P ([\d.]+) m2 (\d+) \| TESS N (\d+) rms (\d+) ppm \| max dip within \+-0.05 of prediction (-?\d+) ppm; deepest 0.02-wide box anywhere (-?\d+) ppm at phase ([+-][\d.]+) \| blind BLS P ([\d.]+) d depth (-?\d+)', l)
        if m: rows.append(m.groups())
d = pd.DataFrame(rows, columns=['sid', 'G', 'P', 'm2', 'N', 'rms', 'pred', 'best', 'ph', 'blsP', 'blsd']).apply(pd.to_numeric).drop_duplicates('sid')
d['sig'] = d.rms / (d.N * 0.02) ** 0.5; d['z_pred'] = d.pred / d.sig; d['z_best'] = d.best / d.sig
r = d.blsP / d.P; d['bls_match'] = (((r - r.round()).abs() < 0.01) & r.round().isin([1, 2])) | (((1 / r - (1 / r).round()).abs() < 0.01) & (1 / r).round().isin([2]))
d.to_csv('tess_check_results.csv', index=False)
print('analysed', len(d), '| z_pred median/90%/max', d.z_pred.quantile([.5, .9]).round(2).tolist(), round(d.z_pred.max(), 2), '| z_best 90%', round(d.z_best.quantile(.9), 2))
pd.set_option('display.width', 220)
print(d[(d.z_pred > 4) | d.bls_match | (d.z_best > 6)].sort_values('z_pred', ascending=False)[['sid', 'G', 'P', 'm2', 'N', 'rms', 'pred', 'z_pred', 'best', 'ph', 'z_best', 'blsP', 'blsd', 'bls_match']].round(2).to_string(index=False))
