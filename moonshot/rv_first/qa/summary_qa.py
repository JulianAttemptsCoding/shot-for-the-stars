"""Numbers for the verdict. usage: python summary_qa.py <dir with sample.csv, res_targets_PDC.csv, res_targets_SAP.csv, res_controls_*.csv>"""
import sys, os, numpy as np, pandas as pd
from scipy.stats import beta
D = sys.argv[1]; H = os.path.dirname(os.path.abspath(__file__)); rd = lambda f: pd.read_csv(f'{D}/{f}.csv')
G, T, C = rd('sample'), rd('res_targets_PDC'), rd('res_controls_PDC'); S = pd.read_csv(H + '/../transit_rate.csv'); I = S[S.dwarf & (S.n_sectors > 0) & (S.period < 2)].source_id
g = G[G.source_id.isin(I)].copy(); t = T[T.source_id.isin(I)]; print('draft sample', len(g), '| with a usable TESS-SPOC phase test', len(t), '| sens >= 30:', (t.sens >= 30).sum())
ci = lambda k, n: f'{k}/{n} = {k/n:.0%} [{beta.ppf(.025, k, n-k+1) if k else 0:.0%}, {beta.ppf(.975, k+1, n-k) if k < n else 1:.0%}]'
for l, k in (('all', t.sens > 0), ('sens>=30', t.sens >= 30)): q = t[k]; print(f'  {l}: locked {ci(q.locked.sum(), len(q))} | any signal at the Gaia period {ci(q.periodic.sum(), len(q))} | excluded at every inclination {ci(q.false.sum(), len(q))}')
for l, k in (('P 0.5-1', t.period < 1), ('P 1-2', t.period >= 1), ('sig 10-12', t.significance < 12), ('sig 12-15', t.significance.between(12, 15)), ('sig 15-20', t.significance.between(15, 20)), ('sig > 20', t.significance > 20), ('R < 1.2', t.r1 < 1.2), ('R 1.2-1.6', t.r1 >= 1.2)): q = t[k & (t.sens >= 30)]; print(f'     sens>=30, {l:10s} N {len(q):3d} locked {q.locked.sum()} periodic {q.periodic.sum()} excluded {q.false.sum()}')
print('un-rescaled significance: with TESS test', t.sig0.quantile([.25, .5, .75]).round(1).tolist(), '| the other', len(g) - len(t), g[~g.source_id.isin(t.source_id)].sig0.quantile([.25, .5, .75]).round(1).tolist())
b = [0, 6, 10, 15, 20, 1e9]; print('\nby un-rescaled significance (13-80 M_J | 80-150 M_J, sens >= 15):')
c = C[(C.period < 2) & C.m2sini.between(80, 150)]; est = 0; lo = 0; hi = 0
for x, y in zip(b[:-1], b[1:]):
    q, r = t[t.sig0.between(x, y, inclusive='left') & (t.sens >= 15)], c[c.sig0.between(x, y, inclusive='left') & (c.sens >= 15)]; n = g.sig0.between(x, y, inclusive='left').sum(); f = q.periodic.mean(); est += n * f; lo += n * beta.ppf(.16, q.periodic.sum() + 1e-9, len(q) - q.periodic.sum() + 1); hi += n * beta.ppf(.84, q.periodic.sum() + 1, len(q) - q.periodic.sum() + 1e-9)
    print(f'  {x}-{y:g}: N {len(q)} locked {q.locked.sum()} periodic {q.periodic.sum()} excluded {q.false.sum()} | N {len(r)} locked {r.locked.sum()} periodic {r.periodic.sum()} excluded {r.false.sum()} | orbits in the 537: {n}')
print(f'scaled to all 537 by these bins: about {est:.0f} orbits at real photometric periods ({est/len(g):.0%}); bins summed at their 1-sigma limits {lo:.0f}-{hi:.0f}')
for n, a in (('targets', T), ('controls', C)):
    s = rd(f'res_{n}_SAP').merge(a, on='source_id', suffixes=('_s', '')); s = s[s.locked & s.locked_s & (s.period < 2)]; print(f'PDCSAP/SAP amplitude, locked {n}: median {(s.amp/s.amp_s).median():.3f}, 16-84% {(s.amp/s.amp_s).quantile(.16):.2f}-{(s.amp/s.amp_s).quantile(.84):.2f} (N {len(s)})')
rng = np.random.default_rng(1); z = C[(C.period < 2) & (C.m2sini > 300)]; a = z[z.signal].dang; print(f'scrambled phases: locked fraction of signals would be 25%; controls {z.locked.sum()}/{z.signal.sum()}, targets {t.locked.sum()}/{t.signal.sum()}')
q = g[(g.sig0 > 15)]; print('fit quality of the 537: median chi2r', g.chi2r.median().round(2), '| chi2r < 0.3:', f'{(g.chi2r < .3).mean():.0%}', '| sig0 < 10:', f'{(g.sig0 < 10).mean():.0%}', '| > 300 M_J control (P 0.5-2):', *(lambda x: (f'{(x.chi2r < .3).mean():.1%}', f'{(x.sig0 < 10).mean():.1%}', x.chi2r.median().round(2)))(G[(G.significance > 10) & G.period.between(.5, 2) & (G.m2sini > 300)]))
f = np.sort(1 / g.period.values); h, e = np.histogram(f, np.arange(.5, 2.0001, .05)); print('frequency histogram 0.5-2 /d, 0.05 bins:', h.tolist())

# independent check of the un-rescaled significance: K error expected from the epoch errors alone, sigma_K ~ median RV error * sqrt(2 / n)
A = G[(G.significance > 10) & G.period.between(.5, 2) & G.rv_mean_of_errors_robust.gt(0)]; bd, st = g[g.rv_mean_of_errors_robust.gt(0)], A[A.m2sini > 300]
for l, q in (('13-80 (537)', bd), ('> 300 M_J', st)):
    e = q.rv_mean_of_errors_robust * np.sqrt(2 / q.n); e0 = q.K / q.sig0; print(f'{l}: catalogue K error / epoch expectation {(q.eK / e).median():.2f}; after undoing the rescaling {(e0 / e).median():.2f} | Gaia RV chi2 p-value > 0.01 (velocities consistent with constant): {(q.rv_chisq_pvalue > .01).mean():.0%} of {q.rv_chisq_pvalue.notna().sum()} | n <= 20: {(q.n <= 20).mean():.0%} | e < 0.1: {(q.eccentricity < .1).mean():.0%}, median e {q.eccentricity.median():.2f}')
print('median e at matched un-rescaled significance, 13-80 vs > 150 M_J:', *(f"{a}-{b}: {g[g.sig0.between(a, b)].eccentricity.median():.2f} ({g.sig0.between(a, b).sum()}) vs {A[(A.m2sini > 150) & A.sig0.between(a, b)].eccentricity.median():.2f} ({((A.m2sini > 150) & A.sig0.between(a, b)).sum()})" for a, b in ((6, 10), (10, 15), (15, 25))), sep='  ')
u = t[t.sig0 > 10]
for l, k in (('n > 20 and e < 0.2', (u.n > 20) & (u.eccentricity < .2)), ('n <= 20 or e >= 0.2', (u.n <= 20) | (u.eccentricity >= .2))): x = u[k]; y = x[x.sens >= 15]; print(f'sig0 > 10, {l}: tested {len(x)}, periodic {x.periodic.sum()}, locked {x.locked.sum()}, excluded {x.false.sum()} | sens >= 15: {y.periodic.sum()} periodic of {len(y)}')
from scipy.stats import binom
print(f'chance of >= {t.locked.sum()} locked among {t.signal.sum()} signals at random phases (p = 1/4): {binom.sf(t.locked.sum() - 1, t.signal.sum(), .25):.1e}')
w = (g.sig0 > 10) & (g.n > 20) & (g.eccentricity < .2); print('orbits in the 537 with sig0 > 10, n > 20, e < 0.2:', w.sum())
