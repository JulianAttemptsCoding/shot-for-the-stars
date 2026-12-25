"""False-alarm check without new light-curve work: the third harmonic (3/P) was fitted together with the tidal harmonic (2/P) and has the same kind of noise estimate
(60 wrong periods), but a tidal signal puts little power there. Share of our stars with a "> 4 noise" detection at 3/P = upper limit on the false-alarm rate at 2/P.
Also: random phases. A signal unrelated to the Gaia orbit falls within 45 deg of the predicted phase in 1 case out of 4.  usage: null_h3.py sample.csv ellip_targets.csv res_targets_PDC.csv"""
import sys, os, numpy as np, pandas as pd
from scipy.stats import beta, binom
G = pd.read_csv(sys.argv[1], usecols=['source_id', 'period', 'period_error', 'stc']).drop_duplicates('source_id').set_index('source_id'); E = pd.read_csv(sys.argv[2]); T = pd.read_csv(sys.argv[3])
S = pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'transit_rate.csv')); I = S[S.dwarf & (S.n_sectors > 0) & (S.period < 2)].source_id; T = T[T.source_id.isin(I)]
e = E[(E.flux == 'PDC') & E.source_id.isin(T.source_id)].copy(); g = G.loc[e.source_id]; e['ph'] = 1.5 * np.hypot(g.stc.values, e.Ncyc.values * g.period_error.values) / g.period.values; e = e[e.ph < 0.08]
def comb(k):
    w = 1 / e[f's{k}'] ** 2; q = pd.DataFrame(dict(s=e.source_id, w=w, a=w * e[f'a{k}'], b=w * e[f'b{k}'])).groupby('s').sum(); return np.hypot(q.a / q.w, q.b / q.w) * np.sqrt(q.w)
z2, z3 = comb(2), comb(3); t = T.set_index('source_id').loc[z2.index]; print('stars', len(z2), '| check: same signals at 2/P as phase_result:', int((z2 > 4).sum()), 'vs', int(t.signal.sum()))
ci = lambda k, n: f'{k}/{n} = {k/n:.1%} [{beta.ppf(.025, k, n-k+1) if k else 0:.1%}, {beta.ppf(.975, k+1, n-k):.1%}]'
for l, m in (('all', t.signal | True), ('without a signal at 2/P', ~t.signal), ('sens >= 30', t.sens >= 30)): x = z3[m.values]; print(f'  3/P above 4 noise, {l}: {ci(int((x > 4).sum()), len(x))} | above 3 noise {ci(int((x > 3).sum()), len(x))}')
n, k = int(t.signal.sum()), int(t.locked.sum()); print(f'random phases: {n / 4:.0f} of {n} signals expected within 45 deg, observed {k} (binomial p = {binom.sf(k - 1, n, .25):.1e})')
