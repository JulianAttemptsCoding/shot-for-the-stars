"""Star-level result of the ellipsoidal phase test (input: ellip.py output). Groups whose predicted phase is uncertain by > 0.08 cycles (Gaia
timing errors x 1.5) are dropped; the rest are averaged with weights 1/noise^2 (noise = larger of the wrong-period scatter and the formal error).
A_max = largest amplitude the orbit allows (M2 = m2 sin i, i = 90 deg); A_min = smallest one for a companion no heavier than the star (M2 = M1).
signal: amplitude > 4 noise. locked: signal within 45 deg of the predicted angle (chance 25%).
real:   locked, and amplitude at most 1.5 A_max.   periodic: any signal > 4 noise at P/2 or > 5 noise at P (starspots of a synchronised star also give this).
false:  not periodic, and even 0.7 A_min at the predicted phase (phase error marginalised) is excluded by delta chi2 > 9.
usage: python phase_result.py sample.csv ellip.csv out.csv [SAP|PDC]"""
import sys, os, numpy as np, pandas as pd
H = os.path.dirname(os.path.abspath(__file__)); C = pd.read_csv(H + '/claret2017_tess.csv')
def table(sample, ell, flux='PDC', smax=0.08):
    G = pd.read_csv(sample) if isinstance(sample, str) else sample
    E = pd.read_csv(ell) if isinstance(ell, str) else ell
    E = E[E.flux == flux].merge(G[['source_id', 'period', 'period_error', 'stc']], on='source_id'); E['sph'] = 1.5 * np.hypot(E.stc, E.Ncyc * E.period_error) / E.period; E['n2'] = np.maximum(E.s2, E.e2)
    k = E[E.sph < smax].copy(); k['w'] = 1 / k.n2 ** 2
    for c in ('a2', 'b2', 'a1', 'b1', 'sph'): k['_' + c] = k[c] * k.w
    s = k.groupby('source_id').agg(w=('w', 'sum'), ng=('w', 'size'), nsec=('nsec', 'sum'), crowd=('crowd', 'median'), tmag=('tmag', 'first'), rms=('rms', 'median'), n1=('s1', lambda x: np.sqrt(1 / (1 / x ** 2).sum())), **{c: ('_' + c, 'sum') for c in ('a2', 'b2', 'a1', 'b1', 'sph')})
    for c in ('a2', 'b2', 'a1', 'b1', 'sph'): s[c] /= s.w
    s['n2'] = s.w ** -0.5; s = s.drop(columns='w').reset_index().merge(G, on='source_id'); s['alpha'] = np.interp(s.teff.fillna(5800), C.Teff, C.alpha)
    f = 1.0361e-7 * s.K ** 3 * s.period; M1 = s.m1
    def amp(M2):                                         # amplitude (ppm) and sin i for a true companion mass M2, circular orbit
        si = np.cbrt(f * (M1 + M2) ** 2) / M2; a = 4.2083 * np.cbrt((M1 + M2) * s.period ** 2); return 1e6 * s.alpha * (M2 / M1) * (s.r1 / a) ** 3 * np.minimum(si, 1) ** 2, si
    m = np.cbrt(f * M1 ** 2)
    for _ in range(40): m = np.cbrt(f * (M1 + m) ** 2)
    s['Amax'] = amp(m)[0]; s['Amin'], s['simin'] = amp(M1); s['Ahalf'] = amp(0.5 * M1)[0]
    s['amp'] = np.hypot(s.a2, s.b2); s['snr'] = s.amp / s.n2; s['ang'] = np.degrees(np.arctan2(s.b2, s.a2)) % 360; s['dang'] = np.abs(s.ang - 180); s['sens'] = s.Amax / s.n2
    s['signal'] = s.snr > 4; s['locked'] = s.signal & (s.dang < 45); s['ratio'] = np.where(s.locked, s.amp / s.Amax, np.nan)
    th = np.linspace(-3, 3, 121); best = np.full(len(s), np.inf)                    # smallest chi2 of any allowed real signal A >= 0.7 Amin
    for z in th:
        q = 4 * np.pi * z * s.sph; ux, uy = -np.cos(q), -np.sin(q); A = np.clip(s.a2 * ux + s.b2 * uy, 0.7 * s.Amin, 1.5 * s.Amax); best = np.minimum(best, ((s.a2 - A * ux) ** 2 + (s.b2 - A * uy) ** 2) / s.n2 ** 2 + z * z)
    s['chi2_real'] = best; s['chi2_none'] = s.snr ** 2; s['real'] = s.locked & (s.amp < 1.5 * s.Amax); s['snr1'] = np.hypot(s.a1, s.b1) / s.n1; s['periodic'] = s.signal | (s.snr1 > 5); s['false'] = ~s.real & ~s.periodic & (best > 9); return s
def frac(k, n):                                          # chance-corrected locked fraction and Wilson 95% interval of the raw one
    from scipy.stats import beta; return k / max(n, 1), beta.ppf(.025, k, n - k + 1) if k else 0.0, beta.ppf(.975, k + 1, n - k) if k < n else 1.0
if __name__ == '__main__':
    fl = sys.argv[4] if len(sys.argv) > 4 else 'PDC'; s = table(sys.argv[1], sys.argv[2], fl); s.to_csv(sys.argv[3], index=False)
    def show(lab, q):
        a, b = int(q.signal.sum()), int(q.locked.sum()); conf = max(0, b - (a - b) / 3); lo, hi = frac(b, len(q))[1:]; print(f'{lab:26s} N {len(q):4d} | signal {a:3d} locked {b:3d} | locked/N {b/max(len(q),1):.2f} [{lo:.2f},{hi:.2f}] chance-corr {conf/max(len(q),1):.2f} | periodic {int(q.periodic.sum()):3d} | false {int(q.false.sum()):3d} ({q.false.mean():.2f}) | med ratio {q.ratio.median():.2f}')
    p = s[s.period < 2]
    for m, (lo, hi) in {'<13': (0, 13), '13-80': (13, 80), '80-150': (80, 150), '150-300': (150, 300), '>300': (300, 1e6)}.items():
        q = p[p.m2sini.between(lo, hi)]
        if len(q): show(f'P<2 {m} all', q); show(f'P<2 {m} sens>=30', q[q.sens >= 30])
    q = s[(s.period >= 2) & s.m2sini.between(13, 80)]
    if len(q): show('P 2-5 13-80 all', q); show('P 2-5 13-80 sens>=10', q[q.sens >= 10])
