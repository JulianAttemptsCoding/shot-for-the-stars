"""Expected list records per core-hour for centres N = m*P#/d, from the listed merits.
Model: x is a candidate if gcd(x, P#/d) = 1 and N+x avoids the primes in d; a candidate is prime with
probability prod_{p<=P} p/(p-1) / ln N; the two sides are independent. usage: rate_model.py allgaps.sql"""
import sys, math, time, collections, numpy as np, gmpy2
from scipy.signal import fftconvolve
sys.path.insert(0, __file__.replace('\\', '/').rsplit('/', 1)[0])
from gaplist import load
G = load(sys.argv[1]); GMAX = 700000
listed = np.full(GMAX + 1, 0.0)
for g, r in G.items():
    if g <= GMAX: listed[g] = r['merit']
print('entries', len(G), 'largest gap', max(G))
edges = [2, 1500, 2500, 4000, 6000, 8000, 10000, 15000, 20000, 30000, 50000, 80000, 100000, 130000, 150000, 175000, 200000, 250000, 318000, 350000, 400000, 500000, 700000]
print('range            missing/even   merit p1   p10   p50   p90 | median digits | commonest holders')
for a, b in zip(edges, edges[1:]):
    e = np.arange(a + a % 2, b, 2); l = listed[e]; h = l[l > 0]
    who = collections.Counter(G[g]['who'] for g in e.tolist() if g in G).most_common(3)
    q = np.percentile(h, [1, 10, 50, 90]) if len(h) else [0] * 4
    print(f'{a:6d}-{b:6d} {int((l==0).sum()):7d}/{len(e):6d}   ' + ' '.join(f'{v:5.1f}' for v in q), '|', int(np.median([G[g]["digits"] for g in e.tolist() if g in G] or [0])), '|', who)
bits = [400, 700, 1000, 1500, 2200, 3300, 5000, 8000, 12000, 18000]; T = []
rs = gmpy2.random_state(1)
for b in bits:
    n = gmpy2.mpz_urandomb(rs, b) | 1 | (gmpy2.mpz(1) << (b - 1)); k = 0; t = time.perf_counter()
    while time.perf_counter() - t < 0.25: gmpy2.powmod(2, n - 1, n); k += 1
    T.append((time.perf_counter() - t) / k)
print('PRP ms', {b: round(1e3 * t, 4) for b, t in zip(bits, T)})
tim = lambda L: math.exp(np.interp(math.log(L / math.log(2)), np.log(bits), np.log(T)))
pr = [p for p in range(2, 9000) if all(p % q for q in range(2, int(p ** .5) + 1))]
rows = []
for P in [61, 73, 83, 97, 109, 127, 149, 173, 199, 229, 269, 317, 367, 433, 503, 593, 701, 821, 967, 1151, 1409, 1709, 2089, 2503, 3001, 3607, 4327, 5189, 6221, 7477]:
    ps = [p for p in pr if p <= P]; th = sum(map(math.log, ps)); mert = math.prod(p / (p - 1) for p in ps)
    for d in (6, 30, 210, 2310, 30030):
        dq = [p for p in (2, 3, 5, 7, 11, 13) if d % p == 0]
        L = th - math.log(d) + math.log(1e6)          # m about a million
        X = int(min(45 * L, GMAX / 2)); w = np.ones(X + 1); x = np.arange(X + 1); w[0] = 0
        for p in ps:
            if p in dq: w[x % p != 0] *= 1 - 1 / (p - 1)
            else: w[::p] = 0
        p1 = min(mert / L, .9); lam = np.cumsum(np.log1p(-np.minimum(w * p1, .99)))
        f = -np.diff(np.concatenate([[1.0], np.exp(lam)]))           # P(first prime at x), one side
        g = np.arange(2 * X + 1); r = ((g / L > listed[:2 * X + 1] + 1e-4) & (g % 2 == 0)).astype(float); r[:1200] = 0
        R = np.maximum(fftconvolve(r, f[::-1], mode='full')[X:2 * X + 1], 0)    # P(record | one side = a)
        tests = L / (1.781 * math.log(1e8 if L < 1500 else 1e9)); o = np.argsort(-R)
        gain = np.cumsum((f * R)[o]); frac = np.cumsum(f[o]); rate = gain / (tests * tim(L) * (1 + frac)) * 3600
        i = int(np.argmax(rate)); c = fftconvolve(f, f)[:2 * X + 1] * r; cs = np.cumsum(c)
        if cs[-1] <= 0: continue
        lo, md, hi = np.searchsorted(cs, np.array([.1, .5, .9]) * cs[-1])
        new = (c * (listed[:2 * X + 1] == 0)).sum() / c.sum()
        rows.append((rate[i], P, d, L / 2.302585, L, lo, md, hi, md / L, new, frac[i], tests, tim(L) * 1e3))
rows.sort(reverse=True)
print('records/core-h    P     d digits | record gaps 10/50/90% merit | share unlisted | 2nd side | tests/side ms')
best = {}
for r in rows:
    if best.setdefault(r[1], 0) < 1:
        best[r[1]] += 1
        print(f'{r[0]:12.4g} {r[1]:6d} {r[2]:6d} {r[3]:6.0f} | {r[5]:6d} {r[6]:6d} {r[7]:6d} {r[8]:5.1f} | {r[9]:.2f} | {r[10]:.4f} | {r[11]:5.0f} {r[12]:.3f}')
