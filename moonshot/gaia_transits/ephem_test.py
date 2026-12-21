"""Fixed-ephemeris test of each Gaia DR4 transit candidate with an empirical null.

For each light curve and each alias ratio r in RATIOS, fold at P = r * P_gaia over a narrow
period grid (+/- WIDTH fractional) and transit times within +/- 2 Gaia durations of the Gaia epoch
propagated to TESS. Statistic: maximum box SNR (depth / (sigma/sqrt(n_in))).
Null: the identical search centred at NNULL random phases at least 3 durations from the Gaia epoch
and from phase 0.5. p = (1 + #null >= obs) / (1 + NNULL). Red noise and look-elsewhere inside the
window are therefore included. Writes data/ephem.csv.
"""
import glob, os, sys, warnings
import numpy as np, pandas as pd
from wotan import flatten
warnings.filterwarnings('ignore')
RATIOS = [1, 2, 0.5, 3, 1 / 3]
WIDTH, NP, NT, NNULL = 4e-4, 41, 17, 200
rng = np.random.default_rng(42)


def rstd(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def bin10(t, f):
    k = np.floor((t - t[0]) / (10 / 1440)).astype(int)
    n = np.bincount(k); w = n > 0
    return np.bincount(k, t)[w] / n[w], np.bincount(k, f)[w] / n[w]


def search(t, f, sig, P0, T0, D, centers):
    """Max box SNR over period grid x T0 offsets for each centre (phase offset in days)."""
    best = np.full(len(centers), -np.inf)
    durs = [0.75 * D, D, 1.5 * D]
    dT = np.linspace(-2 * D, 2 * D, NT)
    for P in P0 * (1 + np.linspace(-WIDTH, WIDTH, NP)):
        ph = (t - T0) % P
        o = np.argsort(ph); ps = ph[o]; cs = np.r_[0, np.cumsum(f[o])]
        for dur in durs:
            c = (centers[:, None] + dT[None, :]) % P  # window centres
            lo, hi = c - dur / 2, c + dur / 2
            # handle wrap by evaluating on doubled phase axis
            ps2 = np.r_[ps, ps + P]; cs2 = np.r_[cs, cs[-1] + np.cumsum(f[o])]
            lo = np.where(lo < 0, lo + P, lo); hi = lo + dur
            i0 = np.searchsorted(ps2, lo); i1 = np.searchsorted(ps2, hi)
            n = i1 - i0
            s = cs2[i1] - cs2[i0]
            with np.errstate(invalid='ignore', divide='ignore'):
                snr = (n - s) / (sig * np.sqrt(n))  # sum(1 - f) / (sig sqrt n)
            snr[n < 3] = -np.inf
            best = np.maximum(best, snr.max(axis=1))
    return best


def main(only=None):
    g = pd.read_csv('data/xmatch.csv', dtype={'source_id': str}).set_index('source_id')
    roles = pd.read_csv('data/fetch_roles.csv', dtype={'source_id': str}).set_index('source_id').role
    done = set()
    if os.path.exists('data/ephem.csv') and not only:
        prev = pd.read_csv('data/ephem.csv', dtype={'source_id': str}); done = set(prev.source_id); rows = prev.to_dict('records')
    else:
        rows = []
    for fn in sorted(glob.glob('lc/*.npz')):
        sid = os.path.basename(fn)[:-4]
        if (only and sid not in only) or sid in done:
            continue
        d = np.load(fn, allow_pickle=True)
        if 'none' in d:
            continue
        t, f = d['time'], d['flux']
        ok = np.isfinite(t) & np.isfinite(f); t, f = t[ok], f[ok]
        o = np.argsort(t); t, f = t[o], f[o]
        c = g.loc[sid]; Pg, D = float(c.transit_period), float(c.transit_duration)
        T0 = float(c.transit_reference_time) - 1802.5
        D = max(D, 0.02)
        if len(t) < 200:
            continue
        try:
            flat = flatten(t, f, method='biweight', window_length=max(0.5, 3 * D), break_tolerance=0.5)
        except Exception:
            continue
        m = np.isfinite(flat); t, flat = t[m], flat[m]
        m = flat < 1 + 5 * rstd(flat); t, flat = bin10(t[m], flat[m])
        sig = rstd(flat)
        rec = dict(source_id=sid, role=roles.get(sid, '?'))
        for r in RATIOS:
            P = Pg * r
            if P < 0.2:
                continue
            obs = search(t, flat, sig, P, T0, D, np.array([0.0]))[0]
            offs = rng.uniform(0, P, NNULL * 3)
            ph = offs % P
            far = (np.minimum(ph, P - ph) > 3 * D) & (np.abs(ph - P / 2) > 3 * D)
            offs = offs[far][:NNULL]
            if len(offs) < 20:
                continue
            null = search(t, flat, sig, P, T0, D, offs)
            rec[f'snr_{r:.3f}'] = obs
            rec[f'p_{r:.3f}'] = (1 + np.sum(null >= obs)) / (1 + len(null))
            rec[f'nullmax_{r:.3f}'] = np.max(null)
        rows.append(rec)
        if len(rows) % 25 == 0 and not only:
            pd.DataFrame(rows).to_csv('data/ephem.csv', index=False)
        print(sid, {k: round(v, 3) for k, v in rec.items() if k.startswith('p_')}, flush=True)
    pd.DataFrame(rows).to_csv('data/ephem.csv' if not only else 'data/ephem_only.csv', index=False)


if __name__ == '__main__':
    main(set(sys.argv[1].split(',')) if len(sys.argv) > 1 else None)
