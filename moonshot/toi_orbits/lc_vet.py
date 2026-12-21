"""TESS light-curve vetting of brown-dwarf-mass TOIs: odd/even depths and a secondary-eclipse search.

For each TOI: download SPOC / TESS-SPOC / QLP light curves (lightkurve), detrend with a wotan biweight
(window = 3 x duration), fold on the TOI ephemeris, and measure
  depth_odd, depth_even  (mean in-transit deficit, inner 60% of the duration), and
  depth_sec              (same window at phase 0.5, circular orbit assumed).
A blended near-twin eclipsing binary shows unequal odd/even depths or a secondary comparable to the primary.
Usage: python lc_vet.py 7728.01 7584.01 ...   -> data/lc_vet.csv (appends/overwrites rows by TOI)
"""
import sys, os, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
import lightkurve as lk
from wotan import flatten

toi = pd.read_csv('../gaia_transits/data/toi.txt', sep='|', dtype=str)
num = lambda c: pd.to_numeric(toi[c], errors='coerce')
toi = pd.DataFrame(dict(toi=toi['TOI'], tic=toi['TIC ID'], P=num('Period (days)'), T0=num('Epoch (BJD)'),
                        dur=num('Duration (hours)') / 24, depth=num('Depth (ppm)'))).set_index('toi')
out = 'data/lc_vet.csv'
prev = pd.read_csv(out, dtype={'toi': str}) if os.path.exists(out) else pd.DataFrame()
rows = []
for t in sys.argv[1:]:
    r = toi.loc[t]
    try:
        sr = lk.search_lightcurve(f'TIC {r.tic}', author=['SPOC', 'TESS-SPOC', 'QLP'])
        if len(sr) == 0:
            rows.append(dict(toi=t, tic=r.tic, note='no light curves')); continue
        # one light curve per sector, preferring SPOC > TESS-SPOC > QLP
        tab = sr.table.to_pandas(); tab['rank'] = tab.author.map({'SPOC': 0, 'TESS-SPOC': 1, 'QLP': 2})
        keep = tab.sort_values('rank').drop_duplicates('mission').index[:12]
        lcs = sr[list(keep)].download_all(quality_bitmask='default')
        T, F = [], []
        for lc in lcs:
            col = 'pdcsap_flux' if 'pdcsap_flux' in lc.colnames and np.isfinite(lc['pdcsap_flux'].value).sum() > 100 else \
                  ('kspsap_flux' if 'kspsap_flux' in lc.colnames else 'flux')
            tt = lc.time.value + 2457000; ff = np.asarray(lc[col].value, float)
            m = np.isfinite(tt) & np.isfinite(ff); tt, ff = tt[m], ff[m] / np.nanmedian(ff[m])
            if len(tt) < 100: continue
            ff = flatten(tt, ff, method='biweight', window_length=max(3 * r.dur, 0.5))  # returns the detrended flux
            T.append(tt); F.append(ff)
        T = np.concatenate(T); F = np.concatenate(F); m = np.isfinite(F); T, F = T[m], F[m]
        # refine the ephemeris locally: the catalogue P, T0 can drift by a transit duration over several years
        from astropy.timeseries import BoxLeastSquares
        bls = BoxLeastSquares(T, F); Pg = r.P * (1 + np.linspace(-2e-3, 2e-3, 801))
        res = bls.power(Pg, [0.6 * r.dur, r.dur], objective='snr')
        i = np.argmax(res.power); P, T0 = res.period[i], res.transit_time[i]
        T0 = T0 + np.round((np.median(T) - T0) / P) * P
        n = np.round((T - T0) / P); ph = (T - T0) / P - n
        # per-event depths with a local baseline (robust to sector-to-sector normalisation and red noise)
        def events(offset):
            d = []
            for k in np.unique(np.round((T - T0) / P - offset)):
                tc = T0 + (k + offset) * P; x = T - tc
                inn = np.abs(x) < 0.3 * r.dur; loc = (np.abs(x) > 0.75 * r.dur) & (np.abs(x) < 2.0 * r.dur)
                if inn.sum() >= 3 and loc.sum() >= 6:
                    d.append((k, 1e6 * (np.median(F[loc]) - F[inn].mean())))
            return np.array(d).reshape(-1, 2)
        def wmean(d):  # robust: median of per-event depths, error from the MAD (1.2533 = efficiency of the median)
            if len(d) < 3: return np.nan, np.nan
            return np.median(d), 1.2533 * 1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(len(d))
        # choose between the catalogue ephemeris and the BLS refinement: keep the one with the more significant primary
        best = None
        for (PP, TT, lab) in [(r.P, r.T0 + np.round((np.median(T) - r.T0) / r.P) * r.P, 'catalogue'), (P, T0, 'bls')]:
            P, T0 = PP, TT; pe_ = events(0.0); dd, de_ = wmean(pe_[:, 1]) if len(pe_) else (np.nan, np.nan)
            snr = dd / de_ if np.isfinite(dd) and de_ > 0 else -np.inf
            if best is None or snr > best[0]: best = (snr, PP, TT, lab)
        _, P, T0, eph_src = best
        pe, se = events(0.0), events(0.5)
        dp, ep = wmean(pe[:, 1]); do, eo = wmean(pe[pe[:, 0] % 2 == 1, 1]); de, ee = wmean(pe[pe[:, 0] % 2 == 0, 1]); ds, es = wmean(se[:, 1])
        rows.append(dict(toi=t, tic=r.tic, n_sectors=len(lcs), n_events=len(pe), n_sec_events=len(se), authors=','.join(sorted(set(tab.loc[keep, 'author']))),
                         P_toi=r.P, P_lc=P, T0_lc=T0, ephem=eph_src, depth_toi=r.depth, depth=dp, depth_err=ep, depth_odd=do, err_odd=eo, depth_even=de, err_even=ee,
                         oe_sig=(do - de) / np.hypot(eo, ee), depth_sec=ds, depth_sec_mean=se[:, 1].mean() if len(se) else np.nan, err_sec=es, sec_sig=ds / es, note=''))
    except Exception as ex:
        rows.append(dict(toi=t, tic=r.tic, note=f'error: {type(ex).__name__}: {str(ex)[:80]}'))
    print({k: (round(v, 1) if isinstance(v, float) else v) for k, v in rows[-1].items()}, flush=True)
new = pd.DataFrame(rows)
out_df = pd.concat([prev[~prev.toi.isin(new.toi)] if len(prev) else prev, new])
out_df.to_csv(out, index=False)
