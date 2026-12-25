"""Own orbit posteriors for the six systems (or any epoch-RV file). usage: python rv_orbits.py <outdir> [system ...]
Three runs per system:
  free : period free (flat, +-1.5 %), conjunction time free over a full cycle -> says where the conjunctions are WITHOUT using the photometry
  phot : period with the Gaussian prior of the dip ephemeris (own fit, rv_ephem.csv), conjunction time still free over a full cycle
  lock : as phot, but the companion-behind conjunction must coincide with the dip (Gaussian prior, error = ephemeris error at the RV epoch)
Noise: Gaia radial_velocity_error with a free extra term (jitter) in quadrature; 'phot' is repeated with an outlier mixture ('mix').
Priors flat in gamma, K, e, w (via sqrt(e)cos w, sqrt(e)sin w), jitter (0-60 km/s)."""
import sys, json, os, numpy as np, pandas as pd, emcee
from rv_kepler import rv, other_conjunction, mass_function
from rv_data import SYS, load
def build(t, v, s, P0, Tref, ePz, mode):
    span = np.ptp(t); wid = 0.015 * P0
    def lnp(th):
        g, K, h, k, d, p, j = th[:, 0], th[:, 1], th[:, 2], th[:, 3], th[:, 4], th[:, 5], th[:, 6]; e = h ** 2 + k ** 2; w = np.arctan2(k, h)
        ok = (K > 0) & (K < 500) & (e < 0.95) & (np.abs(d) < 0.5) & (j >= 0) & (j < 60) & (np.abs(g) < 600); P = P0 + p; ok &= np.abs(p) < wid
        if mode in ('phot', 'mix', 'lock', 'circ'): pr = -0.5 * (p / ePz[0]) ** 2
        else: pr = np.zeros(len(th))
        if mode == 'lock': pr = pr - 0.5 * (d / max(ePz[1], 2e-4)) ** 2
        if mode == 'circ': ok &= e < 1e-3
        out = np.full(len(th), -np.inf); i = np.where(ok)[0]
        if len(i) == 0: return out
        m = rv(t, g[i], K[i], e[i], w[i], Tref + d[i] * P[i], P[i]); var = s[None, :] ** 2 + j[i][:, None] ** 2; r2 = (v[None, :] - m) ** 2
        if mode == 'mix':     # fraction q of epochs drawn from a 60 km/s wide component instead
            q = th[i, 7]; good = (q >= 0) & (q < 0.5); q = np.clip(q, 1e-9, 0.5)[:, None]
            ll = np.log((1 - q) * np.exp(-0.5 * r2 / var) / np.sqrt(var) + q * np.exp(-0.5 * r2 / (var + 3600)) / np.sqrt(var + 3600) + 1e-300).sum(1); ll = np.where(good, ll, -np.inf)
        else: ll = (-0.5 * r2 / var - 0.5 * np.log(var)).sum(1)
        out[i] = ll + pr[i]; return out
    return lnp
def start(t, v, s, P0, Tref, n, nd, rng):
    x = 2 * np.pi * (t - Tref) / P0; A = np.c_[np.ones_like(t), np.sin(x), np.cos(x)] / s[:, None]; c = np.linalg.lstsq(A, v / s, rcond=None)[0]   # behind conjunction at Tref: v = g + K sin x
    K = np.hypot(c[1], c[2]); d = -np.arctan2(c[2], c[1]) / 2 / np.pi
    p = np.c_[c[0] + rng.normal(0, 1, n), np.abs(K + rng.normal(0, 1, n)), rng.normal(0, 0.1, n), rng.normal(0, 0.1, n), (d + rng.normal(0, 0.01, n) + 0.5) % 1 - 0.5, rng.normal(0, 1, n) * 1e-5 * P0, np.abs(rng.normal(3, 1.5, n))]
    return np.c_[p, rng.uniform(0.01, 0.1, n)] if nd == 8 else p
def run(t, v, s, P0, Tref, ePz, mode, nw=64, burn=2500, keep=5000, thin=10, seed=1):
    nd = 8 if mode == 'mix' else 7; rng = np.random.default_rng(seed); np.random.seed(seed); L = build(t, v, s, P0, Tref, ePz, mode); p0 = start(t, v, s, P0, Tref, nw, nd, rng)
    if mode == 'circ': p0[:, 2:4] *= 1e-2
    if mode == 'lock': p0[:, 4] = rng.normal(0, max(ePz[1], 2e-4), nw)
    if mode != 'free': p0[:, 5] = rng.normal(0, ePz[0], nw)
    S = emcee.EnsembleSampler(nw, nd, L, vectorize=True, moves=[(emcee.moves.StretchMove(), 0.4), (emcee.moves.DEMove(), 0.5), (emcee.moves.DESnookerMove(), 0.1)]); st = S.run_mcmc(p0, burn); S.reset(); S.run_mcmc(st, keep)
    tau = S.get_autocorr_time(tol=0); c = S.get_chain(flat=True, thin=thin); lp = S.get_log_prob(flat=True, thin=thin); return c, lp, tau
def q(x, a=(15.865, 50, 84.135)): return [float(z) for z in np.percentile(x, a)]
if __name__ == '__main__':
    od = sys.argv[1]; os.makedirs(od, exist_ok=True); names = sys.argv[2:] or list(SYS); E = pd.read_csv('rv_ephem.csv').set_index('system')
    for k in names:
        d = load(k); t, v, s = d.bjd.values, d.radial_velocity.values, d.radial_velocity_error.values; r = E.loc[k]; P0, Td, eP, eph = r.P, r.T_dip_at_RV_epoch, max(r.eP, 2e-6 * r.P), r.e_phase; res = dict(system=k, n=len(t), P=P0, T_dip=Td, e_phase=eph)
        for mode in os.environ.get('RV_MODES', 'free,phot,mix,lock').split(','):   # shorter runs: set RV_MODES, RV_BURN, RV_KEEP
            c, lp, tau = run(t, v, s, P0, Td, (eP, eph), mode, burn=int(os.environ.get('RV_BURN', 2500)), keep=int(os.environ.get('RV_KEEP', 5000))); g, K, h, kk, dd, p, j = c[:, :7].T; e = h ** 2 + kk ** 2; w = np.arctan2(kk, h); P = P0 + p; Tb = Td + dd * P; inf = ((other_conjunction(e, w, Tb, P) - Td) / P) % 1
            b = np.argmax(lp); m = rv(t, *[c[b, i:i + 1] for i in (0, 1)], e[b:b + 1], w[b:b + 1], Tb[b:b + 1], P[b:b + 1])[0]; chi2 = float(np.sum(((v - m) / s) ** 2))
            res[mode] = dict(K=q(K), e=q(e), e95=float(np.percentile(e, 95)), e997=float(np.percentile(e, 99.7)), ecosw=[float((e * np.cos(w)).mean()), float((e * np.cos(w)).std())], esinw=[float((e * np.sin(w)).mean()), float((e * np.sin(w)).std())],
                             w_deg=q(np.degrees(w) % 360), gamma=q(g), jitter=q(j), P=[float(P.mean()), float(P.std())], dphi_behind=q(dd), dphi_sd=float(dd.std()), phase_front=q(inf), phase_front_997=q(inf, (0.15, 50, 99.85)), chi2_best=chi2, tau_max=float(tau.max()), nsamp=len(c), best=[float(x) for x in c[b]])
            np.savez_compressed(f'{od}/{k}_{mode}.npz', c=c.astype('f8'), lp=lp, P0=P0, Td=Td); x = res[mode]
            print(f"{k:15s} {mode:5s} n={len(t)} K={x['K'][1]:.2f} [{x['K'][0]:.2f},{x['K'][2]:.2f}] e={x['e'][1]:.3f} [{x['e'][0]:.3f},{x['e'][2]:.3f}] e95={x['e95']:.3f} ecosw={x['ecosw'][0]:+.3f}±{x['ecosw'][1]:.3f} esinw={x['esinw'][0]:+.3f}±{x['esinw'][1]:.3f} g={x['gamma'][1]:.2f} jit={x['jitter'][1]:.1f} [{x['jitter'][0]:.1f},{x['jitter'][2]:.1f}] behind-dip={x['dphi_behind'][1]:+.4f}±{x['dphi_sd']:.4f} front at {x['phase_front'][1]:.4f} [{x['phase_front'][0]:.4f},{x['phase_front'][2]:.4f}] P={x['P'][0]:.5f}±{x['P'][1]:.5f} chi2={chi2:.1f} tau={tau.max():.0f}", flush=True)
        json.dump(res, open(f'{od}/{k}.json', 'w'), indent=1)
