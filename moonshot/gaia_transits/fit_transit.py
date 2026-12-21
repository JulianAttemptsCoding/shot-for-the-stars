"""Physical transit fit (batman, quadratic limb darkening fixed) with an MCMC (emcee if present,
else least squares + covariance) for one lead.

Usage: python fit_transit.py <source_id> --P P --T0 T0 [--file lc/<id>.npz] [--sectors 62,89] [--rstar R --mstar M]
Free: T0, P, k=Rp/R*, b, log10(rho_star [g/cc]), baseline. Reports the transit-derived stellar density
next to the Gaia DR4 FLAME value (from --rstar/--mstar), implied Rp, a/R*, inclination, T14.
"""
import argparse, warnings
import numpy as np
import batman
from scipy.optimize import least_squares
from wotan import flatten
warnings.filterwarnings('ignore')
G = 6.674e-8


def model(theta, t, P0, exptime):
    T0, P, k, b, lrho, f0 = theta
    rho = 10 ** lrho
    aR = (G * rho * (P * 86400) ** 2 / (3 * np.pi)) ** (1 / 3)
    if not (0 <= b < 1 + k) or aR <= 1 + b:
        return np.full_like(t, np.inf)
    inc = np.degrees(np.arccos(b / aR))
    p = batman.TransitParams(); p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = T0, P, k, aR, inc, 0., 90.
    p.u, p.limb_dark = [0.25, 0.30], 'quadratic'  # approx. TESS-band coefficients for a ~7500 K star
    m = batman.TransitModel(p, t, supersample_factor=5, exp_time=exptime)
    return f0 * m.light_curve(p)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('sid'); ap.add_argument('--P', type=float, required=True)
    ap.add_argument('--T0', type=float, required=True); ap.add_argument('--file'); ap.add_argument('--sectors', default='')
    ap.add_argument('--rstar', type=float); ap.add_argument('--mstar', type=float); ap.add_argument('--steps', type=int, default=3000)
    a = ap.parse_args()
    d = np.load(a.file or f'lc/{a.sid}.npz', allow_pickle=True)
    t, f, s = d['time'], d['flux'], d['sector']
    m = np.isfinite(t) & np.isfinite(f)
    if a.sectors:
        m &= np.isin(s, [int(x) for x in a.sectors.split(',')])
    t, f = t[m], f[m]; o = np.argsort(t); t, f = t[o], f[o]
    fl = flatten(t, f, method='biweight', window_length=1.0, break_tolerance=0.5)
    ph = ((t - a.T0 + 0.5 * a.P) % a.P) - 0.5 * a.P
    w = np.isfinite(fl) & (np.abs(ph) < 0.5)
    t, fl = t[w], fl[w]
    sd = 1.4826 * np.median(np.abs(fl - np.median(fl)))
    keep = np.abs(fl - np.median(fl)) < 6 * sd; t, fl = t[keep], fl[keep]
    exptime = np.median(np.diff(t))
    # centre T0 on the middle of the data to decorrelate P and T0
    nmid = np.round((np.median(t) - a.T0) / a.P); T0m = a.T0 + nmid * a.P
    x0 = [T0m, a.P, 0.1, 0.3, np.log10(0.5), 1.0]
    res = least_squares(lambda th: (model(th, t, a.P, exptime) - fl) / sd, x0,
                        bounds=([T0m - 0.1, a.P * 0.999, 0.01, 0, -2.5, 0.99], [T0m + 0.1, a.P * 1.001, 0.5, 1.2, 1.0, 1.01]))
    th = res.x
    try:
        import emcee
        nd, nw = 6, 32
        def lnp(theta):
            T0, P, k, b, lrho, f0 = theta
            if not (0.01 < k < 0.5 and 0 <= b < 1 + k and -2.5 < lrho < 1.0):
                return -np.inf
            r = model(theta, t, a.P, exptime) - fl
            return -0.5 * np.sum((r / sd) ** 2) if np.all(np.isfinite(r)) else -np.inf
        p0 = th + 1e-5 * np.random.default_rng(0).standard_normal((nw, nd))
        p0[:, 3] = np.abs(p0[:, 3])
        sm = emcee.EnsembleSampler(nw, nd, lnp); sm.run_mcmc(p0, a.steps, progress=False)
        ch = sm.get_chain(discard=a.steps // 2, flat=True)
    except ImportError:
        J = res.jac; cov = np.linalg.pinv(J.T @ J); ch = np.random.default_rng(0).multivariate_normal(th, cov, 4000)
    q = lambda x: np.percentile(x, [16, 50, 84])
    names = ['T0', 'P', 'k', 'b', 'log_rho', 'f0']
    for i, nm in enumerate(names):
        lo, me, hi = q(ch[:, i]); print(f'{nm:8s} {me:.6f} +{hi-me:.6f} -{me-lo:.6f}')
    rho = 10 ** ch[:, 4]; aR = (G * rho * (ch[:, 1] * 86400) ** 2 / (3 * np.pi)) ** (1 / 3)
    k, b = ch[:, 2], ch[:, 3]
    T14 = ch[:, 1] / np.pi * np.arcsin(np.sqrt(np.clip((1 + k) ** 2 - b ** 2, 0, None)) / aR / np.sin(np.arccos(b / aR))) * 24
    print('rho_star transit [g/cc] %.3f (%.3f-%.3f)' % tuple(q(rho)[[1, 0, 2]]), '| a/R* %.2f (%.2f-%.2f)' % tuple(q(aR)[[1, 0, 2]]),
          '| T14 h %.2f (%.2f-%.2f)' % tuple(q(T14)[[1, 0, 2]]), '| depth k^2 ppt %.2f' % (np.median(k ** 2) * 1e3))
    if a.rstar and a.mstar:
        rho_g = a.mstar * 1.989e33 / (4 / 3 * np.pi * (a.rstar * 6.957e10) ** 3)
        rp = k * a.rstar * 109.1
        print(f'rho_star Gaia FLAME {rho_g:.3f} g/cc | Rp = {np.median(rp):.1f} Re ({np.median(rp)/11.21:.2f} RJ) [{np.percentile(rp,16):.1f}-{np.percentile(rp,84):.1f}]')
    print('reduced chi2 %.2f  n=%d  sigma=%.2f ppt' % (np.sum(((model(np.median(ch, 0), t, a.P, exptime) - fl) / sd) ** 2) / (len(t) - 6), len(t), sd * 1e3))


if __name__ == '__main__':
    main()
