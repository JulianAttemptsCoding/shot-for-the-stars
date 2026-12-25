"""Keplerian RV model, own implementation (vectorised over parameter sets).
Convention: v = gamma + K [cos(nu + w) + e cos w], positive = receding, w = argument of periastron of the VISIBLE STAR.
Distance along the line of sight away from us: z = r sin(nu + w) sin i. So the star is
  farthest (companion in FRONT, transit)      at nu + w = +90 deg  -> RV falling through the mean
  nearest  (companion BEHIND, occultation)    at nu + w = -90 deg  -> RV rising through the mean."""
import numpy as np
TWOPI = 2 * np.pi
def kepler_E(M, e):
    """Solve E - e sin E = M; M (..., n), e (...,1). Newton from a safe start, 12 steps, checked to 1e-10 by self_test."""
    M = (M + np.pi) % TWOPI - np.pi; E = M + 0.85 * np.sign(M) * e
    for _ in range(12):
        f = E - e * np.sin(E) - M; E = E - np.clip(f / (1 - e * np.cos(E)), -1, 1)
    return E
def t_to_mean_anomaly(e, w, which):
    """Mean anomaly at the conjunction. which = -1: companion behind (nu + w = -90 deg); +1: companion in front (nu + w = +90 deg)."""
    nu = which * np.pi / 2 - w; E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(nu / 2), np.sqrt(1 + e) * np.cos(nu / 2)); return E - e * np.sin(E)
def rv(t, gamma, K, e, w, Tc, P, which=-1):
    """Tc = time of the conjunction given by `which`. Every parameter may be an array of shape (m,); returns (m, len(t))."""
    gamma, K, e, w, Tc, P = [np.atleast_1d(np.asarray(x, float))[:, None] for x in (gamma, K, e, w, Tc, P)]
    M = TWOPI * (t[None, :] - Tc) / P + t_to_mean_anomaly(e, w, which); E = kepler_E(M, e)
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return gamma + K * (np.cos(nu + w) + e * np.cos(w))
def other_conjunction(e, w, Tc, P, which=-1):
    """Time of the opposite conjunction following Tc."""
    d = (t_to_mean_anomaly(e, w, -which) - t_to_mean_anomaly(e, w, which)) / TWOPI; return Tc + (d % 1) * P
GMSUN = 1.32712440018e20; DAY = 86400.; RSUN = 6.957e8; AU = 1.495978707e11   # IAU nominal values (checked against astropy.constants in self_test)
def mass_function(K, P, e): return P * DAY * (K * 1e3) ** 3 * (1 - e ** 2) ** 1.5 / (TWOPI * GMSUN)
def solve_m2(fm, m1, sini=1.0):
    """m2 from m2^3 sin^3 i / (m1 + m2)^2 = fm, by Newton on a monotonic function."""
    m2 = np.cbrt(fm * m1 ** 2) / sini + 0.3 * fm
    for _ in range(60):
        g = (m2 * sini) ** 3 - fm * (m1 + m2) ** 2; dg = 3 * m2 ** 2 * sini ** 3 - 2 * fm * (m1 + m2); m2 = np.maximum(m2 - np.clip(g / dg, -0.5 * m2, 0.5 * m2), 1e-6)
    return m2
def a_rel_rsun(mtot, P): return (GMSUN * mtot * (P * DAY) ** 2 / (4 * np.pi ** 2)) ** (1 / 3) / RSUN
def a1_au(K, P, e, sini=1.0): return K * 1e3 * P * DAY * np.sqrt(1 - e ** 2) / (TWOPI * sini) / AU
def self_test():
    import astropy.constants as C
    assert abs(GMSUN / C.GM_sun.value - 1) < 1e-8 and abs(RSUN / C.R_sun.value - 1) < 1e-8 and abs(AU / C.au.value - 1) < 1e-12
    r = np.random.default_rng(0); e = r.uniform(0, 0.93, 4000)[:, None]; M = r.uniform(-20, 20, (4000, 30)); E = kepler_E(M, e)
    assert np.abs((E - e * np.sin(E) - M + np.pi) % TWOPI - np.pi).max() < 1e-9
    # independent check: integrate Newton's equations for the star's orbit and read conjunctions and velocities from the trajectory
    from scipy.integrate import solve_ivp; from scipy.optimize import brentq
    for e_, w_ in ((0.0, 0.3), (0.1, 5.5), (0.3, 1.1), (0.6, 4.0)):
        P = 7.0; n = TWOPI / P; f = lambda t, y: [y[2], y[3], -n ** 2 * y[0] / np.hypot(y[0], y[1]) ** 3, -n ** 2 * y[1] / np.hypot(y[0], y[1]) ** 3]
        S = solve_ivp(f, (0, 2 * P), [1 - e_, 0, 0, n * np.sqrt((1 + e_) / (1 - e_))], rtol=1e-11, atol=1e-12, dense_output=True).sol   # starts at periastron
        sky = lambda t: S(t)[0] * np.cos(w_) - S(t)[1] * np.sin(w_); los = lambda t: S(t)[0] * np.sin(w_) + S(t)[1] * np.cos(w_)       # sky offset along the node line; distance from us
        vz = lambda t: S(t)[2] * np.sin(w_) + S(t)[3] * np.cos(w_); g = np.linspace(0, P * 1.02, 4001); x = sky(g); roots = [brentq(sky, g[i], g[i + 1]) for i in np.where(np.sign(x[1:]) != np.sign(x[:-1]))[0]]
        near = [r_ for r_ in roots if los(r_) < 0][0]; far = [r_ for r_ in roots if los(r_) > 0][0]                                     # near: star in front of its companion
        tt = np.linspace(0, P, 200); K = n / np.sqrt(1 - e_ ** 2); assert np.abs(rv(tt, 0., K, e_, w_, near, P)[0] - vz(tt)).max() < 1e-6 * K, (e_, w_)
        d = float((other_conjunction(np.array([e_]), np.array([w_]), np.array([near]), P)[0] - far) / P); assert abs(d - round(d)) < 1e-7, (e_, w_, d)
        assert vz(near + 0.01) > vz(near - 0.01) and vz(far + 0.01) < vz(far - 0.01), (e_, w_)                                         # RV rises when the star is in front, falls at a transit
    m = solve_m2(mass_function(50., 10., 0.1), 1.0); assert abs(m ** 3 / (1 + m) ** 2 / mass_function(50., 10., 0.1) - 1) < 1e-10
    print('self_test ok: Kepler solver, both conjunctions and RVs against a direct two-body integration, mass function')
if __name__ == '__main__': self_test()
