"""Keplerian fit to Gaia DR4 epoch RVs with the period fixed to a transit ephemeris, with bootstrap.
Reports K1, e, omega, the orbital phase of the companion's transit and occultation relative to the transit
epoch (0 = the photometric event), and the companion mass for sin i = 1.
Usage: python keplerian_fixedP.py epochs.csv P T0 M1 [nboot]"""
import sys, numpy as np, pandas as pd
from scipy.optimize import least_squares
fn, P, Tk, M1 = sys.argv[1], *map(float, sys.argv[2:5]); NB = int(sys.argv[5]) if len(sys.argv) > 5 else 300
e_ = pd.read_csv(fn)
ok = (e_.rv_validity_flag.astype(str).str.lower()=='true') & np.isfinite(e_.radial_velocity) & (e_.radial_velocity_error>0) & (e_.rv_outlier_condition.fillna(0)==0)
g = e_[ok]; t = g.obs_time_rv.values + 2455197.5; v = g.radial_velocity.values; s = g.radial_velocity_error.values
def kep(p, t):
    gam, K, a, b, tc = p; e = min(a*a + b*b, 0.95); w = np.arctan2(b, a)
    fc = np.pi/2 - w; Ec = 2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan(fc/2)); tp = tc - (Ec - e*np.sin(Ec))/(2*np.pi)*P
    M = 2*np.pi*(t - tp)/P; E = M.copy()
    for _ in range(60): E = M + e*np.sin(E)
    f = 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2))
    return gam + K*(np.cos(f + w) + e*np.cos(w)), e, w, tp
def occ(p):
    _, e, w, tp = kep(p, np.array([0.])); fo = 3*np.pi/2 - w; Eo = 2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan(fo/2))
    return tp + ((Eo - e*np.sin(Eo))/(2*np.pi) % 1)*P
def fit(t, v, s, jit=0.0):
    sj = np.sqrt(s**2 + jit**2); best = None
    for tc0 in Tk + P*np.linspace(0, 1, 8, endpoint=False):
        for ab in [(0, 0), (0.4, 0), (0, 0.4), (-0.4, 0), (0, -0.4)]:
            r = least_squares(lambda p: (v - kep(p, t)[0])/sj, [np.median(v), 2*np.std(v), *ab, tc0],
                              bounds=([-500, 0, -0.97, -0.97, -1e9], [500, 300, 0.97, 0.97, 1e9]))
            if best is None or r.cost < best.cost: best = r
    return best.x, 2*best.cost
ph = lambda x: ((x - Tk)/P + 0.5) % 1 - 0.5
p0, c0 = fit(t, v, s); _, e0, w0, _ = kep(p0, t); dof = len(t) - 5
jit = 0.0
if c0/dof > 1.5:   # add jitter so that chi2_red ~ 1
    for j in np.linspace(0, 10, 101):
        pj, cj = fit(t, v, s, j)
        if cj/dof <= 1: jit = j; p0, c0 = pj, cj; _, e0, w0, _ = kep(p0, t); break
print(f'n {len(t)} | K1 {p0[1]:.2f} km/s, e {e0:.2f}, w {np.degrees(w0)%360:.0f}, gamma {p0[0]:.2f}, chi2 {c0:.1f}/{dof}, jitter {jit:.1f} km/s')
print(f'  transit at phase {ph(p0[4]):+.3f}, occultation at phase {ph(occ(p0)):+.3f} (0 = photometric event)')
rng = np.random.default_rng(1); B = []
for _ in range(NB):
    i = rng.integers(0, len(t), len(t)); pb, _ = fit(t[i], v[i], s[i], jit); _, eb, _, _ = kep(pb, t); B.append((pb[1], eb, ph(pb[4]), ph(occ(pb))))
B = np.array(B); q = lambda x: np.percentile(x, [16, 50, 84])
def m2_of(K, e):
    fm = 1.0361e-7*K**3*P*(1 - e**2)**1.5; m = np.cbrt(fm*M1**2)
    for _ in range(40): m = np.cbrt(fm*(M1 + m)**2)
    return m*1047.6
m2 = m2_of(B[:, 0], B[:, 1])
print('bootstrap: K1 %.2f [%.2f, %.2f], e %.2f [%.2f, %.2f], m2 %.1f [%.1f, %.1f] MJ' % (*q(B[:,0])[[1,0,2]], *q(B[:,1])[[1,0,2]], *q(m2)[[1,0,2]]))
print('  fraction with |transit phase| < 0.05: %.2f, < 0.1: %.2f; |occultation phase| < 0.1: %.2f' % (np.mean(np.abs(B[:,2]) < 0.05), np.mean(np.abs(B[:,2]) < 0.1), np.mean(np.abs(B[:,3]) < 0.1)))
