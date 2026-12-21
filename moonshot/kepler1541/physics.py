"""Kepler-1541: (1) Keplerian fit to the Gaia DR4 epoch RVs with P fixed to the Kepler period (bootstrap) ->
K1, e, omega, companion mass (sin i ~ 1) and the orbital phase of each conjunction relative to the Kepler event;
(2) predicted dip at the white dwarf's transit (disk occultation minus self-lensing) vs WD mass;
(3) WD temperature from the occultation depth (blackbodies over 430-890 nm); (4) phase scan near 0.5."""
import numpy as np, pandas as pd
from scipy.optimize import least_squares
e_ = pd.read_csv('data/gaia_dr4_epoch_rv.csv')
ok = (e_.rv_validity_flag.astype(str).str.lower()=='true') & np.isfinite(e_.radial_velocity) & (e_.radial_velocity_error>0) & (e_.rv_outlier_condition.fillna(0)==0)
g = e_[ok]; t = g.obs_time_rv.values + 2455197.5; v = g.radial_velocity.values; s = g.radial_velocity_error.values
P, Tk = 8.4069941, 2457934.0865
def kep(p, t):
    gam, K, sq_ecw, sq_esw, tc = p            # tc: time of the star's max-distance conjunction (companion transit)
    e = min(sq_ecw**2 + sq_esw**2, 0.95); w = np.arctan2(sq_esw, sq_ecw)
    f_c = np.pi/2 - w; E_c = 2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan(f_c/2)); tp = tc - (E_c - e*np.sin(E_c))/(2*np.pi)*P
    M = 2*np.pi*(t - tp)/P; E = M.copy()
    for _ in range(60): E = M + e*np.sin(E)
    f = 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2))
    return gam + K*(np.cos(f + w) + e*np.cos(w)), e, w, tp
def occ_time(p):
    _, e, w, tp = kep(p, np.array([0.]))
    f_o = 3*np.pi/2 - w; E_o = 2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan(f_o/2)); return tp + ((E_o - e*np.sin(E_o))/(2*np.pi) % 1)*P
def fit(t, v, s):
    best = None
    for tc0 in Tk + P*np.linspace(0, 1, 8, endpoint=False):
        for sq in [(0, 0), (0.3, 0), (0, 0.3), (-0.3, 0)]:
            r = least_squares(lambda p: (v - kep(p, t)[0])/s, [np.median(v), 40, *sq, tc0], bounds=([-300, 0, -0.97, -0.97, -1e9], [300, 200, 0.97, 0.97, 1e9]))
            if best is None or r.cost < best.cost: best = r
    return best.x
ph = lambda x: ((x - Tk)/P + 0.5) % 1 - 0.5
p0 = fit(t, v, s); _, e0, w0, _ = kep(p0, t); chi2 = np.sum(((v - kep(p0, t)[0])/s)**2)
print(f'Keplerian: K1 {p0[1]:.1f} km/s, e {e0:.2f}, w {np.degrees(w0)%360:.0f} deg, gamma {p0[0]:.1f}, chi2 {chi2:.1f}/{len(t)-5}')
print(f'  companion transit at phase {ph(p0[4]):+.3f}, companion occultation at phase {ph(occ_time(p0)):+.3f} (Kepler event = 0)')
rng = np.random.default_rng(2); B = []
for _ in range(300):
    i = rng.integers(0, len(t), len(t)); pb = fit(t[i], v[i], s[i]); _, eb, _, _ = kep(pb, t)
    B.append((pb[1], eb, ph(pb[4]), ph(occ_time(pb))))
B = np.array(B); q = lambda x: np.percentile(x, [16, 50, 84])
print('bootstrap K1 %.1f [%.1f, %.1f]; e %.2f [%.2f, %.2f]' % (*q(B[:, 0])[[1, 0, 2]], *q(B[:, 1])[[1, 0, 2]]))
print('bootstrap: fraction with |occultation phase| < 0.1: %.2f; with |transit phase| < 0.1: %.2f' % (np.mean(np.abs(B[:, 3]) < 0.1), np.mean(np.abs(B[:, 2]) < 0.1)))
def m2_of(K, e, M1):
    fm = 1.0361e-7*K**3*P*(1 - e**2)**1.5; m = np.cbrt(fm*M1**2)
    for _ in range(40): m = np.cbrt(fm*(M1 + m)**2)
    return m
for M1 in (0.813, 0.886):
    m = m2_of(B[:, 0], B[:, 1], M1); print(f'  M1={M1}: m2 = {np.median(m):.2f} [{np.percentile(m,16):.2f}, {np.percentile(m,84):.2f}] Msun (sin i = 1)')
# (2) WD transit: disk occultation minus self-lensing (Agol 2003, R_E << R*), quadratic LD at b=0.73
Rs, Rsun, AU = 0.81*6.957e8, 6.957e8, 1.496e11
def R_wd(M):  # Nauenberg (1972) zero-temperature C/O relation
    Mch = 1.44; return 0.0112*Rsun*np.sqrt((M/Mch)**(-2/3) - (M/Mch)**(2/3))
u1, u2, b = 0.45, 0.20, 0.73; mu = np.sqrt(1 - b**2); LD = (1 - u1*(1 - mu) - u2*(1 - mu)**2)/(1 - u1/3 - u2/6)
for M in (0.45, 0.50, 0.55, 0.60, 0.70):
    a = (( 0.85 + M)*(P/365.25)**2)**(1/3)*AU; RE2 = 4*6.674e-11*M*1.989e30*a/2.998e8**2
    print(f'  M_wd {M:.2f}: R_wd {R_wd(M)/Rsun:.4f} Rsun, predicted dip at WD transit {1e6*LD*((R_wd(M)/Rs)**2 - 2*RE2/Rs**2):+.0f} ppm')
# (3) WD temperature from the occultation depth
lam = np.linspace(430e-9, 890e-9, 300); Bl = lambda T: 1/(lam**5*(np.exp(1.4388e-2/(lam*T)) - 1))
for M in (0.5, 0.55, 0.6):
    for d in (153e-6, 167e-6):
        Ts = np.linspace(3000, 9000, 6001); r = np.array([np.trapezoid(Bl(T)*lam, lam) for T in Ts])/np.trapezoid(Bl(5290)*lam, lam)*(R_wd(M)/Rs)**2
        print(f'  M_wd {M:.2f}, depth {d*1e6:.0f} ppm -> T_wd {Ts[np.argmin(np.abs(r - d))]:.0f} K')
# (4) phase scan around 0.5 in the Kepler photometry
lc = np.load('../../.moonshot-local/single/k1541_lc.npy'); tt, ff = lc[:, 0] + 2454833, lc[:, 1]; dur = 1.866/24
phs = ((tt - Tk)/P) % 1
def dep(c):
    d = (((phs - c) + 0.5) % 1 - 0.5)*P; inn = np.abs(d) < 0.4*dur; out = (np.abs(d) > 0.75*dur) & (np.abs(d) < 3*dur)
    return 1e6*(np.median(ff[out]) - np.mean(ff[inn]))
sc = np.array([dep(c) for c in np.arange(0.40, 0.6001, 0.002)])
print('scan phase 0.40-0.60: min %.0f, max %.0f ppm, rms %.0f ppm (no dip expected beyond ~±50)' % (sc.min(), sc.max(), sc.std()))
