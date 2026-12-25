"""Every number of rv_check.md for Kepler-1541, TIC 238067278 and CTOI 290048573. usage: python rv_report.py <mcmc dir> <gaia dir>"""
import sys, numpy as np, pandas as pd
from rv_kepler import rv, other_conjunction, t_to_mean_anomaly, mass_function, solve_m2, a_rel_rsun, a1_au, TWOPI
from rv_data import SYS, load
M, G = sys.argv[1:3]; rng = np.random.default_rng(3); E = pd.read_csv('rv_ephem.csv').set_index('system'); tic = pd.read_csv('rv_tic.csv').set_index('system')
nss = pd.read_csv(G + '/nss_two_body_orbit.csv'); pc = lambda x: np.percentile(x, [15.865, 50, 84.135]); f3 = lambda x, n=3: '%.*f [%.*f, %.*f]' % (n, pc(x)[1], n, pc(x)[0], n, pc(x)[2])
MK = tic.loc['CTOI-290048573', 'Kmag'] - 5 * np.log10(1000 / 18.0059 / 10); co = [-0.642, -0.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4]   # Mann et al. 2019, Table 6, n = 5, zp = 7.5 (read from arXiv:1811.06938)
mk = 10 ** sum(a * (MK - 7.5) ** i for i, a in enumerate(co)); print(f'CTOI 290048573: M_Ks = {MK:.3f} -> M1 = {mk:.3f} Msun (relation scatter 2.2%, plus Ks error)')
PRI = {'Kepler-1541': dict(ad=(0.85, 0.05), R=(0.81, 0.02), dur=1.866, alt={'Fulton & Petigura 2018': 0.813, 'FLAME': 0.886, 'TIC': 0.910}),
       'TIC-238067278': dict(ad=(1.05, 0.06), R=(0.99, 0.03), dur=2.9, alt={'FLAME spec': 0.937, 'FLAME': 1.031, 'nss_masses': 1.086, 'TIC': 1.140}),
       'CTOI-290048573': dict(ad=(mk, 0.012), R=(0.336, 0.012), dur=0.53, alt={'nss_masses': 0.318, 'TIC': 0.318, 'FLAME': 0.379})}
def best(t, v, s, T, P, which):   # highest likelihood with the given conjunction FIXED at T: grid in e, w, jitter; gamma and K >= 0 solved exactly
    e, w = [x.ravel() for x in np.meshgrid(np.linspace(0, 0.9, 46), np.radians(np.arange(0, 360, 5)))]; b = rv(t, 0., 1., e, w, T, P, which); B = (-1e99,)
    for j in np.r_[0, 1, 2, 3, 5, 7, 10, 15, 20, 30, 40, 50, 60, 80]:
        W = 1 / (s ** 2 + j ** 2); sw = W.sum(); vm = (W * v).sum() / sw; bm = (b * W).sum(1) / sw; K = np.clip(((b - bm[:, None]) * W * (v - vm)).sum(1) / ((b - bm[:, None]) ** 2 * W).sum(1), 0, None)
        r = v - vm - K[:, None] * (b - bm[:, None]); L = -0.5 * (r ** 2 * W).sum(1) + 0.5 * np.log(W).sum(); i = np.argmax(L)
        if L[i] > B[0]: B = (L[i], e[i], np.degrees(w[i]), K[i], j)
    return B
def lockK(t, v, s, T, P):         # circular, signed K for "companion behind at T"
    x = np.sin(TWOPI * (t - T) / P); A = np.c_[np.ones_like(t), x] / s[:, None]; C = np.linalg.inv(A.T @ A); c = C @ A.T @ (v / s); q = max(1, np.sum((v / s - A @ c) ** 2) / (len(t) - 2)); return c[1], np.sqrt(C[1, 1] * q)
for k, X in PRI.items():
    d = load(k); t, v, s = d.bjd.values, d.radial_velocity.values, d.radial_velocity_error.values; r = E.loc[k]; Td, P = r.T_dip_at_RV_epoch, r.P; print(f'\n##### {k}: {len(t)} valid epochs, dip P = {P:.6f} +- {r.eP:.6f}, T_dip = BJD {Td:.4f} +- {r.e_T:.4f} (ephemeris error {24 * r.e_T:.2f} h at the mean RV epoch)')
    for mode in ('free', 'phot'):
        z = np.load(f'{M}/{k}_{mode}.npz'); g, K, h, kk, dd, p, j = z['c'][:, :7].T; e = h ** 2 + kk ** 2; w = np.arctan2(kk, h); PP = z['P0'] + p; dT = rng.normal(0, r.e_T, len(e)); Tb = z['Td'] + dd * PP; Tf = other_conjunction(e, w, Tb, PP); Tf = np.where(Tf - Tb > PP / 2, Tf, Tf)
        hb = 24 * (Tb - Td - dT); a = 24 * (Tf - Td - dT); a2 = a - 24 * PP; near = a if abs(np.median(a)) < abs(np.median(a2)) else a2
        print(f'[{mode}] P = {PP.mean():.5f} +- {PP.std():.5f} d; K1 = {f3(K, 2)}; e = {f3(e)} (95% < {np.percentile(e, 95):.3f}); e cos w = {(e * np.cos(w)).mean():+.3f} +- {(e * np.cos(w)).std():.3f}; e sin w = {(e * np.sin(w)).mean():+.3f} +- {(e * np.sin(w)).std():.3f}; gamma = {f3(g, 2)}; jitter = {f3(j, 1)}')
        cw = np.angle(np.exp(1j * w).mean()); print(f'       w = {np.degrees(cw) % 360:.0f} deg, 68% half-width {np.percentile(np.degrees(np.abs(np.angle(np.exp(1j * (w - cw))))), 68.27):.0f} deg')
        print(f'       companion BEHIND minus dip = {np.median(hb):+.2f} +- {hb.std():.2f} h ({abs(np.median(hb)) / hb.std():.1f} sigma);  companion IN FRONT minus dip = {np.median(near):+.1f} +- {near.std():.2f} h ({abs(np.median(near)) / near.std():.0f} sigma); front window 99.7%: {np.percentile(a, 0.15):.1f} to {np.percentile(a, 99.85):.1f} h after the dip; samples nearer to front: {np.mean(np.abs(near) < np.abs(hb)):.5f}')
    Lb, Lf = best(t, v, s, Td, P, -1), best(t, v, s, Td, P, +1); print(f'best fit with companion behind at the dip: lnL {Lb[0]:.1f} (e {Lb[1]:.2f}, K {Lb[3]:.0f}, jitter {Lb[4]:.0f}); in front, any e up to 0.9: lnL {Lf[0]:.1f} (e {Lf[1]:.2f}, K {Lf[3]:.0f}, jitter {Lf[4]:.0f}); delta lnL = {Lb[0] - Lf[0]:.1f}, likelihood ratio 10^{(Lb[0] - Lf[0]) / np.log(10):.1f}')
    K0, eK0 = lockK(t, v, s, Td, P); c = 0; N = 20000
    for _ in range(N): i = rng.permutation(len(t)); a_, b_ = lockK(t, v[i], s[i], Td, P); c += a_ / b_ >= K0 / eK0
    print(f'circular, locked to the dip: K(behind) = {K0:+.1f} +- {eK0:.1f} km/s ({K0 / eK0:.1f} sigma); shuffled velocities reach this in {c} of {N}')
    if k == 'Kepler-1541':
        q = load(k, True); q = q[~q.valid & np.isfinite(q.radial_velocity) & (np.abs(q.radial_velocity + 83) < 150)]; a_, b_ = lockK(q.bjd.values, q.radial_velocity.values, q.radial_velocity_error.values, Td, P); print(f'independent data: the {len(q)} epochs Gaia flagged invalid, |v - gamma| < 150 km/s, never used above: K(behind) = {a_:+.1f} +- {b_:.1f} km/s ({a_ / b_:.1f} sigma)')
    fit = lambda tt, vv: np.linalg.lstsq(np.c_[np.ones_like(tt), *[fn(m_ * TWOPI * (tt - Td) / P) for m_ in (1, 2) for fn in (np.sin, np.cos)]] / sj[:, None], vv / sj, rcond=None)[0]
    sj = np.hypot(s, np.median(j)); q = fit(t, v); eo = np.hypot(q[3], q[4]) / np.hypot(q[1], q[2]); es = []
    for _ in range(4000): y = K0 * np.sin(TWOPI * (t - Td) / P) + rng.normal(0, sj); q = fit(t, y); es.append(np.hypot(q[3], q[4]) / np.hypot(q[1], q[2]))
    print(f'e from the second harmonic = {eo:.3f}; a truly circular orbit gives this much or more in {np.mean(np.array(es) >= eo):.2f} of simulations (median spurious e {np.median(es):.3f})')
    fm = mass_function(K, PP, e); m1 = np.clip(rng.normal(*X['ad'], len(K)), 0.05, None); R = rng.normal(*X['R'], len(K)); m2 = solve_m2(fm, m1); ar = a_rel_rsun(m1 + m2, PP); b2 = 1 - (np.pi * X['dur'] / 24 / PP * ar / R) ** 2; b = np.sqrt(np.clip(b2, 0, None)); ci = b * R / ar; si = np.sqrt(1 - ci ** 2)
    print(f'mass function = {f3(fm, 4)} Msun; M1 = {X["ad"][0]:.3f} +- {X["ad"][1]:.3f}: minimum M2 (edge-on) = {f3(m2)}; 97.5% lower limit {np.percentile(m2, 2.5):.3f}'); print(f'   from the dip length {X["dur"]} h and R1 = {X["R"][0]}: b = {f3(b, 2)}, i = {f3(np.degrees(np.arccos(ci)), 1)} deg -> M2 = {f3(solve_m2(fm, m1, si))}')
    print('   M2 for other M1:', '; '.join(f'{a} {m}: {np.median(solve_m2(fm, m)):.3f}' for a, m in X['alt'].items()))
    o = nss[nss.source_id == SYS[k][3]]
    for _, y in o[o.solution_type.isin(['Orbital', 'OrbitalAlternative']) & (abs(o.period / P - 1) < 0.01)].iterrows():
        a1 = a1_au(K, PP, e) * y.parallax; a0 = rng.normal(y.semi_major_axis, y.semi_major_axis_error, len(K)); be = m2 / (m1 + m2) * (1 - a0 / a1); print(f'   Gaia astrometric orbit ({y.solution_type}): P {y.period:.4f}, i = {y.inclination:.1f} +- {y.inclination_error:.1f} deg, a0 = {1e3 * y.semi_major_axis:.0f} +- {1e3 * y.semi_major_axis_error:.0f} uas; RV star orbit a1 = {f3(1e3 * a1, 0)} uas; companion light fraction in G = {f3(be)}; M2 at that i: {np.median(solve_m2(fm, m1, np.sin(np.radians(y.inclination)))):.3f}')
    for _, y in o[o.solution_type == 'SB1'].iterrows():
        wo = np.radians(y.arg_periastron); Tz = 2457936.875 + y.t_periastron + t_to_mean_anomaly(y.eccentricity, wo, -1) / TWOPI * y.period; off = ((Tz - Td) / P + 0.5) % 1 - 0.5; print(f'   Gaia pipeline SB1: P {y.period:.4f} +- {y.period_error:.4f}, K1 {y.semi_amplitude_primary:.1f} +- {y.semi_amplitude_primary_error:.1f}, e {y.eccentricity:.3f} +- {y.eccentricity_error:.3f}; its own elements put the companion BEHIND {24 * off * P:+.1f} h from the dip')
y = nss[(nss.source_id == SYS['Kepler-1541'][3]) & (nss.solution_type == 'OrbitalAlternative')].iloc[0]; TI = lambda a, i, w, O: a * np.array([np.cos(w) * np.cos(O) - np.sin(w) * np.sin(O) * np.cos(i), np.cos(w) * np.sin(O) + np.sin(w) * np.cos(O) * np.cos(i), -np.sin(w) * np.cos(O) - np.cos(w) * np.sin(O) * np.cos(i), -np.sin(w) * np.sin(O) + np.cos(w) * np.cos(O) * np.cos(i)])
p = [y.semi_major_axis] + [np.radians(x) for x in (y.inclination, y.arg_periastron, y.pos_ascending_node)]; A1, A2 = TI(*p), TI(p[0], p[1], p[2] + np.pi, p[3] + np.pi); print('\nKepler-1541 astrometry cannot tell front from back: Thiele-Innes A,B,F,G (mas) for the catalogue node', A1.round(5), 'and for node and w both +180 deg', A2.round(5), 'max difference', np.abs(A1 - A2).max(), '; catalogue values', [round(y[c], 5) for c in ('a_thiele_innes', 'b_thiele_innes', 'f_thiele_innes', 'g_thiele_innes')])
