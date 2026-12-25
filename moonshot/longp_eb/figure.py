"""Figure and final table of paper 2 from the joint fits (qa/fit_joint.py, run 'ref').
usage: figure.py            -> longp_eb.png, final_joint.csv, and the comparison with the 5 Gyr isochrone of Baraffe et al. 2015"""
import os, re, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); L = H + '/../../.moonshot-local/longp_fit/'
T = [t for t in (46744354, 389013422, 466336052, 34308477, 115944079, 67669587, 198362901, 149847663) if os.path.exists(L + f'fit_{t}.npz')]
B = open(H + '/../../.moonshot-local/bhac.txt').read(); b = re.split(r'!\s+t \(Gyr\) =\s+', B)[1:]; b = min(b, key=lambda q: abs(float(q.split()[0]) - 5)); iso = np.array([[float(v) for v in l.split()] for l in b.splitlines() if re.match(r'^\s*[01]\.\d+\s', l) and len(l.split()) >= 9])
fig, ax = plt.subplots(3, 4, figsize=(11, 7.8), gridspec_kw=dict(height_ratios=[1, 1, 1.5])); rows = []; C = '#257de0'
for a, t in zip(ax[:2].flat, T):
    z = np.load(L + f'fit_{t}.npz'); r = pd.read_csv(L + f'fit_{t}.csv').iloc[0]; Tc, P = z['p'][0], z['p'][1]; first = True
    for i, lab in enumerate(z['lab']):
        if 'sec' in lab: continue
        m = z['ev'] == i; x = z['t'][m]; n = np.round((x.mean() - Tc) / P); d = (x - Tc - n * P) * 24; e = np.abs(d) > 8 if (np.abs(d) > 8).sum() > 5 else np.abs(d) > 5; c = np.median(z['mod'][m][e]); o = np.argsort(d)
        a.plot(d, z['y'][m] / c, '.', ms=2.5, color='#9ec3ef'); a.plot(d[o], z['mod'][m][o] / c, '-', lw=1, color='#333333') if first else None; first = False
    a.set_title(f'TIC {t}', fontsize=9, loc='left'); a.set_xlim(-9, 9); a.tick_params(labelsize=8)
    S, D = z['S'], z['d']; m2, r2 = D[:, 0], S[:, 2] * S[:, 8]; x = r2 / np.interp(m2, iso[:, 0], iso[:, 4]) - 1
    rows.append(dict(tic=t, P=r.P, T0=2457000 + r.T0, N=r.N_prim, N_sec=r.N_sec, K=r.K, K_e=r.K_e, e=r.e, e_e=r.e_e, M1=r.M1, M1_e=r.M1_e, R1=r.R1, R1_e=r.R1_e, M2=np.median(m2), M2_e=m2.std(), R2=np.median(r2), R2_e=r2.std(), excess=100 * np.median(x), excess_e=100 * x.std(), rho=np.corrcoef(m2, r2)[0, 1]))
R = pd.DataFrame(rows); R.to_csv(H + '/final_joint.csv', index=False, float_format='%.10g'); print(R.round(4).to_string(index=False))
w = 1 / R.excess_e**2; mu = (w * R.excess).sum() / w.sum(); chi = (w * (R.excess - mu)**2).sum(); print(f'weighted mean radius excess {mu:.1f} +- {w.sum()**-.5:.1f}% , chi2 around the mean {chi:.1f} for {len(R)} stars; unweighted {R.excess.mean():.1f} +- {R.excess.std() / len(R)**.5:.1f}%')
for a in ax[:, 0]: a.set_ylabel('relative flux')
for a in ax[1]: a.set_xlabel('hours from mid-eclipse')
for a in ax[2]: a.remove()
a = fig.add_subplot(ax[0, 0].get_gridspec()[2, :]); m = iso[:, 0] < .62; a.plot(iso[m, 0], iso[m, 4], color='#333333', lw=1.5); a.errorbar(R.M2, R.R2, R.R2_e, R.M2_e, fmt='o', ms=6, color=C, ecolor='#9ec3ef'); a.set_xlim(.2, .56); a.set_ylim(.2, .54)
a.text(.505, .505, 'Baraffe et al. (2015), 5 Gyr', ha='right', fontsize=9, color='#333333'); a.set_xlabel('companion mass (M$_\\odot$)'); a.set_ylabel('companion radius (R$_\\odot$)')
off = {46744354: (-8, 8), 389013422: (10, -12), 466336052: (-10, 10), 34308477: (10, 6)}
for r in R.itertuples(): a.annotate(f'{int(r.tic)}', (r.M2, r.R2), xytext=off.get(r.tic, (8, -12)), textcoords='offset points', fontsize=8, color='#444444', ha='right' if off.get(r.tic, (8, 0))[0] < 0 else 'left')
fig.tight_layout(); fig.savefig(H + '/longp_eb.png', dpi=150)
# secondary eclipses
f2, bx = plt.subplots(1, 2, figsize=(10, 3))
k = 0
for t in T:
    z = np.load(L + f'fit_{t}.npz'); s = [i for i, l in enumerate(z['lab']) if 'sec' in l]
    if not s or k > 1: continue
    for i in s:
        m = z['ev'] == i; x = z['t'][m]; c = np.percentile(z['mod'][m], 90); bx[k].plot((x - x.mean()) * 24, z['y'][m] / c, '.', ms=3, label=z['lab'][i]); bx[k].plot((x - x.mean()) * 24, z['mod'][m] / c, 'k-', lw=.8)
    bx[k].set_title(f'{t} secondary'); bx[k].legend(fontsize=7); k += 1
f2.savefig(L + 'sec.png', dpi=80)
