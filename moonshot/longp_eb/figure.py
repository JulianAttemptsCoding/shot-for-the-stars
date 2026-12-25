"""Figure and final table of paper 2 from the joint fits (qa/fit_joint.py, run 'ref').
usage: figure.py            -> longp_eb.png, final_joint.csv, and the comparison with the 5 Gyr isochrone of Baraffe et al. 2015"""
import os, re, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); L = H + '/../../.moonshot-local/longp_fit/'
T = [t for t in (46744354, 389013422, 466336052, 34308477, 115944079, 67669587, 198362901, 149847663) if os.path.exists(L + f'fit_{t}.npz')]
B = open(H + '/../../.moonshot-local/bhac.txt').read(); b = re.split(r'!\s+t \(Gyr\) =\s+', B)[1:]; b = min(b, key=lambda q: abs(float(q.split()[0]) - 5)); iso = np.array([[float(v) for v in l.split()] for l in b.splitlines() if re.match(r'^\s*[01]\.\d+\s', l) and len(l.split()) >= 9])
plt.rcParams.update({'font.size': 8.5, 'axes.linewidth': .6, 'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True, 'pdf.fonttype': 42})
fig = plt.figure(figsize=(4.9, 6.3)); G = fig.add_gridspec(2, 1, height_ratios=[1.75, 1], hspace=.17, left=.115, right=.985, top=.99, bottom=.06); g = G[0].subgridspec(4, 2, hspace=.08, wspace=.24); ax = np.array([[fig.add_subplot(g[i, j]) for j in (0, 1)] for i in range(4)]); rows = []; C = '#257de0'
for a, t in zip(ax.flat, T):
    z = np.load(L + f'fit_{t}.npz'); r = pd.read_csv(L + f'fit_{t}.csv').iloc[0]; Tc, P = z['p'][0], z['p'][1]; first = True
    for i, lab in enumerate(z['lab']):
        if 'sec' in lab: continue
        m = z['ev'] == i; x = z['t'][m]; n = np.round((x.mean() - Tc) / P); d = (x - Tc - n * P) * 24; e = np.abs(d) > 8 if (np.abs(d) > 8).sum() > 5 else np.abs(d) > 5; c = np.median(z['mod'][m][e]); o = np.argsort(d)
        a.plot(d, z['y'][m] / c, '.', ms=1.8, color='#9ec3ef'); a.plot(d[o], z['mod'][m][o] / c, '-', lw=.8, color='#333333', zorder=3) if first else None; first = False
    a.text(.03, .09, f'({chr(97 + T.index(t))})', transform=a.transAxes, fontsize=8.5); a.set_xlim(-9, 9)
    S, D = z['S'], z['d']; m2, r2 = D[:, 0], S[:, 2] * S[:, 8]; x = r2 / np.interp(m2, iso[:, 0], iso[:, 4]) - 1
    rows.append(dict(tic=t, P=r.P, T0=2457000 + r.T0, N=r.N_prim, N_sec=r.N_sec, K=r.K, K_e=r.K_e, e=r.e, e_e=r.e_e, M1=r.M1, M1_e=r.M1_e, R1=r.R1, R1_e=r.R1_e, M2=np.median(m2), M2_e=m2.std(), R2=np.median(r2), R2_e=r2.std(), excess=100 * np.median(x), excess_e=100 * x.std(), rho=np.corrcoef(m2, r2)[0, 1]))
R = pd.DataFrame(rows); R.to_csv(H + '/final_joint.csv', index=False, float_format='%.10g'); print(R.round(4).to_string(index=False))
w = 1 / R.excess_e**2; mu = (w * R.excess).sum() / w.sum(); chi = (w * (R.excess - mu)**2).sum(); print(f'weighted mean radius excess {mu:.1f} +- {w.sum()**-.5:.1f}% , chi2 around the mean {chi:.1f} for {len(R)} stars; unweighted {R.excess.mean():.1f} +- {R.excess.std() / len(R)**.5:.1f}%')
for a in ax[:4, 0]: a.set_ylabel('rel. flux', labelpad=2)
for a in ax[:3].flat: a.set_xticklabels([])
for a in ax[3]: a.set_xlabel('hours from mid-eclipse', labelpad=2)
a = fig.add_subplot(G[1]); m = iso[:, 0] < .62; a.plot(iso[m, 0], iso[m, 4], color='#333333', lw=1); a.errorbar(R.M2, R.R2, R.R2_e, R.M2_e, fmt='o', ms=4, lw=.8, color=C, ecolor='#9ec3ef'); a.set_xlim(.2, .56); a.set_ylim(.2, .54); a.set_yticks([.25, .3, .35, .4, .45, .5])
a.text(.505, .505, 'Baraffe et al. (2015), 5 Gyr', ha='right', fontsize=8.5, color='#333333'); a.set_xlabel('companion mass (M$_\\odot$)'); a.set_ylabel('companion radius (R$_\\odot$)')
off = {'b': (5, -11), 'c': (-6, 5), 'd': (4, 5), 'a': (-6, 5)}
for r in R.itertuples(): q = chr(97 + T.index(int(r.tic))); o = off.get(q, (5, -11)); a.annotate(q, (r.M2, r.R2), xytext=o, textcoords='offset points', fontsize=8.5, color='#333333', ha='right' if o[0] < 0 else 'left')
fig.savefig(H + '/longp_eb.png', dpi=200); fig.savefig(H + '/longp_eb.pdf')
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
