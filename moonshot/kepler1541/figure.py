"""Figure for the note: one row per system. (a) Gaia DR4 epoch RVs folded on the photometric ephemeris
(phase 0 = the observed dip) with a circular fit; (b) photometry folded at phase 0; (c) at phase 0.5.
Rows: Kepler-1541 (Kepler PDCSAP), CTOI 290048573.01 and TIC 238067278 (TESS QLP).
The six-system version of 22 Dec is in the git history."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
L = '../../.moonshot-local/single/'
rows = [dict(name='Kepler-1541', rv='data/gaia_dr4_epoch_rv.csv', P=8.4069941, T0=2457934.0865, lc=L + 'k1541_lc.npy', toff=2454833, dur=1.866, binh=0.5, ylim=(-260, 120), hw=8),
        dict(name='CTOI 290048573.01', rv='../wd_rvfirst/epoch_rv_6803255276634099456.csv', P=1.483388, T0=2457938.0130, lc=L + 'ctoi290048573_lc.npy', toff=2457000, dur=0.53, binh=0.13, ylim=(-7500, 2000), hw=2),
        dict(name='TIC 238067278', rv='../wd_rvfirst/epoch_rv_5504808387274770944.csv', P=10.2869, T0=2459993.870, lc=L + 'tic238067278_lc.npy', toff=2457000, dur=2.9, binh=0.5, ylim=(-2300, 900), hw=9)]
plt.rcParams.update({'font.size': 8.5, 'axes.linewidth': .6, 'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True, 'pdf.fonttype': 42})
fig = plt.figure(figsize=(4.9, 5.6)); G = fig.add_gridspec(3, 5, width_ratios=[1.25, .62, 1, .07, 1], wspace=0, hspace=.33, left=.115, right=.985, top=.965, bottom=.07)
AX = [[fig.add_subplot(G[i, j]) for j in (0, 2, 4)] for i in range(3)]   # drawn at 4.9 in, printed at 11.5 cm
for ax, R in zip(AX, rows):
    e_ = pd.read_csv(R['rv'])
    ok = (e_.rv_validity_flag.astype(str).str.lower()=='true') & np.isfinite(e_.radial_velocity) & (e_.radial_velocity_error>0) & (e_.rv_outlier_condition.fillna(0)==0)
    g = e_[ok]; t = g.obs_time_rv.values + 2455197.5; v = g.radial_velocity.values; s = g.radial_velocity_error.values
    ph = ((t - R.get('T0rv', R['T0'])) / R.get('Prv', R['P'])) % 1
    A = np.vstack([np.ones_like(t), np.sin(2*np.pi*ph), np.cos(2*np.pi*ph)]).T; c = np.linalg.lstsq(A/s[:, None], v/s, rcond=None)[0]
    for k in (0, 1): ax[0].errorbar(ph + k, v, s, fmt='o', ms=2.5, color='#257de0', ecolor='#9ec3ef', lw=.8)
    x = np.linspace(0, 2, 400); ax[0].plot(x, c[0] + c[1]*np.sin(2*np.pi*x) + c[2]*np.cos(2*np.pi*x), color='#333333', lw=1)
    ax[0].axhline(c[0], color='#bbbbbb', lw=0.8, ls=':')
    for xv in (0, 0.5, 1, 1.5): ax[0].axvline(xv, color='#999999', lw=0.8, ls='--')
    ax[0].set_xlim(0, 2); ax[0].set_ylabel('velocity (km s$^{-1}$)', labelpad=1)
    ax[0].set_title(R['name'], fontsize=8.5, loc='left', pad=4)
    lc = np.load(R['lc']); tt, ff = lc[:, 0] + R['toff'], lc[:, 1]
    for a, c0, title in [(ax[1], 0.0, ''), (ax[2], 0.5, '')]:
        d = (((((tt - R['T0'])/R['P']) - c0) + 0.5) % 1 - 0.5)*R['P']*24; m = np.abs(d) < R['hw']
        bins = np.arange(-R['hw'], R['hw'] + 0.01, R['binh']); idx = np.digitize(d[m], bins)
        xb = 0.5*(bins[1:] + bins[:-1]); n = np.array([(idx == i).sum() for i in range(1, len(bins))])
        yb = np.array([np.mean(ff[m][idx == i]) if n[i-1] else np.nan for i in range(1, len(bins))])
        eb = np.array([np.std(ff[m][idx == i])/np.sqrt(n[i-1]) if n[i-1] > 1 else np.nan for i in range(1, len(bins))])
        base = np.nanmedian(yb[np.abs(xb) > R['dur']]); a.errorbar(xb, 1e6*(yb - base), 1e6*eb, fmt='o', ms=2.5, color='#257de0', ecolor='#9ec3ef', lw=.8)
        a.axhline(0, color='#bbbbbb', lw=0.8, ls=':'); a.axvspan(-R['dur']/2, R['dur']/2, color='#eeeeee', zorder=0)
        a.set_ylim(*R['ylim']); a.set_xlim(-R['hw'] * 1.05, R['hw'] * 1.05); a.set_xticks([-1, 0, 1] if R['hw'] < 5 else [-5, 0, 5])
    ax[1].set_ylabel('relative flux (ppm)', labelpad=1); ax[2].set_yticklabels([])
for a in AX[-1][1:]: a.set_xlabel('hours', labelpad=2)
AX[-1][0].set_xlabel('orbital phase', labelpad=2)
for i in range(3):
    for j in range(3): AX[i][j].text(.05, .06, '(' + 'abc'[j] + ')', transform=AX[i][j].transAxes, fontsize=8.5)
fig.savefig('kepler1541.png', dpi=200); fig.savefig('kepler1541.pdf')
