"""Two panels: (a) Gaia DR4 epoch RVs folded on the Kepler ephemeris (phase 0 = Kepler event) with the best
circular model; (b) Kepler PDCSAP photometry folded at phase 0 and at phase 0.5, binned to 30 min."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
P, Tk = 8.4069941, 2457934.0865
e_ = pd.read_csv('data/gaia_dr4_epoch_rv.csv')
ok = (e_.rv_validity_flag.astype(str).str.lower()=='true') & np.isfinite(e_.radial_velocity) & (e_.radial_velocity_error>0) & (e_.rv_outlier_condition.fillna(0)==0)
g = e_[ok]; t = g.obs_time_rv.values + 2455197.5; v = g.radial_velocity.values; s = g.radial_velocity_error.values
ph = ((t - Tk)/P) % 1
A = np.vstack([np.ones_like(t), np.sin(2*np.pi*ph), np.cos(2*np.pi*ph)]).T; c = np.linalg.lstsq(A/s[:, None], v/s, rcond=None)[0]
lc = np.load('../../.moonshot-local/single/k1541_lc.npy'); tt, ff = lc[:, 0] + 2454833, lc[:, 1]
fig, ax = plt.subplots(1, 3, figsize=(11, 3.4), gridspec_kw=dict(width_ratios=[1.4, 1, 1]))
for k in (0, 1):
    ax[0].errorbar(ph + k, v, s, fmt='o', ms=5, color='#257de0', ecolor='#9ec3ef', lw=1)
x = np.linspace(0, 2, 400); ax[0].plot(x, c[0] + c[1]*np.sin(2*np.pi*x) + c[2]*np.cos(2*np.pi*x), color='#333333', lw=1.5)
ax[0].axhline(c[0], color='#bbbbbb', lw=0.8, ls=':')
for xv, lab in [(0, 'Kepler event'), (1, ''), (0.5, 'other\nconjunction'), (1.5, '')]:
    ax[0].axvline(xv, color='#999999', lw=0.8, ls='--')
    if lab: ax[0].text(xv + 0.02, c[0] - 40, lab, fontsize=8, color='#555555', va='top')
ax[0].set_xlim(0, 2); ax[0].set_xlabel('orbital phase (0 = Kepler event)'); ax[0].set_ylabel('Gaia RVS radial velocity (km/s)')
ax[0].set_title('a) RV rises through γ at phase 0: the star is on the\nnear side, in front of its companion, at the Kepler event', fontsize=9, loc='left')
for a, c0, title in [(ax[1], 0.0, 'b) phase 0: white dwarf occulted'), (ax[2], 0.5, 'c) phase 0.5: white dwarf transit')]:
    d = (((((tt - Tk)/P) - c0) + 0.5) % 1 - 0.5)*P*24; m = np.abs(d) < 8
    bins = np.arange(-8, 8.01, 0.5); idx = np.digitize(d[m], bins)
    xb = 0.5*(bins[1:] + bins[:-1]); yb = np.array([np.mean(ff[m][idx == i]) for i in range(1, len(bins))])
    eb = np.array([np.std(ff[m][idx == i])/np.sqrt((idx == i).sum()) for i in range(1, len(bins))])
    base = np.median(yb[np.abs(xb) > 2]); a.errorbar(xb, 1e6*(yb - base), 1e6*eb, fmt='o', ms=4, color='#257de0', ecolor='#9ec3ef')
    a.axhline(0, color='#bbbbbb', lw=0.8, ls=':'); a.axvspan(-0.93, 0.93, color='#eeeeee', zorder=0)
    a.set_ylim(-260, 120); a.set_xlabel('hours from conjunction'); a.set_title(title, fontsize=9, loc='left')
ax[1].set_ylabel('relative flux (ppm)')
fig.tight_layout(); fig.savefig('kepler1541.png', dpi=150)
