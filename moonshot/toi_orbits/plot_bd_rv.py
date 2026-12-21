"""Gaia DR4 epoch RVs folded on the TESS ephemeris for the 15 new brown-dwarf candidates and one published control.
Phase 0 = mid-transit; a transiting companion predicts v = gamma - K sin(2 pi phase) (curve). -> bd_rv_phase.png"""
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
c = pd.read_csv('data/bd_candidates.csv', dtype={'toi': str, 'tic': str})
pick = list(c[c.new & (c.phase == 'pass') & c.flag.isna()].toi) + ['852.01']
f = pd.read_csv('data/toi_epoch_rv_fits.csv', dtype={'toi': str, 'gaia': str}).set_index('toi')
toi = pd.read_csv('../gaia_transits/data/toi.txt', sep='|', dtype=str).set_index('TOI')
e = pd.read_csv('data/epoch_rv.csv.gz', dtype={'source_id': str}, low_memory=False)
e = e[(e.rv_validity_flag.astype(str).str.lower() == 'true') & (e.rv_outlier_condition.fillna(0) == 0) & (e.radial_velocity_error > 0)]
plt.rcParams.update({'font.size': 8, 'axes.edgecolor': '#9c9c9c', 'xtick.color': '#555555', 'ytick.color': '#555555'})
fig, axs = plt.subplots(4, 4, figsize=(10, 9), sharex=True)
for ax, t in zip(axs.flat, pick):
    r = f.loc[t]; g = e[e.source_id == r.gaia]
    P = float(toi.loc[t, 'Period (days)']); T0 = float(toi.loc[t, 'Epoch (BJD)'])
    tt = g.obs_time_rv.values + 2455197.5; ph = ((tt - T0) / P) % 1
    gam = np.average(g.radial_velocity + r.K_lock * np.sin(2 * np.pi * ph), weights=1 / g.radial_velocity_error ** 2)
    ax.errorbar(ph, g.radial_velocity - gam, yerr=g.radial_velocity_error, fmt='o', ms=3.5, color='#257de0', ecolor='#9ec3ef', elinewidth=0.8, mec='white', mew=0.5)
    x = np.linspace(0, 1, 200); ax.plot(x, -r.K_lock * np.sin(2 * np.pi * x), color='#333333', lw=1.5)
    ax.axvline(0.5, color='#dddddd', lw=0.8, zorder=0); ax.axhline(0, color='#dddddd', lw=0.8, zorder=0)
    lab = 'control' if t == '852.01' else 'candidate'
    ax.set_title(f'TOI-{t[:-3]}  K={r.K_lock:.1f}±{r.K_err:.1f} km/s  ({lab})', fontsize=8, color='#333333')
for ax in axs.flat[len(pick):]: ax.axis('off')
for ax in axs[-1]: ax.set_xlabel('phase (0 = mid-transit)')
for ax in axs[:, 0]: ax.set_ylabel('RV − γ (km/s)')
fig.suptitle('Gaia DR4 epoch radial velocities folded on the TESS transit ephemeris', fontsize=10, color='#333333')
fig.tight_layout(); fig.savefig('bd_rv_phase.png', dpi=150); print('panels', len(pick))
