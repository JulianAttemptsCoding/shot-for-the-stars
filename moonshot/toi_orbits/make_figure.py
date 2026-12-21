"""Figure: companion mass from Gaia DR4 spectroscopic orbits vs orbital period, for the TOIs whose
Gaia orbit matches the transit period. Colour = TFOP disposition (fixed slot order)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
m = pd.read_csv('data/toi_orbits.csv'); m = m[m.match & m.m2_mjup.notna() & ~m.solution_type.str.contains('SB2')]
groups = [('Unconfirmed (PC, APC)', m.tfop.isin(['PC', 'APC']), '#257de0', 'o'),
          ('Confirmed (KP, CP)', m.tfop.isin(['KP', 'CP']), '#f47230', 's'),
          ('False positive (FP)', m.tfop.eq('FP'), '#00b894', '^')]
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': '#9c9c9c', 'axes.labelcolor': '#333333', 'xtick.color': '#555555', 'ytick.color': '#555555'})
fig, ax = plt.subplots(figsize=(6.4, 4.2), dpi=200)
for y, txt in [(13, '13 M$_J$'), (80, '80 M$_J$')]:
    ax.axhline(y, color='#bbbbbb', lw=1, ls='--', zorder=0); ax.text(105, y, txt, va='center', ha='left', fontsize=8, color='#555555')
for lab, sel, col, mk in groups:
    d = m[sel]
    ax.errorbar(d.P_gaia, d.m2_mjup, yerr=d.m2_err_mjup, fmt='none', ecolor=col, alpha=0.35, lw=0.8, zorder=1)
    ax.scatter(d.P_gaia, d.m2_mjup, s=26, c=col, marker=mk, edgecolors='white', linewidths=0.8, label=f'{lab}: {len(d)}', zorder=2)
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(0.3, 100); ax.set_ylim(1, 3000)
ax.set_xlabel('Orbital period (days)'); ax.set_ylabel('Companion mass, $i = 90^\\circ$ (M$_J$)')
ax.text(0.33, 30, 'brown-dwarf\nmass', fontsize=8, color='#555555', va='center')
ax.text(0.33, 4, 'planet mass', fontsize=8, color='#555555', va='center')
ax.text(0.33, 400, 'stellar mass', fontsize=8, color='#555555', va='center')
ax.grid(True, which='major', color='#eeeeee', lw=0.6); ax.set_axisbelow(True)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
ax.legend(loc='lower right', frameon=False, fontsize=8)
fig.tight_layout(); fig.savefig('toi_orbits.png'); print('saved', len(m))
