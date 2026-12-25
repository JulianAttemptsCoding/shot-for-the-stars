"""Control stars for holdout_rv.py: dwarfs with P < 2 d and m2 sin i > 150 M_J that also have many valid velocities the pipeline left out.
Chosen before downloading any of their epochs: un-rescaled significance > 15 (orbits that are certainly real), at least 6 unused primary velocities, fainter than G = 12, lowest K first (closest to the brown-dwarf-range orbits). usage: holdout_controls.py sample.csv ids_out.csv [n]"""
import sys, pandas as pd
G = pd.read_csv(sys.argv[1]).drop_duplicates('source_id'); n = int(sys.argv[3]) if len(sys.argv) > 3 else 40
q = G[(G.significance > 10) & G.period.between(.5, 2) & (G.m2sini > 150) & (G.rv_n_obs_primary - G.n >= 6) & (G.phot_g_mean_mag > 12) & (G.sig0 > 15)].sort_values('K'); q.head(n)[['source_id', 'm2sini', 'K', 'n', 'rv_n_obs_primary', 'phot_g_mean_mag', 'sig0']].round(2).to_csv(sys.argv[2], index=False)
print('eligible', len(q), '| taken', min(n, len(q)), '| K', q.head(n).K.min().round(1), '-', q.head(n).K.max().round(1), '| median sig0', q.head(n).sig0.median().round(1), '| used/primary', (q.head(n).n / q.head(n).rv_n_obs_primary).median().round(2))
