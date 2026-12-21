"""Blue-excess test for hot white-dwarf companions with Gaia DR3 XP spectra: target / median of matched single K dwarfs
(same BP-RP +-0.014, M_G 5.55-5.9, RUWE < 1.15, non_single_star = 0), each normalised at 600-700 nm.
Excess = mean ratio - 1 in 340-400 nm and 400-450 nm, significance from the control distribution (leave-one-out)."""
import numpy as np, pandas as pd, warnings, os
warnings.filterwarnings('ignore')
from gaiaxpy import calibrate
ids = list(pd.read_csv('targets_dr3.csv').source_id.astype(str)) + list(pd.read_csv('controls_dr3.csv').source_id.astype(str))[:60]
D = '../../.moonshot-local/xp_parts'; os.makedirs(D, exist_ok=True); parts = []
for k in range(0, len(ids), 15):                      # small batches, cached on disk (resumable, low memory)
    p = f'{D}/part{k:03d}.pkl'
    if not os.path.exists(p):
        sp, wl = calibrate(ids[k:k + 15], sampling=np.arange(336, 1021, 2), save_file=False, release='dr3')
        pd.to_pickle((sp[['source_id', 'flux']], wl), p); del sp
    sp, wl = pd.read_pickle(p); parts.append(sp)
spec = pd.concat(parts, ignore_index=True)
F = np.vstack(spec.flux.values); sid = spec.source_id.astype(str).values
norm = F[:, (wl >= 600) & (wl <= 700)].mean(axis=1, keepdims=True); R = F / norm
tg = {'548058859427458688': 'TOI-5761 (predicted hot WD, 15,000 K)', '2131643641112197888': 'Kepler-1541 (cool WD, 4,700 K: null test)'}
ctrl = ~np.isin(sid, list(tg)); med = np.median(R[ctrl], axis=0)
bands = {'340-400 nm': (wl >= 340) & (wl < 400), '400-450 nm': (wl >= 400) & (wl < 450), '450-500 nm': (wl >= 450) & (wl < 500), '800-1000 nm': (wl >= 800) & (wl <= 1000)}
cx = {k: np.array([(R[i, m] / np.median(R[np.where(ctrl)[0][np.where(ctrl)[0] != i]][:, m], axis=0)).mean() - 1 for i in np.where(ctrl)[0]]) for k, m in bands.items()}
print(f'controls {ctrl.sum()}')
for s, lab in tg.items():
    i = np.where(sid == s)[0][0]
    out = []
    for k, m in bands.items():
        ex = (R[i, m] / med[m]).mean() - 1; c = cx[k]
        out.append(f'{k}: {ex*100:+.2f}% (controls {np.median(c)*100:+.2f} ± {1.4826*np.median(np.abs(c-np.median(c)))*100:.2f}%, rank {np.mean(c < ex)*100:.0f}th pct)')
    print(lab); [print('   ', o) for o in out]
np.save('../../.moonshot-local/xp_ratio.npy', np.vstack([wl, R[sid == '548058859427458688'][0] / med, R[sid == '2131643641112197888'][0] / med, np.percentile(R[ctrl] / med, 16, axis=0), np.percentile(R[ctrl] / med, 84, axis=0)]))
