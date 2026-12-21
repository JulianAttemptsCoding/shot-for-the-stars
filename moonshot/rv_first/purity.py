"""How many BD-range m2 sin i (13-80 M_J) objects are true BDs rather than stars seen at low inclination?
Richardson-Lucy deconvolution of the observed m2 sin i histogram (isotropic orbits) into a true-mass histogram, per
subset. purity = true 13-80 M_J count / observed 13-80 M_J count. Assumes equal detectability at fixed m2 sin i
(selection on K cancels in the ratio). Spurious orbits are treated as real here, so purity is that of the model."""
import numpy as np, pandas as pd
d = pd.read_csv('sb1_all_3to10.csv')
edges = np.logspace(np.log10(3), np.log10(20000), 61); mid = np.sqrt(edges[1:] * edges[:-1])
x = np.linspace(0, 1, 20001)[1:]; cosi = x                               # uniform cos i
sini = np.sqrt(1 - cosi ** 2)
K = np.zeros((60, 60))                                                   # K[j, k] = P(obs bin j | true bin k)
for k in range(60):
    m = np.exp(np.random.default_rng(k).uniform(np.log(edges[k]), np.log(edges[k + 1]), 20000)) * sini
    K[:, k] = np.histogram(m, edges)[0] / len(m)
def purity(sub, lab):
    h = np.histogram(sub.m2sini, edges)[0].astype(float); f = np.full(60, h.sum() / 60)
    for _ in range(3000):
        pred = K @ f; f *= K.T @ np.where(pred > 0, h / pred, 0) / K.sum(0)
    bd = (mid > 13) & (mid < 80); obs_bd = h[bd].sum()
    contam = (K[bd][:, ~bd] @ f[~bd]).sum(); true_in_obs = (K[bd][:, bd] @ f[bd]).sum()
    # transiting objects need sin i ~ 1, so the transiting count is ptr * (true BD count in bin) = ptr * f[bd].sum()
    print(f'{lab:28s} N {len(sub):6d} obs m2sini 13-80: {obs_bd:5.0f} | from stars at low i {contam:6.1f} | true BDs (deconvolved) {f[bd].sum():6.1f} | purity {f[bd].sum()/obs_bd:.2f}')
    return f[bd].sum() / obs_bd
PUR = {}
for lab, m in [('P 0.5-2 d', d.period < 2), ('P 2-3 d', (d.period >= 2) & (d.period < 3)), ('P 3-10 d', d.period >= 3), ('P 3-10 d & n_rv >= 20', (d.period >= 3) & (d.rv_n_good_obs_primary >= 20))]:
    PUR[lab] = purity(d[m], lab)
