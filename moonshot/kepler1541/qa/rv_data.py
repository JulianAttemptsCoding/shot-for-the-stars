"""Load the Gaia DR4 epoch RVs of the six systems, with every quality field. No project script is imported.
run directly: compact listing of all epochs folded on the dip ephemeris."""
import numpy as np, pandas as pd, pathlib
W = pathlib.Path(__file__).resolve().parents[2]
SYS = {  # name: (epoch RV file, P, T0 of the dip as written in figure.py [BJD_TDB], source_id)
 'Kepler-1541':    ('kepler1541/data/gaia_dr4_epoch_rv.csv',              8.4069941, 2457934.0865,   2131643641112197888),
 'TOI-5761':       ('wd_candidates/data/toi5761_gaia_epoch_rv.csv',       19.541815, 2459722.31075,  548058859427458688),
 'TOI-5307':       ('wd_rvfirst/epoch_rv_2581395161599229952.csv',        5.29799,   2457943.9564,   2581395161599229952),
 'TOI-6493':       ('wd_rvfirst/epoch_rv_5505926113861515392.csv',        3.066699,  2460007.949,    5505926113861515392),
 'CTOI-290048573': ('wd_rvfirst/epoch_rv_6803255276634099456.csv',        1.483388,  2457938.0130,   6803255276634099456),
 'TIC-238067278':  ('wd_rvfirst/epoch_rv_5504808387274770944.csv',        10.2869,   2459993.870,    5504808387274770944)}
def load(name, raw=False):
    d = pd.read_csv(W / SYS[name][0]); d['valid'] = d.rv_validity_flag.astype(str).str.lower() == 'true'
    d['bjd'] = d.obs_time_rv + 2455197.5
    if raw: return d
    g = d[d.valid & np.isfinite(d.radial_velocity) & (d.radial_velocity_error > 0)]
    return g.reset_index(drop=True)
if __name__ == '__main__':
    for k, (f, p, t0, sid) in SYS.items():
        d = load(k, True); d['ph'] = ((d.bjd - t0) / p) % 1; m = np.isfinite(d.radial_velocity)
        print(f'\n### {k}: {len(d)} transits, {m.sum()} with an RV, {d.valid.sum()} valid, outlier_condition>0 among valid: {(d.valid & (d.rv_outlier_condition.fillna(0) > 0)).sum()}')
        print(' phase  valid reason   RV    err  rawerr mcerr  Pout cond stat  SNR  bjd')
        for _, r in d[m].sort_values('ph').iterrows():
            print(f'{r.ph:6.3f} {str(r.valid):5s} {int(r.rv_invalid_reason):5d} {r.radial_velocity:8.2f} {r.radial_velocity_error:6.2f} {r.raw_radial_velocity_error:6.2f} {r.radial_velocity_mc_error:6.2f} {r.rv_outlier_probability:5.2f} {r.rv_outlier_condition:4.2f} {r.outlier_status:3d} {r.expected_sig_to_noise:5.1f} {r.bjd:.4f}')
