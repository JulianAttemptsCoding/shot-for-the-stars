"""Assemble the brown-dwarf-mass candidate list from every test, by fixed rules (no hand-picking).

Sources of a mass:
  SB1   - Gaia DR4 NSS single-lined orbit at the TOI period (match.py, cls == 'BD', not SB2)
  epoch - phase-locked fit of Gaia DR4 epoch RVs at the TESS ephemeris (fit_epoch_rv.py):
          K_sig > 5, |quad_sig| < 3, m2 < 90 M_J, no NSS orbit match
Phase test (epoch RVs vs TESS transit), in order:
  no epoch RVs | open (ephemeris error > 0.1 in phase) | fails (K_lock < -3 sigma) | marginal (|quad| >= 3 sigma) | pass
Flags (do not remove a candidate, are printed):  chi2 (chi2_red > 2), few (n_rv < 20), oe (|odd-even| > 3 sigma),
  sec (secondary > 3 sigma), lc-sparse (< 3 transits measured). Soft flag: radius (catalogue R_p < 0.65 or > 1.6 R_J).
Writes data/bd_candidates.csv and bd_candidates.md.
"""
import numpy as np, pandas as pd, os

o = pd.read_csv('data/toi_orbits.csv', dtype={'tic': str, 'toi': str})
f = pd.read_csv('data/toi_epoch_rv_fits.csv', dtype={'tic': str, 'toi': str})
lc = pd.read_csv('data/lc_vet.csv', dtype={'tic': str, 'toi': str}) if os.path.exists('data/lc_vet.csv') else pd.DataFrame(columns=['toi'])
xf = pd.read_csv('data/exofop_followup.csv', dtype={'tic': str, 'toi': str}) if os.path.exists('data/exofop_followup.csv') else pd.DataFrame(columns=['toi'])
PUBLISHED = {'852.01': 'published (53.7 M_J)', '2533.01': 'published (74.9 M_J)', '2521.01': 'published (77.5 M_J)',
             '6285.01': 'thesis (87 M_J)', '2836.01': 'Gaia DR4 transit paper'}

sb = o[o.match & (o.cls == 'brown-dwarf-mass') & o.tfop.isin(['PC', 'APC'])]
A = pd.DataFrame(dict(toi=sb.toi, tic=sb.tic, tfop=sb.tfop, P=sb.P_toi, K=sb.k1, K_err=sb.k1_err, m2=sb.m2_mjup, m2_err=sb.m2_err_mjup,
                      rp_re=sb.rp_re, source=sb.solution_type))
ep = f[(f.K_sig > 5) & (f.quad_sig.abs() < 3) & (f.m2_mjup < 90) & ~f.toi.isin(o[o.match].toi) & f.tfop.isin(['PC', 'APC'])]
B = pd.DataFrame(dict(toi=ep.toi, tic=ep.tic, tfop=ep.tfop, P=ep.P, K=ep.K_lock, K_err=ep.K_err, m2=ep.m2_mjup,
                      m2_err=(ep.m2_hi - ep.m2_lo) / 2, rp_re=ep.rp_re, source='epoch'))
c = pd.concat([A, B]).drop_duplicates('toi')
c = c.merge(f[['toi', 'n_rv', 'K_lock', 'K_err', 'K_sig', 'quad_sig', 'chi2_red', 'ephem_phase_err']].rename(columns={'K_err': 'Klock_err'}),
            on='toi', how='left')
c = c.merge(lc.reindex(columns=['toi', 'oe_sig', 'sec_sig', 'n_events', 'note']).rename(columns={'note': 'lc_note'}), on='toi', how='left')
c = c.merge(xf.reindex(columns=['toi', 'n_spec', 'instruments']), on='toi', how='left')
fl = pd.read_csv('data/bd_host_flame.csv', dtype={'toi': str}) if os.path.exists('data/bd_host_flame.csv') else pd.DataFrame(columns=['toi'])
c = c.merge(fl.reindex(columns=['toi', 'mass_flame', 'm2_flame']), on='toi', how='left')

def phase(r):
    if not np.isfinite(r.K_lock): return 'no epoch RVs'
    if r.ephem_phase_err > 0.1: return 'open (ephemeris)'
    if r.K_sig < -3: return 'fails (antiphase)'
    if abs(r.quad_sig) >= 3: return 'marginal (quadrature)'
    return 'pass'
def flags(r):
    fl = []
    if r.chi2_red > 2: fl.append('chi2')
    if r.n_rv < 20: fl.append('few')
    if abs(r.oe_sig) > 3: fl.append('oe')
    if r.sec_sig > 3: fl.append('sec')
    if not (r.n_events >= 3): fl.append('lc-sparse')
    return ','.join(fl)
def soft(r):  # informational only: catalogue R_p is unreliable (TOI-852 b: catalogue 0.57 R_J, published 0.83 R_J)
    rj = r.rp_re / 11.209
    return 'radius' if (rj < 0.65 or rj > 1.6) else ''
c['phase'] = c.apply(phase, axis=1); c['flag'] = c.apply(flags, axis=1); c['soft'] = c.apply(soft, axis=1)
c['lit'] = c.toi.map(PUBLISHED).fillna('none found')
c['new'] = (c.lit == 'none found') & (c.phase != 'fails (antiphase)')
c = c.sort_values('m2')
c.to_csv('data/bd_candidates.csv', index=False)

def row(r):
    sp = '—' if not np.isfinite(r.n_spec) or r.n_spec == 0 else f'{int(r.n_spec)}'
    oe = '—' if not np.isfinite(r.oe_sig) else f'{r.oe_sig:+.1f} / {r.sec_sig:+.1f}'
    return (f'| {r.toi} | {r.tic} | {r.tfop} | {r.P:.4f} | {r.K:.2f} ± {r.K_err:.2f} ({r.source}) | {r.m2:.0f} ± {r.m2_err:.0f} | '
            f'{"—" if not np.isfinite(r.m2_flame) else f"{r.m2_flame:.0f}"} | {r.rp_re / 11.209:.2f} | {r.phase} | {oe} | {", ".join(x for x in [r.flag, r.soft + " (soft)" if r.soft else ""] if x) or "—"} | {sp} | {r.lit} |')
hdr = ('| TOI | TIC | TFOP | P (d) | K (km/s) | m₂ (M_J) | m₂, FLAME M₁ | R_p (R_J) | RV phase vs transit | odd−even / secondary (σ) | flags | ExoFOP spectra | literature |\n'
       '|---|---|---|---|---|---|---|---|---|---|---|---|---|')
open('bd_candidates.md', 'w', encoding='utf-8').write(hdr + '\n' + '\n'.join(row(r) for r in c.itertuples()) + '\n')
good = c[c.new & (c.phase == 'pass') & (c.flag == '')]
print(f'candidates {len(c)} | new (no literature, not antiphase) {c.new.sum()} | new + phase pass + no flags {len(good)}')
print(c[['toi', 'source', 'm2', 'phase', 'flag', 'soft', 'n_spec', 'lit']].to_string(index=False))
