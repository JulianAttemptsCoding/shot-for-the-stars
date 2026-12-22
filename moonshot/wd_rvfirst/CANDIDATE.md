# TIC 238067278: a G dwarf with an eclipsed ~0.6 Msun white dwarf in a 10.29 d orbit (candidate, strong)

Gaia DR4 5504808387274770944, 2MASS J06571107-5154366, G = 11.89, 291 pc. Not a TOI or CTOI.

| Check | Result |
|---|---|
| Gaia DR4 epoch RVs (35), period fixed to TESS | K1 = 42.3 +- 0.6 km/s, chi2r 1.2; companion BEHIND the star at the dip (offset 0.012 in phase) |
| Period from RVs alone | 10.287 d |
| TESS dip (32 events) | P = 10.2869 d, T0 = BTJD 2993.870, 2.9 h |
| Held-out test | ephemeris from data after BTJD 2900; earlier data z = 9.8, against at most 5.1 at 30 other phases |
| Dip at companion-in-front | none (-83 ppm in the first follow-up, phase-scan scatter 90) |
| Which star dims | the target, not the G = 11.7 star 30" away: 1543 +- 63 ppm in 9 sectors of difference images |
| Companion mass | 0.60 +- 0.02 Msun (host 1.03 +- 0.06 assumed from Gaia FLAME) |
| GALEX | FUV 17.66 +- 0.05, 0.35" away, single 112 s AIS exposure |
| Temperature, 0.60 Msun DA models | 18,100 (17,300-18,900) K from the dip; 19,100 (18,200-20,000) K from FUV: agree within 1 sigma (corrected 22 Dec: an earlier version read the wrong model column) |

**Why not a normal star:** the orbit is near-circular and seen edge-on, so a 0.6 Msun dwarf would cause a >1% eclipse when in front.
None is seen.

**Caveats:** DA atmosphere, no spectrum, TESS band approximated by Cousins I, extinction uncertain. Small
odd/even and sector-to-sector depth differences are within ~2 sigma. Two QLP events are outliers.

**Prior art (22 Dec 2026):** no web hit for the identifiers. Not in the TESS EB (Prsa+22), Gaia DR3 EB, TESS Ten Thousand or
OBAF EB catalogues; a known entry was retrieved from each as a control (`tools/eb_catalogs.py`; Gaia EB by source ID). SIMBAD (mirror, 22 Dec) knows it only as a Gaia spectroscopic binary. The WD+FGK UV-excess sample of arXiv:2609.25216 (<350 pc, table
not yet public) probably lists this star as a UV-excess candidate, and Gaia published the orbit. The new part would be
the eclipse and the combined identification. Motherway+2026 (arXiv:2601.14378) is a different 10.3 d system (1.08 Msun, 4,400 K star).

**UV cross-check:** its FUV flux predicts a 1,640-1,670 ppm dip (0.60 Msun DA); 1,528-1,543 ppm is observed.

Scripts: `followup.py`, `rv_5504808387274770944.py`, `shape.py`, `locate_dip.py`, `joint_da.py` (`wd_temperature.py` and
`joint.py` are superseded blackbody versions).

## Robustness test (22 Dec, `robust_238067278.py`)
- 36 variants (2 core widths x 3 baselines x 2 polynomial orders x 3 quality cuts), 42 off-eclipse phases each as the null. Quality cut uses out-of-dip noise only.
- Dip: 1,504-1,826 ppm, 10.8-15.6 null-sd, 30 events. T from the dip: 17,800-20,200 K (0.60 Msun DA), against 19,100 K from the FUV.
- Phase 0.5: -86 to +91 ppm, errors 108-202. **The -349 +- 182 ppm "brightening" quoted earlier is not reproduced and should not be used.**
- Without a quality cut two scattered-light events (51,593 and 7,203 ppm) dominate the mean.
