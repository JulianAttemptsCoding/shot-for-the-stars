# Two TESS planet candidates whose dips are eclipsed white dwarfs (22 Dec 2026)

Found blind in the red-dwarf part of the wide search (`search_results_red.csv`: 886 stars, 655 usable, 80% recovery of 3,000 ppm dips;
9 hits against 8 and 5 false alarms, so each hit was vetted one by one with `vet_wd.py`, `followup.py`, `rv_check.py`).

| | **CTOI 290048573.01** | **TOI-5307.01** | TOI-6936.01 (control) |
|---|---|---|---|
| Gaia DR4 | 6803255276634099456 | 2581395161599229952 | 668547707285277440 |
| TIC, distance | 290048573, 56 pc | 369477998, 107 pc | 63082902, 139 pc |
| Star | ~0.38 Msun M dwarf | ~0.66 Msun K/M dwarf | ~0.7 Msun K dwarf |
| Period | 1.483388 d | 5.29799 d | 10.29856 d |
| K1 (km/s) | 115.4 | 66.5 | 73.0 |
| Companion, edge-on | **0.61 Msun, heavier than the star** | **0.65 Msun, about the star's mass** | 1.11 Msun |
| Dip vs RV "companion behind" | -0.0008 +- 0.0020 in phase | 0.0010 +- 0.0020 | 0.0062 +- 0.0014 |
| Dip | 5,625 +- 230 ppm, 51 events, 0.53 h | 3,578 +- 184 ppm, 13 events, 1.5 h | 3,584 +- 197 ppm |
| Phase 0.5 | **1,605 +- 278 ppm** (WD transit?) | -3 +- 201 ppm | 254 +- 194 ppm |
| Both halves of the data | 5,639 / 5,607 | 3,671 / 3,370 | 3,634 / 3,498 |
| Dip on target | yes, 4 sectors, within 3" | yes, 3 sectors, within 4" | yes |
| T_WD from the dip (0.60 Msun DA) | ~4,300 K | ~7,650 K (4-colour, below) | (WD is more massive) |
| GALEX NUV | 22.3 +- 0.4 (star's own chromosphere; the WD is far too cool) | 20.06 (WD predicted 20.4) | - |

**Why white dwarfs:** a normal star as heavy as these companions would be as bright as or brighter than the star we see, and would cause a very
deep eclipse half an orbit later. Neither is seen.

**CTOI 290048573, phase 0.5:** a 0.0125 Rsun white dwarf blocks ~1,100-1,500 ppm of a 0.32-0.36 Rsun star; self-lensing gives back ~430-550.
Net ~700-1,000 expected, 1,605 +- 278 measured (~260 of that may be a baseline bias seen at phases 0.25 and 0.75). **Better measurement (raw flux, local quadratic baselines, `local_dip.py`): SPOC 1,258 +- 271 ppm (31 events), QLP 1,205 +- 266 ppm (50 events); 16 other phases scatter by 237-342 ppm, max 473 and 735.** The two share the same photons. **SUPERSEDED: the ~4.6 sigma quoted from this was too optimistic, see the robustness test at the end of this file.** On this method the main dip is 4,382 +- 269 (SPOC) and 4,478 +- 279 ppm (QLP).
**TOI-5307, phase 0.5:** transit (~390 ppm) and lensing (~400 ppm) nearly cancel, as observed.

**TOI-5307 colours (public ExoFOP files, MuSCAT2, 25 Nov and 11 Dec 2022, uploaded by F. Murgas):** dip depths g 18.6/16.9, r 6.7/6.1,
i 4.0/3.4, z 2.9/3.4 ppt. With Pan-STARRS host magnitudes and the Gaia distance, a 0.65 Msun DA model fits all four bands at
7,660 +- 90 K (chi2 1.9 for 3 dof; `toi5307_sed.py`), the same mass as the velocities give. **The MuSCAT2 report already says "probably a M-dwarf + White
Dwarf binary", so the white-dwarf idea is theirs.** New here: the orbit, the 0.65 Msun mass and the proof. Contact them before publishing.
CTOI 290048573 has no follow-up files or notes on ExoFOP.

**Prior art:** no identifier hits on the web, in 7 related papers' text and source, or in 5 EB/variable catalogues (positive controls passed).
CTOI 290048573.01 was announced as a planet candidate (Feliz et al. 2021, arXiv:2103.05647). Gaia DR4 published both orbits.
TOI-6936 = 2M07515777+1807352 is a **published** white dwarf (Motherway et al. 2026, arXiv:2601.14378): blind recovery, not a discovery.
SIMBAD still down.

**Still needed:** independent stellar parameters, light-curve model with lensing, and a red-optical or UV spectrum. 

**Not real:** 3654954878986052224, 3596544698150947456, 5888624566270747648: broad starspot modulation, not dips.
Unvetted: 6220039159250649472, 2750468576430947712 and 389926925322205824 (deepest dip not at conjunction).

## TOI-6493.01 (TIC 445522339, Gaia DR4 5505926113861515392): a further case, found by `toi_orbits/rescreen_free.py`
- M dwarf (M1 0.56-0.62), 105 pc, G 13.47. Gaia SB1 P 3.0665, e 0.12 +- 0.05. TESS P 3.066699, T0 BTJD 3007.949.
- Epoch RVs (37): companion BEHIND at the dip in all 2,000 bootstraps; K 71.9 (67.8-75.5), M2 about 0.53. Raw chi2r 7.2: one epoch is off by 94 km/s, and removing nothing but adding 12 km/s jitter gives chi2r 2.0 with the same phase.
- Dip 3,200 +- 182 ppm (58 events), on target in 6 sectors; phase 0.5 -124 +- 175 ppm (62 events).
- **MuSCAT4 (Schwarz & Barkaoui, ExoFOP, 2024-10-31): 15.5 / 7.0 / 3.5 / 3.2 ppt in g/r/i/z.** With SkyMapper or APASS host magnitudes, one DA model at the Gaia distance fits: 5,860-6,570 K, chi2 0.2-2.3 (`toi6493_sed.py`; 0.15 mag systematic assumed, so chi2 is only a loose test).
- Prior art: arXiv:2607.23781 notes the transit is strongly chromatic but, per a search summary, does not say what the object is (paper not read in full). Not in 5 EB catalogues. SIMBAD not checked (down). Credit the observers and contact them first.

## Rejected in the same re-screen (56 reversed-timing TOIs/CTOIs vetted, `rescreen_vet.csv`)
- TOI-5200.01, 5372.01, 5497.01, 6566.01, 6548.01: dips on F/G stars would need very hot white dwarfs (32,000-67,000 K for the first four), far brighter in the UV than GALEX sees (e.g. TOI-5200 FUV 21.8 against 16.2 predicted). Likely grazing or eccentric EBs showing one eclipse.
- TOI-1149.01, 3728.01: hot or evolved primaries, e 0.16 and 0.12. Not white-dwarf cases on this evidence. The rest are eccentric, show both eclipses, or have no significant dip.

## CTOI 290048573: robustness of the phase-0.5 dip, and joint fit (`phase5_robust.py`, `joint_double.py`)
- Six choices of core width and baseline length, 36-44 off-eclipse phases each as the null. SPOC: 1,135-2,035 ppm, 3.0-6.1 null-sd. QLP: 669-1,054 ppm, 1.2-3.3 null-sd. Same photons, so not independent.
  **Status: tentative.** Always a dip, but its depth is uncertain by a factor of ~2-3.
- Joint fit (both eclipses, K1, self-lensing, limb darkening, exposure smearing; M1 and R1 have priors): R2 = 0.016-0.018 Rsun (SPOC, three baselines), 0.013 (QLP); 68% ranges span 0.0117-0.0198.
  M2 0.61 +- 0.03, b about 0.66 (driven by the dip duration and the R1 prior). A cool 0.61 Msun white dwarf should have about 0.0125 Rsun: QLP agrees, SPOC is ~2 sigma high.
- Injection: adding a second 0.0125 Rsun transit raises the SPOC depth by 955 ppm (1,618 to 2,573), as the model predicts.
- The white-dwarf identification does not rest on this dip: it rests on the reversed timing, M2 > M1 with no light seen, and the flat 0.5% occultation.

## Same robustness test on the other systems (`robust_all.py`, 12 variants each)
- TOI-5307: dip 3,316-3,662 ppm; phase 0.5 -168 to +50 ppm. TOI-6493: 3,242-3,522; -668 to +55 (a 2-sigma brightening in two variants with the shortest baseline only).
  TOI-5761: 3,863-4,441; -103 to +264. No significant dip at phase 0.5 in any variant.
