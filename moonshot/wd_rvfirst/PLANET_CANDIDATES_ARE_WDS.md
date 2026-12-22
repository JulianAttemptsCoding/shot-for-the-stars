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
| T_WD from the dip (0.60 Msun DA) | ~4,300 K | ~6,900 K | (WD is more massive) |
| NUV predicted / GALEX | 22.9 [22.3, 23.7] / 22.34 | 19.5 [19.1, 20.1] / 20.06 | - |

**Why white dwarfs:** a normal star as heavy as these companions would be as bright as or brighter than the star we see, and would cause a very
deep eclipse half an orbit later. Neither is seen.

**CTOI 290048573, phase 0.5:** a 0.0125 Rsun white dwarf blocks ~1,100-1,500 ppm of a 0.32-0.36 Rsun star; self-lensing gives back ~430-550.
Net ~700-1,000 expected, 1,605 +- 278 measured (~260 of that may be a baseline bias seen at phases 0.25 and 0.75). Plausible, not settled.
**TOI-5307, phase 0.5:** transit (~390 ppm) and lensing (~400 ppm) nearly cancel, as observed.

**Prior art:** no identifier hits on the web, in 7 related papers' text and source, or in 5 EB/variable catalogues (positive controls passed).
CTOI 290048573.01 was announced as a planet candidate (Feliz et al. 2021, arXiv:2103.05647). Gaia DR4 published both orbits.
TOI-6936 = 2M07515777+1807352 is a **published** white dwarf (Motherway et al. 2026, arXiv:2601.14378): blind recovery, not a discovery.
SIMBAD still down.

**Still needed:** independent stellar parameters, light-curve model with lensing, and a red-optical or UV spectrum. NUV could also be chromospheric.

**Not real:** 3654954878986052224, 3596544698150947456, 5888624566270747648: broad starspot modulation, not dips.
Unvetted: 6220039159250649472, 2750468576430947712 and 389926925322205824 (deepest dip not at conjunction).
