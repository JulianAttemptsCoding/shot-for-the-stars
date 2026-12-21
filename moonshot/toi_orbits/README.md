# Gaia DR4 spectroscopic orbits for TESS Objects of Interest

**Status: working result, 21 Dec 2026. AI-assisted research for Julian. Not yet peer reviewed.**

Gaia DR4 (Dec 2026) publishes 274,792 spectroscopic two-body orbits with P < 100 d (`gaiadr4.nss_two_body_orbit`; SB1, SB2, AstroSpectro, EclipsingSpectro and ScanAngle types). Each was matched to the ExoFOP TOI list (8,183 TOIs). A match needs the Gaia source within 6″ of the TOI position, propagated to J2017.5, and an orbital period within 1% of the TOI period or of 2× or 0.5× it. Because the object transits, i ≈ 90°. The companion mass then follows from the mass function, using the TOI stellar mass.

**399 TOIs have a Gaia orbit at the transit period.**

| companion mass (sin i = 1) | APC | CP | FP | KP | PC |
|---|---|---|---|---|---|
| planet (< 13 M_J) | 1 | 1 | 0 | 1 | 1 |
| brown dwarf (13–80 M_J) | 1 | 7 | 2 | 3 | 14 |
| star (> 80 M_J) | 96 | 3 | 128 | 0 | 129 |
| SB2 (two-lined, stellar) | 5 | 0 | 4 | 0 | 3 |

## Validation against published masses

- HIP 65 A b (TOI-129): Gaia 3.24 ± 0.47 M_J; published 3.21 M_J.
- WASP-18 b: Gaia 9.9 ± 1.0 M_J; published 10.2 M_J.
- TOI-5882 b: Gaia 20.9 ± 2.7 M_J; published 22.0 M_J.
- KELT-1 b: Gaia 31.7 ± 3.8 M_J; published 27.2 M_J. The TOI stellar mass is used here.
- TOI-2119 b: Gaia 64.4 M_J; published ≈ 64 M_J.
- Recovered as brown dwarfs, as ExoFOP comments describe them: TOI-569, TOI-852, TOI-5081/EPIC 212036875, WASP-30 (TOI-239), TOI-2543 and TOI-2533.

## Results

- **Unconfirmed TOIs (PC/APC) whose Gaia orbit gives a brown-dwarf mass.** TOI-4775.01 (36.7 M_J), 1818.01 (51), 299.01 (54), 6974.01 (59), 1139.01 (63), 6218.01 (66), 6887.01 (68), 2473.01 (68), 6285.01 (71), 2817.01 (72), 6117.01 (75), 2836.01 (78) and 2521.01 (79). TOI-852.01 and TOI-2533.01 are already described as brown dwarfs. Each needs a literature check before it is called new.
- **Unconfirmed TOIs whose Gaia orbit gives a stellar-mass companion.** These are 129 PC and 96 APC TOIs. At the transit period, these are most likely eclipsing binaries, or EBLMs, rather than planets.
- **Tentative planet-mass orbits.** TOI-1719.01 (5.0 ± 0.8 M_J) and TOI-138.01 (9.6 M_J; the ExoFOP comment says "TFOP SB2/APC"). Both use `SB1ScanAngleK1` solutions. The Gaia DR4 SB1 paper (arXiv:2612.07386, Sec. 4.1, 6.3.1) lists the ScanAngle categories among those excluded from publication. Their period recovery is also lower, 72% against 92% for plain SB1. Treat both as unreliable.

## Prior art

The Gaia DR4 brown-dwarf-desert paper (arXiv:2612.06171) and SB1 paper (arXiv:2612.07386) do not cross-match SB1 orbits with TOIs. A separate "Gaia DR4 candidate exoplanet catalogue" paper exists and is not yet checked.

## Reproduce

```
python fetch_orbits.py   # 24 async TAP jobs, about 10 min, writes data/orb_XX.csv (git-ignored)
python match.py          # writes data/toi_orbits.csv
```
