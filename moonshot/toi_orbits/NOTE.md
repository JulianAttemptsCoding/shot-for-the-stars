# DRAFT Research Note (RNAAS format): for Julian to review, edit and submit, or not

**Title:** Gaia DR4 Spectroscopic Orbits Weigh 394 TESS Objects of Interest

**Author:** Julian [surname, affiliation or "Independent researcher"]

**Abstract (≤150 words):** Gaia DR4 includes 274,792 spectroscopic two-body orbits with periods under 100 days. I matched them to the TESS Objects of Interest (TOIs) by position and period. 394 TOIs have a Gaia orbit at the transit period, or at twice or half of it, to within 0.2%. Shuffling the periods predicts about three chance matches. Since each companion transits, the mass function gives its mass directly. For ten published transiting giant planets, brown dwarfs and low-mass stars spanning 3 to 91 M_J, the Gaia masses agree with the literature to a median ratio of 1.00 and a scatter of about 10%. Fifteen TOIs still classed as planet candidates have brown-dwarf masses of 37 to 79 M_J. A search of arXiv abstracts finds no published mass for ten of them. Another 231 unconfirmed candidates have stellar-mass companions, so they are most likely eclipsing binaries rather than planets. The table is public to help prioritize TESS follow-up.

## Method

The Gaia DR4 `nss_two_body_orbit` solutions of types SB1, SB2, AstroSpectroSB1/SB2, EclipsingSpectroSB1/SB2 and SB1ScanAngleK1/K12, with P < 100 d, were downloaded from the ESA archive. Each TOI position (ExoFOP, 2026 December) was moved to J2017.5 using the TOI proper motion. The nearest Gaia orbit within 6″ was then taken. The median separation of accepted matches is 0.26″.

A match requires |P_Gaia/(q·P_TOI) − 1| < 0.002 for q ∈ {0.5, 1, 2}. Here q = 2 catches eclipsing binaries whose TOI period is half the true one. Of 518 positional pairs, 394 pass. Matching each Gaia period to a randomly chosen TOI period from the same pairs gives 2.6 ± 1.6 chance matches.

For transiting companions sin i ≈ 1. The companion mass m₂ then solves m₂³/(M₁ + m₂)² = 1.036 × 10⁻⁷ K₁³ P (1 − e²)^{3/2}, in M_⊙, km s⁻¹ and days. M₁ is the TOI-catalog stellar mass. The quoted uncertainty propagates only the K₁ error.

## Results

[RNAAS allows one figure *or* one table, so keep the table below. `toi_orbits.png` (companion mass against period for the 382 single-lined matches, coloured by TFOP disposition) goes in the data repository.]

**Validation.** Gaia mass against published mass, in M_J:

- HIP 65 A b: 3.2 ± 0.5 vs 3.21
- WASP-18 b: 9.9 ± 1.0 vs 10.2
- TOI-5882 b: 21 ± 3 vs 22.0
- KELT-1 b: 32 ± 4 vs 27.2
- TOI-852 b: 48 ± 5 vs 53.7 ± 1.4 (arXiv:2009.13515)
- TOI-2119 b: 64 ± 2 vs 64.4 ± 2.3
- TOI-2533 b: 77 ± 7 vs 74.9 ± 5.3 (SOLES XII)
- TOI-2521 b: 79 ± 5 vs 77.5 ± 3.3
- TOI-2336 b: 83 ± 8 vs 69.9 ± 2.3
- TOI-1608 b: 85 ± 2 vs 90.7 ± 3.7 (arXiv:2210.13939)

The median Gaia/published ratio is 1.00, with a scatter of about 10%.

**Brown-dwarf-mass companions to unconfirmed TOIs.** These have TFOP disposition PC or APC, a single-lined (SB1) solution, and 13 < m₂ < 80 M_J:

| TOI | TIC | TFOP | P (d) | K₁ (km/s) | m₂ (M_J) | R_p (R_J, TOI) |
|---|---|---|---|---|---|---|
| **4775.01** | 412521892 | PC | 2.4732 | 4.36 ± 0.56 | 37 ± 5 | 1.38 |
| 852.01 | 29918916 | PC | 4.9433 | 5.70 ± 0.60 | 48 ± 5 | 0.57 |
| **1818.01** | 330799746 | PC | 5.5115 | 5.16 ± 0.63 | 51 ± 6 | 0.89 |
| **299.01** | 156075294 | PC | 5.7217 | 6.55 ± 0.94 | 54 ± 8 | 0.81 |
| **6974.01** | 348684814 | PC | 7.7518 | 5.82 ± 0.67 | 59 ± 7 | 0.65 |
| **1139.01** | 202563254 | PC | 4.4781 | 5.68 ± 0.43 | 63 ± 5 | 1.01 |
| **6218.01** | 202283090 | PC | 5.1570 | 9.40 ± 0.76 | 66 ± 6 | 1.08 |
| **6887.01** | 39174810 | PC | 6.5883 | 6.61 ± 0.82 | 68 ± 9 | 0.85 |
| **2473.01** | 399868187 | PC | 1.2312 | 10.16 ± 1.25 | 68 ± 9 | 1.57 |
| 6285.01 | 308778563 | PC | 6.8581 | 6.00 ± 0.30 | 71 ± 4 | 0.98 |
| **2817.01** | 285526706 | PC | 6.2804 | 7.35 ± 0.82 | 72 ± 8 | 0.89 |
| **6117.01** | 436508469 | PC | 9.8663 | 6.11 ± 0.62 | 75 ± 8 | 1.03 |
| 2533.01 | 418012030 | PC | 6.6858 | 7.39 ± 0.60 | 77 ± 7 | 0.86 |
| 2836.01 | 144628120 | PC | 3.2379 | 8.61 ± 0.70 | 78 ± 7 | 1.00 |
| 2521.01 | 72556406 | APC | 5.5631 | 8.49 ± 0.47 | 79 ± 5 | 0.81 |

The TOI radii, 0.6 to 1.6 R_J, fit brown dwarfs. **Bold** marks the ten objects with no published mass in arXiv abstracts as of 21 Dec 2026. The other five are already characterized:

- TOI-852 b, TOI-2533 b and TOI-2521 b have published masses.
- Gaia Collaboration (2026, arXiv:2612.03385) flagged TOI-2836 from Gaia epoch RVs, with K = 8.44 ± 0.66 km/s. Here K₁ = 8.61 ± 0.70 km/s.
- A 2024 thesis reports 87 M_J for TOI-6285 b.

Masses above about 70 M_J sit at the hydrogen-burning limit.

**Stellar companions to unconfirmed TOIs.** 231 PC/APC TOIs have m₂ > 80 M_J (median 310 M_J) or a two-lined solution. A star orbiting at the transit period means the signal is most likely an eclipsing binary. Where the transit is too shallow for a stellar eclipse, a diluted or hierarchical configuration is the alternative. These targets should be deprioritized for planet follow-up, or reclassified (`unconfirmed_stellar_companions.csv`).

**Tentative planetary-mass orbits.** TOI-1719.01 (5.0 ± 0.8 M_J) and TOI-138.01 (9.6 ± 1.5 M_J) rest on SB1ScanAngleK1 solutions. Gaia's SB1 documentation (arXiv:2612.07386) treats scan-angle solutions with caution. Neither is claimed here.

## Caveats

- Solutions near Gaia's detection threshold (significance ≈ 6 to 10) tend to overestimate K₁.
- Masses scale with the TOI stellar mass.
- SB1 orbits in hierarchical triples could belong to a different pair. A period match makes this unlikely.

## Data

The table and code are at https://github.com/[Julian's account]/[repo]/tree/claude/moonshot/moonshot/toi_orbits (`toi_orbits.csv`, `fetch_orbits.py`, `match.py`).

**AI disclosure:** Data queries, cross-matching code and a first draft of this note were produced with an AI assistant (Claude, Anthropic). The author checked the results and is responsible for the content.

**References:** Gaia Collaboration 2026 (arXiv:2612.03385, 2612.07386, 2612.15775); Guerrero et al. 2021, ApJS 254, 39 (TOI catalog).
