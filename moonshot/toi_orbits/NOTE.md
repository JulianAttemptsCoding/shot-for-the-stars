# DRAFT Research Note (RNAAS format): for Julian to review, edit and submit, or not

**Title:** Gaia DR4 Spectroscopic Orbits Weigh 394 TESS Objects of Interest

**Author:** Julian [surname, affiliation or "Independent researcher"]

**Abstract (≤150 words):** Gaia DR4 includes 274,792 spectroscopic two-body orbits with periods under 100 days. I matched them to the TESS Objects of Interest (TOIs) by position and period. 394 TOIs have a Gaia orbit at the transit period, or at twice or half of it, to within 0.2%. Shuffling the periods predicts about three chance matches. Since each companion transits, the mass function gives its mass directly. For ten published transiting giant planets, brown dwarfs and low-mass stars spanning 3 to 91 M_J, the Gaia masses agree with the literature to a median ratio of 1.00 and a scatter of about 10%. Gaia epoch RVs fitted at the TESS ephemeris check that the RV companion is the transiting body. Ten unconfirmed TOIs have phase-consistent brown-dwarf masses of 30 to 72 M_J and no published mass. Another 231 unconfirmed candidates have stellar-mass companions, so they are most likely eclipsing binaries rather than planets. The table is public to help prioritize TESS follow-up.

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

**Brown-dwarf-mass companions to unconfirmed TOIs.** There are two sources:

- 15 TOIs with an SB1 orbit at the transit period.
- 4 more TOIs whose phase-locked fit to the Gaia epoch RVs, at the TESS ephemeris, gives K > 5σ, a quadrature term below 3σ, and 13 < m₂ < 90 M_J.

Phase test: for a transiting companion, the star's RV must follow γ − K sin 2πφ, where φ = 0 at mid-transit. A significant quadrature term or K < 0 rules out the companion being the transiting object. With few epochs, eccentric orbits were checked using a full Keplerian fit. TOI-2119 b (e = 0.36) recovers its conjunction to −1.3 h.

| TOI | TIC | TFOP | P (d) | K (km/s) | m₂ (M_J) | R_p (R_J) | RV phase vs transit | new? |
|---|---|---|---|---|---|---|---|---|
| 2597.01 | 220139435 | PC | 3.6039 | 2.95 ± 0.56 (epoch) | 30 ± 6 | 0.82 | pass | **yes** |
| 3232.01 | 269439355 | PC | 3.3898 | 4.36 ± 0.67 (epoch) | 36 ± 6 | 1.34 | pass | **yes** |
| 4775.01 | 412521892 | PC | 2.4732 | 4.36 ± 0.56 (SB1) | 37 ± 5 | 1.38 | pass | **yes** |
| 852.01 | 29918916 | PC | 4.9433 | 5.70 ± 0.60 (SB1) | 48 ± 5 | 0.57 | pass | published BD |
| 7697.01 | 29848696 | PC | 2.5355 | 5.13 ± 0.94 (epoch) | 50 ± 9 | 1.69 | pass | **yes** |
| 1818.01 | 330799746 | PC | 5.5115 | 5.16 ± 0.63 (SB1) | 51 ± 6 | 0.89 | pass | **yes** |
| 6244.01 | 431216437 | APC | 2.5553 | 7.23 ± 0.90 (epoch) | 51 ± 7 | 1.38 | pass (χ²ᵣ 4.6) | **yes** |
| 299.01 | 156075294 | PC | 5.7217 | 6.55 ± 0.94 (SB1) | 54 ± 8 | 0.81 | pass | **yes** |
| 6974.01 | 348684814 | PC | 7.7518 | 5.82 ± 0.67 (SB1) | 59 ± 7 | 0.65 | pass | **yes** |
| 1139.01 | 202563254 | PC | 4.4781 | 5.68 ± 0.43 (SB1) | 63 ± 5 | 1.01 | **fails: antiphase** | — |
| 6218.01 | 202283090 | PC | 5.1570 | 9.40 ± 0.76 (SB1) | 66 ± 6 | 1.08 | pass | **yes** |
| 2473.01 | 399868187 | PC | 1.2312 | 10.16 ± 1.25 (SB1) | 68 ± 9 | 1.57 | no epoch RVs | **yes** |
| 6887.01 | 39174810 | PC | 6.5883 | 6.61 ± 0.82 (SB1) | 68 ± 9 | 0.85 | open (TOI P ± 0.004 d) | **yes** |
| 6285.01 | 308778563 | PC | 6.8581 | 6.00 ± 0.30 (SB1) | 71 ± 4 | 0.98 | pass | thesis, 87 M_J |
| 2817.01 | 285526706 | PC | 6.2804 | 7.35 ± 0.82 (SB1) | 72 ± 8 | 0.89 | pass | **yes** |
| 6117.01 | 436508469 | PC | 9.8663 | 6.11 ± 0.62 (SB1) | 75 ± 8 | 1.03 | marginal (+0.08 ± 0.05) | **yes** |
| 2533.01 | 418012030 | PC | 6.6858 | 7.39 ± 0.60 (SB1) | 77 ± 7 | 0.86 | pass | published BD |
| 2836.01 | 144628120 | PC | 3.2379 | 8.61 ± 0.70 (SB1) | 78 ± 7 | 1.00 | pass (Gaia 2026) | Gaia DR4 transit paper |
| 2521.01 | 72556406 | APC | 5.5631 | 8.49 ± 0.47 (SB1) | 79 ± 5 | 0.81 | pass | published, 77.5 M_J |

The TOI radii, 0.6 to 1.7 R_J, fit brown dwarfs or very-low-mass stars. Masses above about 70 M_J sit at the hydrogen-burning limit.

TOI-1139.01 is withdrawn. Its RV signal is in antiphase with the transit (K_lock = −4.9 ± 0.6 km/s), so the orbiting companion is not the transiting body. **Ten candidates pass the phase test and have no published mass in arXiv abstracts as of 21 Dec 2026.**

**Stellar companions to unconfirmed TOIs.** 231 PC/APC TOIs have m₂ > 80 M_J (median 310 M_J) or a two-lined solution. A star orbiting at the transit period means the signal is most likely an eclipsing binary. Where the transit is too shallow for a stellar eclipse, a diluted or hierarchical configuration is the alternative. These targets should be deprioritized for planet follow-up, or reclassified (`unconfirmed_stellar_companions.csv`).

**Planetary-mass orbits not confirmed.** TOI-1719.01 and TOI-138.01 rest on SB1ScanAngleK1 solutions, which arXiv:2612.07386 excludes from its science sample. For TOI-1719, the epoch RVs give χ²_red = 6.6 and no coherent signal.

## Caveats

- Solutions near Gaia's detection threshold (significance ≈ 6 to 10) tend to overestimate K₁.
- Masses scale with the TOI stellar mass.
- SB1 orbits in hierarchical triples could belong to a different pair. A period match makes this unlikely.

## Data

The table and code are at https://github.com/[Julian's account]/[repo]/tree/claude/moonshot/moonshot/toi_orbits (`toi_orbits.csv`, `fetch_orbits.py`, `match.py`).

**AI disclosure:** Data queries, cross-matching code and a first draft of this note were produced with an AI assistant (Claude, Anthropic). The author checked the results and is responsible for the content.

**References:** Gaia Collaboration 2026 (arXiv:2612.03385, 2612.07386, 2612.15775); Guerrero et al. 2021, ApJS 254, 39 (TOI catalog).
