# DRAFT Research Note: DO NOT SUBMIT AS IT STANDS. Its main claim shrank on 22 Dec 2026 (3 of 15 candidates have no earlier report)

**Title:** Gaia DR4 Radial Velocities Weigh TESS Objects of Interest: Independent Masses for Transiting Brown-Dwarf Candidates

**Author:** Julian [surname, affiliation or "Independent researcher"]

**Abstract (≤150 words):** I matched Gaia DR4 spectroscopic orbits (P < 100 d) and Gaia DR4 epoch radial velocities (RVs) to the TESS Objects of Interest (TOIs). 394 TOIs have a Gaia orbit at the transit period. Fits of the epoch RVs locked to the TESS ephemeris measure an RV amplitude for 6,672 TOIs; they agree with the orbital amplitudes to 2% (241 TOIs). Gaia masses of ten published transiting companions agree with the literature to about 10%. Fifteen planet candidates have apparent companion masses of 30–80 M_J, but nine were already reported by observers or in recent deposits, and three are blended binaries with unreliable masses. I found no earlier mass report for TOI-299, 2817 and 4820. Another 231 candidates have stellar-mass companions in Gaia orbits, and 88 more show stellar-mass RV signals at the transit phase, so they are likely eclipsing binaries.

## Method

**Orbits.** All 274,792 Gaia DR4 `nss_two_body_orbit` solutions with spectroscopic content and P < 100 d were used. TOIs (ExoFOP, December 2026) were propagated to J2017.5 and matched within 6″ (median separation 0.26″). A match requires |P_Gaia/(q·P_TOI) − 1| < 0.002 for q ∈ {0.5, 1, 2}: 394 of 518 positional pairs pass. Pairing each Gaia period with a random TOI period gives 2.6 ± 1.6 chance matches. With sin i ≈ 1 for a transiting companion, m₂ solves m₂³/(M₁ + m₂)² = 1.036 × 10⁻⁷ K₁³ P (1 − e²)^{3/2} M_⊙, with K₁ in km s⁻¹, P in days and M₁ the TOI-catalog stellar mass.

**Epoch RVs locked to the transit.** For 6,850 TOI hosts the Gaia DR4 epoch RVs (valid, non-outlier) were fitted as v = γ − K sin 2πφ + B cos 2πφ, with φ = 0 at the TESS mid-transit. Errors are scaled by √χ²_red when χ²_red > 1. A transiting companion must give K > 0 and B ≈ 0. Fits where the TOI ephemeris, projected back to the Gaia epochs, is uncertain by more than 0.1 in phase (median 0.002) are labelled "open". The noise is well calibrated: among 3,709 clean fits (χ²_red < 2, n ≥ 20), only 3 show a quadrature term above 5σ with |K| < 3σ. Refitting every host at a randomly chosen other TOI's ephemeris gives 0.2 false brown-dwarf-mass detections per trial, against 41 at the true ephemerides.

**Light curves.** SPOC, TESS-SPOC or QLP light curves were detrended (biweight, window 3× the duration). Each transit and each phase-0.5 window was measured against a local baseline; odd, even and secondary depths are medians of these per-event depths. Four published brown dwarfs (TOI-852 b, 2521 b, 2533 b, 6285 b) show no odd–even or secondary signal above 1σ.

**Selection.** Brown-dwarf candidates are PC/APC TOIs with either a single-lined Gaia orbit giving 13 < m₂ < 80 M_J, or a phase-locked K > 5σ with |B| < 3σ and m₂ < 90 M_J. The rules are applied by `select_bd.py`.

## Results

**Validation.** Gaia vs published masses (M_J): TOI-5882 b 21 vs 22.0; KELT-1 b 32 vs 27.2; TOI-852 b 48 vs 53.7; TOI-2119 b 64 vs 64.4; TOI-2533 b 77 vs 74.9; TOI-2521 b 79 vs 77.5; TOI-2336 b 83 vs 69.9; TOI-1608 b 85 vs 90.7. The median ratio is 1.00 with about 10% scatter. Phase-locked K matches the SB1 K₁ for 241 TOIs: median ratio 0.98, robust scatter 4%. The sign of the phase-locked K agrees with the conjunction predicted by the Gaia SB1 elements (t_periastron, ω) for all 292 TOIs where both are decisive. Against 69 published RV semi-amplitudes (NASA Exoplanet Archive) the pulls have median −0.07 and robust σ 0.89; the two >3σ outliers, HAT-P-2 b and TOI-2005 b, are eccentric (e ≈ 0.5), where the circular model fails.

**Brown-dwarf-mass companions to TOIs** (planet candidates plus published controls). The flags are: chi2 (χ²_red > 2), few (< 20 RVs), sec (secondary > 3σ), oe (|odd − even| > 3σ) and lc-sparse (< 3 transits measured). "Radius (soft)" marks a catalog R_p outside 0.65–1.6 R_J. Catalog radii are unreliable (TOI-852 b: 0.57 vs 0.83 R_J published).

| TOI | P (d) | K (km/s) | m₂ (M_J) | m₂, FLAME M₁ | R_p (R_J) | RV phase vs transit | odd−even / secondary (σ) | flags | ExoFOP spectra | literature |
|---|---|---|---|---|---|---|---|---|---|---|
| 2597.01 | 3.6039 | 2.95 ± 0.56 (epoch) | 30 ± 6 | 31 | 0.82 | pass | -1.0 / +2.1 | — | 13 | — |
| 7728.01 | 4.3740 | 4.26 ± 0.70 (epoch) | 35 ± 6 | 35 | 0.56 | pass | -1.0 / +1.4 | radius (soft) | — | — |
| 3232.01 | 3.3898 | 4.36 ± 0.67 (epoch) | 36 ± 6 | 46 | 1.34 | pass | +0.9 / +0.7 | — | — | — |
| 4775.01 | 2.4732 | 4.36 ± 0.56 (SB1) | 37 ± 5 | 35 | 1.38 | pass | -1.3 / +0.0 | — | 14 | — |
| 7584.01 | 18.6883 | 3.33 ± 0.46 (epoch) | 44 ± 6 | 45 | 0.78 | pass | +1.0 / +1.8 | — | — | — |
| 5613.01 | 12.7830 | 3.84 ± 0.72 (epoch) | 45 ± 9 | 47 | 0.81 | pass | — | lc-sparse | 12 | — |
| 852.01 | 4.9433 | 5.70 ± 0.60 (SB1) | 48 ± 5 | 53 | 0.57 | pass | -0.1 / -0.1 | radius (soft) | — | publ. (53.7 M_J) |
| 7697.01 | 2.5355 | 5.13 ± 0.94 (epoch) | 50 ± 9 | 56 | 1.69 | pass | -0.2 / +4.7 | few,sec, radius (soft) | 1 | — |
| 6244.01 | 2.5553 | 7.23 ± 0.90 (epoch) | 51 ± 7 | 52 | 1.38 | pass | -0.0 / +4.4 | chi2,sec | 2 | — |
| 1818.01 | 5.5115 | 5.16 ± 0.63 (SB1) | 51 ± 6 | 53 | 0.90 | pass | +0.4 / -0.5 | — | 11 | — |
| 299.01 | 5.7217 | 6.55 ± 0.94 (SB1) | 54 ± 8 | 56 | 0.81 | pass | -0.8 / +0.7 | — | 1 | — |
| 6974.01 | 7.7518 | 5.82 ± 0.67 (SB1) | 59 ± 7 | 63 | 0.65 | pass | -1.9 / -0.7 | radius (soft) | 11 | — |
| 6852.01 | 16.7382 | 5.65 ± 1.13 (epoch) | 60 ± 13 | 64 | 0.81 | pass | +0.1 / -2.2 | chi2 | — | — |
| 305.01 | 9.9491 | 5.29 ± 1.03 (epoch) | 60 ± 12 | 61 | 2.19 | pass | -1.0 / -1.1 | radius (soft) | — | — |
| 1139.01 | 4.4781 | 5.68 ± 0.43 (SB1) | 63 ± 5 | 57 | 1.01 | fails (antiphase) | +0.6 / +0.5 | chi2 | — | — |
| 6218.01 | 5.1570 | 9.40 ± 0.76 (SB1) | 66 ± 6 | 75 | 1.08 | pass | +1.6 / +1.7 | — | 12 | — |
| 6887.01 | 6.5883 | 6.61 ± 0.82 (SB1) | 68 ± 9 | 65 | 0.85 | open (ephemeris) | +2.4 / -0.4 | — | 9 | — |
| 2473.01 | 1.2312 | 10.16 ± 1.25 (SB1) | 68 ± 9 | — | 1.57 | no epoch RVs | +0.7 / +12.1 | sec | 19 | — |
| 5946.01 | 5.7549 | 5.89 ± 1.00 (epoch) | 68 ± 12 | 86 | 1.12 | pass | +0.5 / +1.7 | — | 11 | — |
| 7891.01 | 19.8562 | 5.22 ± 0.98 (epoch) | 71 ± 14 | 77 | 0.87 | pass | +0.8 / -0.0 | — | 1 | — |
| 6285.01 | 6.8581 | 6.00 ± 0.30 (SB1) | 71 ± 4 | 75 | 0.98 | pass | -0.3 / -0.1 | — | — | thesis (87 M_J) |
| 2817.01 | 6.2804 | 7.35 ± 0.82 (SB1) | 72 ± 8 | 69 | 0.89 | pass | -1.0 / -1.6 | — | — | — |
| 6117.01 | 9.8663 | 6.11 ± 0.62 (SB1) | 75 ± 8 | 80 | 1.03 | marginal (quadrature) | — | — | 14 | — |
| 2533.01 | 6.6858 | 7.39 ± 0.60 (SB1) | 77 ± 7 | 73 | 0.86 | pass | — | — | — | publ. (74.9 M_J) |
| 2836.01 | 3.2379 | 8.61 ± 0.70 (SB1) | 78 ± 7 | — | 1.00 | no epoch RVs | -2.2 / +3.3 | sec | — | Gaia DR4 transit paper |
| 2521.01 | 5.5631 | 8.49 ± 0.47 (SB1) | 79 ± 5 | 81 | 0.81 | pass | -0.6 / +0.4 | — | — | publ. (77.5 M_J) |
| 4820.01 | 27.1359 | 4.45 ± 0.82 (epoch) | 79 ± 15 | 79 | 0.97 | pass | +0.6 / -0.3 | — | 6 | — |
| 3529.01 | 2.5850 | 11.33 ± 2.11 (epoch) | 80 ± 16 | 82 | 1.27 | pass | -0.2 / +0.8 | — | — | — |
| 3276.01 | 7.0327 | 9.41 ± 1.65 (epoch) | 83 ± 15 | 86 | 1.02 | pass | +1.5 / +2.0 | chi2 | — | — |
| 5478.01 | 8.3027 | 8.45 ± 1.08 (epoch) | 89 ± 12 | 98 | 1.31 | pass | -0.9 / +0.4 | chi2 | — | — |

Fifteen candidates have no refereed mass, pass the phase test, and carry no hard flag. Their status, from ExoFOP observing notes and Zenodo:

- **Unreliable masses (blended light).** TOI-2597 and TOI-3529 are near-equal pairs at 0.09″ and 0.08″ (SOAR, Gemini and, for 3529, Palomar imaging), and the TRES spectrum of TOI-4775 is composite (D. Latham). Blending dilutes K, so these companions may be stars.
- **Already identified by observers (ExoFOP).** TOI-1818 (listed as a brown dwarf), 6974 (orbit called ready to publish), 6218 (near the substellar limit, with an outer companion), 5946 (near the limit, evolved host), 7584 (brown dwarf or very-low-mass star, from the Gaia DR3 orbit).
- **Already posted from the same Gaia velocities.** TOI-3232, 7728 and 305 (Badul 2026a) and 7891 (Badul 2026b). TOI-3232 and 305 are described there as blended or diluted.
- **No earlier mass report found.** TOI-299, 2817 and 4820. Other teams have spectra of 299 and 4820.

TOI-6887 and 6117 (Table) also have unpublished TRES orbits, and TOI-6244 and 7697 have double-lined or composite spectra. TOI-4820 and 3529 (79–80 M_J) sit at the hydrogen-burning limit. Replacing the catalog host masses with Gaia DR4 FLAME masses changes m₂ by −8% to +29%. TOI-5946 (68 → 86 M_J) and TOI-6218 (66 → 75 M_J) then also reach the limit, and TOI-3232, a subgiant host, rises from 36 to 46 M_J. For the controls, the FLAME masses give 53 (TOI-852 b, published 53.7), 73 (TOI-2533 b, 74.9) and 81 M_J (TOI-2521 b, 77.5).

TOI-1139.01 is withdrawn: its RV signal is in antiphase with the transit (K = −4.9 ± 0.6 km s⁻¹). TOI-2473.01 shows a 690 ± 60 ppm secondary eclipse, deep for a 68 M_J companion. TOI-7697.01, around an A7 star, has a 410 ± 90 ppm secondary, which is compatible with a strongly irradiated brown dwarf.

**Likely eclipsing binaries.** 231 PC/APC TOIs have Gaia orbits with m₂ > 80 M_J or a two-lined solution. 88 more PC/APC TOIs without an orbit show in-phase phase-locked RV signals implying m₂ ≥ 90 M_J, and 9 show antiphase signals (`unconfirmed_stellar_companions.csv`, `epoch_rv_eb_flags.csv`).

## Caveats

- Masses scale as M₁^{2/3} with the catalog stellar mass.
- Low-significance orbits tend to overestimate K₁.
- An unresolved binary blending the RVS lines dilutes K and can imitate a brown-dwarf mass. At least three of the fifteen are such blends, and the light-curve tests did not flag them. Candidates without high-resolution imaging (TOI-7584, 6974) could be too.
- The prior-art search covered arXiv titles and abstracts, ExoFOP observing notes, and the text files of about 640 Zenodo records from 2026. Unpublished work by the TRES team is likely.

## Data

Code and tables: https://github.com/JulianAttemptsCoding/shot-for-the-stars/tree/claude/moonshot/moonshot/toi_orbits (`toi_orbits.csv`, `toi_epoch_rv_fits.csv`, `bd_candidates.csv`, `lc_vet.csv`). The figures `toi_orbits.png` (companion mass vs period) and `bd_rv_phase.png` (Gaia epoch RVs of the 15 candidates folded on the TESS ephemeris) are in the repository, because RNAAS allows one table or one figure.

**AI disclosure:** Data queries, analysis code and a first draft of this note were produced with an AI assistant (Claude, Anthropic). The author checked the results and is responsible for the content.

**References:** Gaia Collaboration 2026 (arXiv:2612.03385, 2612.07386, 2612.15775); Guerrero et al. 2021, ApJS 254, 39; Carmichael et al. 2020 (TOI-852 b; arXiv:2009.13515); Lin et al. 2022 (TOI-1608 b, TOI-2336 b, TOI-2521 b; arXiv:2210.13939); Badul 2026a, doi:10.5281/zenodo.24969301; Badul 2026b, doi:10.5281/zenodo.24988002; ExoFOP-TESS observing notes (D. Latham and others).
