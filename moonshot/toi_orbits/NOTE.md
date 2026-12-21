# DRAFT Research Note (RNAAS format): for Julian to review, edit and submit, or not

**Title:** Gaia DR4 Radial Velocities Weigh TESS Objects of Interest: Fifteen New Transiting Brown-Dwarf Candidates

**Author:** Julian [surname, affiliation or "Independent researcher"]

**Abstract (≤150 words):** I matched Gaia DR4 spectroscopic orbits (P < 100 d) and Gaia DR4 epoch radial velocities (RVs) to the TESS Objects of Interest (TOIs). 394 TOIs have a Gaia orbit at the transit period, against about three expected by chance. Fits of the epoch RVs locked to the TESS ephemeris measure an RV amplitude for 6,672 TOIs; they agree with the orbital amplitudes to 2% (241 TOIs). Gaia masses of ten published transiting companions agree with the literature to about 10%. Fifteen planet candidates have transiting companions of 30–80 M_J: their RV phasing matches the transit, TESS shows no odd–even or secondary-eclipse signal, and they have no published mass. Seven have no ground-based spectroscopy recorded on ExoFOP. Another 231 candidates have stellar-mass companions in Gaia orbits, and 88 more show stellar-mass RV signals at the transit phase, so they are likely eclipsing binaries.

## Method

**Orbits.** All Gaia DR4 `nss_two_body_orbit` solutions with spectroscopic content (SB1, SB2, AstroSpectroSB1/SB2, EclipsingSpectroSB1/SB2, SB1ScanAngleK1/K12) and P < 100 d were taken, 274,792 in all. Each TOI (ExoFOP, 2026 December) was propagated to J2017.5 and matched to the nearest orbit within 6″; the median separation is 0.26″. A match requires |P_Gaia/(q·P_TOI) − 1| < 0.002 for q ∈ {0.5, 1, 2}: 394 of 518 positional pairs pass. Pairing each Gaia period with a random TOI period gives 2.6 ± 1.6 chance matches. With sin i ≈ 1 for a transiting companion, m₂ solves m₂³/(M₁ + m₂)² = 1.036 × 10⁻⁷ K₁³ P (1 − e²)^{3/2} M_⊙, with K₁ in km s⁻¹, P in days and M₁ the TOI-catalog stellar mass.

**Epoch RVs locked to the transit.** For 6,850 TOI hosts the Gaia DR4 epoch RVs (valid, non-outlier) were fitted as v = γ − K sin 2πφ + B cos 2πφ, with φ = 0 at the TESS mid-transit. Errors are scaled by √χ²_red when χ²_red > 1. A transiting companion must give K > 0 and B ≈ 0. The median uncertainty of the TOI ephemeris projected back to the Gaia epochs is 0.002 in phase; fits with more than 0.1 are labelled "open". The noise is well calibrated: among 3,709 clean fits (χ²_red < 2, n ≥ 20), only 3 show a quadrature term above 5σ with |K| < 3σ. Refitting every host at a randomly chosen other TOI's ephemeris gives 0.2 false brown-dwarf-mass detections per trial, against 41 at the true ephemerides.

**Light curves.** SPOC, TESS-SPOC or QLP light curves were detrended (biweight, window 3× the duration). Each transit and each phase-0.5 window was measured against a local baseline; odd, even and secondary depths are medians of these per-event depths. The published brown dwarfs TOI-852 b, TOI-2521 b, TOI-2533 b and TOI-6285 b pass, with no odd–even or secondary signal above 1σ.

**Selection.** Brown-dwarf candidates are PC/APC TOIs with either a single-lined Gaia orbit giving 13 < m₂ < 80 M_J, or a phase-locked K > 5σ with |B| < 3σ and m₂ < 90 M_J. The rules are applied by `select_bd.py` without manual editing.

## Results

**Validation.** Gaia vs published masses (M_J): HIP 65 A b 3.2 vs 3.21; WASP-18 b 9.9 vs 10.2; TOI-5882 b 21 vs 22.0; KELT-1 b 32 vs 27.2; TOI-852 b 48 vs 53.7; TOI-2119 b 64 vs 64.4; TOI-2533 b 77 vs 74.9; TOI-2521 b 79 vs 77.5; TOI-2336 b 83 vs 69.9; TOI-1608 b 85 vs 90.7. The median ratio is 1.00 with about 10% scatter. Phase-locked K matches the SB1 K₁ for 241 TOIs: median ratio 0.98, robust scatter 4%.

**Brown-dwarf-mass companions to TOIs** (planet candidates plus published controls). The flags are: chi2 (χ²_red > 2), few (< 20 RVs), sec (secondary > 3σ), oe (|odd − even| > 3σ) and lc-sparse (< 3 transits measured). "Radius (soft)" marks a catalog R_p outside 0.65–1.6 R_J. These values are unreliable: TOI-852 b is 0.57 R_J in the catalog but 0.83 R_J in print.

| TOI | TIC | TFOP | P (d) | K (km/s) | m₂ (M_J) | m₂, FLAME M₁ | R_p (R_J) | RV phase vs transit | odd−even / secondary (σ) | flags | ExoFOP spectra | literature |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2597.01 | 220139435 | PC | 3.6039 | 2.95 ± 0.56 (epoch) | 30 ± 6 | 31 | 0.82 | pass | -1.0 / +2.1 | — | 13 | none found |
| 7728.01 | 52024670 | PC | 4.3740 | 4.26 ± 0.70 (epoch) | 35 ± 6 | 35 | 0.56 | pass | -1.0 / +1.4 | radius (soft) | — | none found |
| 3232.01 | 269439355 | PC | 3.3898 | 4.36 ± 0.67 (epoch) | 36 ± 6 | 46 | 1.34 | pass | +0.9 / +0.7 | — | — | none found |
| 4775.01 | 412521892 | PC | 2.4732 | 4.36 ± 0.56 (SB1) | 37 ± 5 | 35 | 1.38 | pass | -1.3 / +0.0 | — | 14 | none found |
| 7584.01 | 57047535 | PC | 18.6883 | 3.33 ± 0.46 (epoch) | 44 ± 6 | 45 | 0.78 | pass | +1.0 / +1.8 | — | — | none found |
| 5613.01 | 165413340 | PC | 12.7830 | 3.84 ± 0.72 (epoch) | 45 ± 9 | 47 | 0.81 | pass | — | lc-sparse | 12 | none found |
| 852.01 | 29918916 | PC | 4.9433 | 5.70 ± 0.60 (SB1) | 48 ± 5 | 53 | 0.57 | pass | -0.1 / -0.1 | radius (soft) | — | published (53.7 M_J) |
| 7697.01 | 29848696 | PC | 2.5355 | 5.13 ± 0.94 (epoch) | 50 ± 9 | 56 | 1.69 | pass | -0.2 / +4.7 | few,sec, radius (soft) | 1 | none found |
| 6244.01 | 431216437 | APC | 2.5553 | 7.23 ± 0.90 (epoch) | 51 ± 7 | 52 | 1.38 | pass | -0.0 / +4.4 | chi2,sec | 2 | none found |
| 1818.01 | 330799746 | PC | 5.5115 | 5.16 ± 0.63 (SB1) | 51 ± 6 | 53 | 0.90 | pass | +0.4 / -0.5 | — | 11 | none found |
| 299.01 | 156075294 | PC | 5.7217 | 6.55 ± 0.94 (SB1) | 54 ± 8 | 56 | 0.81 | pass | -0.8 / +0.7 | — | 1 | none found |
| 6974.01 | 348684814 | PC | 7.7518 | 5.82 ± 0.67 (SB1) | 59 ± 7 | 63 | 0.65 | pass | -1.9 / -0.7 | radius (soft) | 11 | none found |
| 6852.01 | 166671025 | PC | 16.7382 | 5.65 ± 1.13 (epoch) | 60 ± 13 | 64 | 0.81 | pass | +0.1 / -2.2 | chi2 | — | none found |
| 305.01 | 102030574 | PC | 9.9491 | 5.29 ± 1.03 (epoch) | 60 ± 12 | 61 | 2.19 | pass | -1.0 / -1.1 | radius (soft) | — | none found |
| 1139.01 | 202563254 | PC | 4.4781 | 5.68 ± 0.43 (SB1) | 63 ± 5 | 57 | 1.01 | fails (antiphase) | +0.6 / +0.5 | chi2 | — | none found |
| 6218.01 | 202283090 | PC | 5.1570 | 9.40 ± 0.76 (SB1) | 66 ± 6 | 75 | 1.08 | pass | +1.6 / +1.7 | — | 12 | none found |
| 6887.01 | 39174810 | PC | 6.5883 | 6.61 ± 0.82 (SB1) | 68 ± 9 | 65 | 0.85 | open (ephemeris) | +2.4 / -0.4 | — | 9 | none found |
| 2473.01 | 399868187 | PC | 1.2312 | 10.16 ± 1.25 (SB1) | 68 ± 9 | — | 1.57 | no epoch RVs | +0.7 / +12.1 | sec | 19 | none found |
| 5946.01 | 366846982 | PC | 5.7549 | 5.89 ± 1.00 (epoch) | 68 ± 12 | 86 | 1.12 | pass | +0.5 / +1.7 | — | 11 | none found |
| 7891.01 | 450109396 | PC | 19.8562 | 5.22 ± 0.98 (epoch) | 71 ± 14 | 77 | 0.87 | pass | +0.8 / -0.0 | — | 1 | none found |
| 6285.01 | 308778563 | PC | 6.8581 | 6.00 ± 0.30 (SB1) | 71 ± 4 | 75 | 0.98 | pass | -0.3 / -0.1 | — | — | thesis (87 M_J) |
| 2817.01 | 285526706 | PC | 6.2804 | 7.35 ± 0.82 (SB1) | 72 ± 8 | 69 | 0.89 | pass | -1.0 / -1.6 | — | — | none found |
| 6117.01 | 436508469 | PC | 9.8663 | 6.11 ± 0.62 (SB1) | 75 ± 8 | 80 | 1.03 | marginal (quadrature) | — | — | 14 | none found |
| 2533.01 | 418012030 | PC | 6.6858 | 7.39 ± 0.60 (SB1) | 77 ± 7 | 73 | 0.86 | pass | — | — | — | published (74.9 M_J) |
| 2836.01 | 144628120 | PC | 3.2379 | 8.61 ± 0.70 (SB1) | 78 ± 7 | — | 1.00 | no epoch RVs | -2.2 / +3.3 | sec | — | Gaia DR4 transit paper |
| 2521.01 | 72556406 | APC | 5.5631 | 8.49 ± 0.47 (SB1) | 79 ± 5 | 81 | 0.81 | pass | -0.6 / +0.4 | — | — | published (77.5 M_J) |
| 4820.01 | 394223845 | PC | 27.1359 | 4.45 ± 0.82 (epoch) | 79 ± 15 | 79 | 0.97 | pass | +0.6 / -0.3 | — | 6 | none found |
| 3529.01 | 326203952 | PC | 2.5850 | 11.33 ± 2.11 (epoch) | 80 ± 16 | 82 | 1.27 | pass | -0.2 / +0.8 | — | — | none found |
| 3276.01 | 320327056 | PC | 7.0327 | 9.41 ± 1.65 (epoch) | 83 ± 15 | 86 | 1.02 | pass | +1.5 / +2.0 | chi2 | — | none found |
| 5478.01 | 95122849 | APC | 8.3027 | 8.45 ± 1.08 (epoch) | 89 ± 12 | 98 | 1.31 | pass | -0.9 / +0.4 | chi2 | — | none found |

Fifteen candidates have no literature mass, pass the phase test, and carry no hard flag: TOI-2597, 7728, 3232, 4775, 7584, 1818, 299, 6974, 305, 6218, 5946, 7891, 2817, 4820 and 3529. Of these, 3232, 7728, 7584, 305, 2817 and 3529 have no spectra on ExoFOP, and 299 and 7891 have one each. Several others have 11–14 TRES spectra, so independent ground-based orbits likely exist but are unpublished. TOI-4820 and 3529 (79–80 M_J) sit at the hydrogen-burning limit. Replacing the catalog host masses with Gaia DR4 FLAME masses changes m₂ by −8% to +29%. TOI-5946 (68 → 86 M_J) and TOI-6218 (66 → 75 M_J) then also reach the limit, and TOI-3232, a subgiant host, rises from 36 to 46 M_J. For the controls, the FLAME masses give 53 (TOI-852 b, published 53.7), 73 (TOI-2533 b, 74.9) and 81 M_J (TOI-2521 b, 77.5).

TOI-1139.01 is withdrawn: its RV signal is in antiphase with the transit (K = −4.9 ± 0.6 km s⁻¹). TOI-2473.01 shows a 690 ± 60 ppm secondary eclipse, deep for a 68 M_J companion. TOI-7697.01, around an A7 star, has a 410 ± 90 ppm secondary, which is compatible with a strongly irradiated brown dwarf.

**Likely eclipsing binaries.** 231 PC/APC TOIs have Gaia orbits with m₂ > 80 M_J or a two-lined solution. 88 more PC/APC TOIs without an orbit show in-phase phase-locked RV signals implying m₂ ≥ 90 M_J, and 9 show antiphase signals (`unconfirmed_stellar_companions.csv`, `epoch_rv_eb_flags.csv`).

## Caveats

- Masses scale as M₁^{2/3} with the catalog stellar mass.
- Low-significance orbits tend to overestimate K₁.
- An unresolved twin binary blending the RVS lines would dilute K and could imitate a brown-dwarf mass. A secondary eclipse would be expected, and none is seen for the fifteen.
- The literature search covered arXiv titles and abstracts only.

## Data

Code and tables: https://github.com/[Julian's account]/[repo]/tree/claude/moonshot/moonshot/toi_orbits (`toi_orbits.csv`, `toi_epoch_rv_fits.csv`, `bd_candidates.csv`, `lc_vet.csv`). The figures `toi_orbits.png` (companion mass vs period) and `bd_rv_phase.png` (Gaia epoch RVs of the 15 candidates folded on the TESS ephemeris) are in the repository, because RNAAS allows one table or one figure.

**AI disclosure:** Data queries, analysis code and a first draft of this note were produced with an AI assistant (Claude, Anthropic). The author checked the results and is responsible for the content.

**References:** Gaia Collaboration 2026 (arXiv:2612.03385, 2612.07386, 2612.15775); Guerrero et al. 2021, ApJS 254, 39; Carmichael et al. 2020 (TOI-852 b; arXiv:2009.13515); Lin et al. 2022 (TOI-1608 b, TOI-2336 b, TOI-2521 b; arXiv:2210.13939).
