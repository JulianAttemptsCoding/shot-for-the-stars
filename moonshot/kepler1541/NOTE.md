# DRAFT Research Note (RNAAS format): for Julian to review, edit and submit, or not

**Title:** The Transit of Kepler-1541 b Is the Occultation of a Cool White Dwarf

**Author:** Julian [surname, affiliation or "Independent researcher"]

**Abstract (≤150 words):** Kepler-1541 b was statistically validated as a 2 R⊕ planet with an 8.407 d period. Gaia DR4 astrometry has since shown that the transiting object is a ~0.5 M☉ dark companion. I use the Gaia DR4 RVS spectroscopic orbit and epoch velocities, which give K₁ = 47 [43, 53] km/s and a companion mass of 0.55 [0.49, 0.64] M☉. The velocities place the K dwarf on the near side of its orbit at every Kepler event. The 150 ppm Kepler dip is therefore the occultation of a white dwarf by the K dwarf, not a transit. Half an orbit later the Kepler photometry is flat (−23 ± 16 ppm), as expected when self-lensing cancels the white dwarf's transit for M ≈ 0.55 M☉. The occultation depth implies T_WD ≈ 4,700 K, an old white dwarf, consistent with the system's −83 km/s systemic velocity.

## Introduction

Kepler-1541 b (KOI-4024.01, KIC 10714072) was validated by its false-positive probability (Morton et al. 2016). Gaia Collaboration (2026, Sect. 6.2) found an astrometric orbit at the transit period with a ~0.5 M☉ companion that contributes little light, and argued that it is a white dwarf (WD). Astrometry alone cannot tell which conjunction is which: the orbit is invariant under ω → ω+π, Ω → Ω+π. It therefore cannot say whether the Kepler event is the companion's transit or its occultation. Radial velocities can.

## Gaia DR4 radial velocities

Gaia DR4 lists an SB1 solution for this star (source 2131643641112197888) with P = 8.4060 ± 0.0027 d, K₁ = 39.2 ± 4.7 km/s, systemic velocity γ = −83 km/s and significance 8.4. I fitted a Keplerian to the 20 valid, non-outlier RVS epochs with P fixed to the Kepler ephemeris (Gajdoš et al. 2019), bootstrapping 300 times. The fit gives K₁ = 47 [43, 53] km/s, e ≈ 0.04 (bootstrap 0.10 [0.04, 0.18]) and χ² = 15.1 for 15 degrees of freedom. The eclipse geometry means sin i ≈ 1. With M₁ = 0.813 M☉ the companion mass is M₂ = 0.55 [0.49, 0.64] M☉, or 0.57 [0.52, 0.67] M☉ with the Gaia FLAME mass (0.886 M☉). The implied orbit of the star, a₁ = 0.036 au (85 µas at 417 pc), matches the astrometric a₀ = 81 [66, 107] µas.

The fit places the companion's superior conjunction (its occultation) within 0.1 in phase of the Kepler event in 97% of bootstraps, and its inferior conjunction (transit) there in none. The catalog SB1 elements give the same answer independently: occultation at +0.02 ± 0.10 in phase. A sinusoid locked to the Kepler ephemeris has K = −46.8 ± 3.2 km/s, the opposite sign to that of a transiting companion, at 14.5σ (Figure 1a).

## Kepler photometry

In 17 quarters of PDCSAP photometry, the Kepler event has a depth of 153 ± 16 ppm. At phase 0.5, where the white dwarf crosses the star, the flux is −23 ± 16 ppm, a slight brightening. No dip larger than 44 ppm appears anywhere in phases 0.40–0.60 (Figure 1b, c).

A white dwarf crossing a star blocks (R_WD/R⋆)² of its light while its gravitational lens adds about 2(R_E/R⋆)² (Agol 2003), where R_E is the Einstein radius. For R⋆ = 0.81 R☉ and the Nauenberg (1972) mass–radius relation, the predicted net signal is +45, −15 and −72 ppm for 0.50, 0.55 and 0.60 M☉. The flat light curve at phase 0.5 therefore needs M_WD ≈ 0.52–0.60 M☉, in agreement with the RV mass. Self-lensing has been seen as brightenings in long-period Kepler binaries (Kruse & Agol 2014). Here, at 8.4 d, it hides the transit almost exactly.

## The white dwarf

The occultation depth is the white dwarf's share of the Kepler-band light. Using blackbodies (430–890 nm, T⋆ = 5,290 K, R_WD = 0.013 R☉), a depth of 150–170 ppm gives T_WD ≈ 4,600–4,900 K. Such a cool white dwarf has been cooling for billions of years, consistent with the system's old-population velocity (γ = −83 km/s).

Kepler-1541 is an eclipsing K dwarf–white dwarf binary seen only through the white dwarf's occultation. Kepler-1541 b should be removed from the list of confirmed planets.

**Figure 1.** (a) Gaia DR4 RVS velocities folded on the Kepler ephemeris (phase 0 = Kepler event), with a circular fit. (b) Kepler photometry folded on the event, in 30-minute bins. (c) The same at phase 0.5. The grey band marks the Kepler transit duration. (`kepler1541.png`)

**Data and code:** Gaia DR4 (nss_two_body_orbit, epoch RVS), Kepler PDCSAP via lightkurve. Scripts: github.com/[repo]/moonshot/kepler1541.

**AI disclosure:** Data queries, analysis code and a first draft of this note were produced with an AI assistant (Claude, Anthropic). The author checked the results and is responsible for the content.

## References

- Agol, E. 2003, ApJ, 594, 449
- Gaia Collaboration 2026, arXiv:2612.06171
- Gajdoš, P., Vaňko, M., & Parimucha, Š. 2019, RAA, 19, 41
- Kruse, E., & Agol, E. 2014, Science, 344, 275
- Morton, T. D., et al. 2016, ApJ, 822, 86
- Nauenberg, M. 1972, ApJ, 175, 417
