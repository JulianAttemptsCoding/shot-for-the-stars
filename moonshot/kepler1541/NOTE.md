# DRAFT Research Note (RNAAS format): for Julian to review, edit and submit, or not

**Title:** Occulted White Dwarfs Masquerading as Transiting Planets: Kepler-1541 b and TOI-5761.01

**Author:** Julian [surname, affiliation or "Independent researcher"]

**Abstract (≤150 words):** A white dwarf orbiting a main-sequence star can produce a single shallow, planet-like dip: its own occultation. Its transit can be hidden by self-lensing. Gaia DR4 radial velocities tell the two conjunctions apart. For the validated planet Kepler-1541 b, they show that the star is in front of its companion at every Kepler event. The companion mass is 0.55 [0.49, 0.64] M☉. The Kepler dip (150 ppm) is therefore the occultation of a cool (≈4,700 K) white dwarf, and the transit half an orbit later is flat (−23 ± 16 ppm), as self-lensing predicts. The planet candidate TOI-5761.01 shows the same pattern: a K dwarf with a 0.58 M☉ companion in a circular 19.5 d orbit, a 3,800 ppm dip with sharp edges, and no eclipse half an orbit later. That points to a ≈15,000 K white dwarf.

## Method

For a transiting companion, the star's radial velocity falls through γ at mid-transit. If it rises instead, the star is in front of its companion at the dip, and the dip is the companion's occultation. A main-sequence companion is fainter per unit area than its host, so its occultation is always shallower than its transit. A lone occultation dip with no transit therefore requires a compact, hot companion. I fitted Keplerian orbits to Gaia DR4 epoch RVs (valid, non-outlier) with P fixed to the photometric ephemeris and bootstrapped them 300 times. I screened all TESS and Kepler/K2 candidates with Gaia epoch RVs for this antiphase signature. As a check of the convention, 658 of 680 (97%) Gaia DR4 eclipsing binaries with circular SB1 orbits, near-main-sequence primaries and one dominant eclipse have the companion in front at that eclipse. None of the 22 exceptions has an eclipse shallower than 3.5%.

## Kepler-1541 b

Kepler-1541 b (KOI-4024.01) was validated statistically (Morton et al. 2016). Gaia Collaboration (2026, Sect. 6.2) found an astrometric orbit at this period with a ~0.5 M☉ dark companion and argued that it is a white dwarf. Astrometry alone cannot tell which conjunction is which (ω → ω+π, Ω → Ω+π).

The 20 Gaia RVS epochs give K₁ = 47 [43, 53] km/s and e ≈ 0.04. In 97% of bootstraps, the companion is behind the star within 0.1 in phase of the Kepler event, and in front of it in none. The catalog SB1 solution agrees independently. With sin i ≈ 1 and M₁ = 0.81 M☉, M₂ = 0.55 [0.49, 0.64] M☉. The star's implied orbit, a₁ = 85 µas, matches the astrometric a₀ = 81 [66, 107] µas.

The 17-quarter Kepler photometry, folded on the Gajdoš et al. (2019) ephemeris, gives a 153 ± 16 ppm dip at the event and −23 ± 16 ppm at phase 0.5 (positive = dimming). A white dwarf crossing the star blocks (R_WD/R⋆)² of its light while its gravitational lens adds 2(R_E/R⋆)² (Agol 2003), where R_E is the Einstein radius. Using the Nauenberg (1972) radius, the net phase-0.5 signal is +45, −15 and −72 ppm for 0.50, 0.55 and 0.60 M☉, consistent with the measured −23 ± 16 ppm and the RV mass. The occultation depth implies T_WD ≈ 4,600–4,900 K (blackbodies), an old white dwarf. This fits the systemic velocity of −83 km/s.

## TOI-5761.01

TOI-5761.01 (TIC 428703516, T = 11.7) is a K1 V star (5,220 K, 0.79 R☉) at 193 pc with a 19.54 d, 3,800 ppm dip. It is flagged as an ambiguous planet candidate. Gaia DR4 lists an SB1 orbit (significance 92). The 52 epoch RVs give K₁ = 35.94 [35.61, 36.31] km/s and e = 0.03 [0.02, 0.04], so M₂ = 0.58 M☉. In every bootstrap the star is in front at the dip, with the companion's occultation at phase +0.002.

In the TESS 2-min and 200-s data the dip lasts 3.6 h, matching a point-like body crossing behind the star. Its ingress is ≤ 10 min: 45–80 min is disfavoured by Δχ² = 15–24, and a 0.58 M☉ M dwarf would need ≳ 75 min. At phase 0.5 the flux dips by 519 ± 414 ppm (empirical error), whereas an M-dwarf companion in this nearly circular orbit would produce a transit of ≥ 10,000 ppm.

The companion is therefore a white dwarf. Its TESS-band flux share implies T_WD ≈ 15,000 K. Self-lensing should make the white dwarf's transit a net ~300 ppm brightening at phase 0.5. The data lie 2σ below this, but the phase-0.5 flux is limited by systematics: single events differ by up to 1.5 ppt between TESS pipelines. So the lensing signal is not yet tested. Ultraviolet photometry (the white dwarf should be NUV ≈ 16) or a blue spectrum would confirm it.

**Figure 1.** Rows: Kepler-1541 (top) and TOI-5761.01 (bottom). (a) Gaia DR4 RVS velocities folded on the photometric ephemeris (phase 0 = observed dip), with a circular fit. (b) Photometry at the dip, in 30-minute bins. (c) The same at phase 0.5. The grey band marks the dip duration.

**Data and code:** Gaia DR4 (nss_two_body_orbit, epoch RVS), Kepler and TESS light curves via lightkurve. Scripts: https://github.com/JulianAttemptsCoding/shot-for-the-stars/tree/claude/moonshot/moonshot/kepler1541 and https://github.com/JulianAttemptsCoding/shot-for-the-stars/tree/claude/moonshot/moonshot/wd_candidates.

**AI disclosure:** Data queries, analysis code and a first draft of this note were produced with an AI assistant (Claude, Anthropic). The author checked the results and is responsible for the content.

## References

- Agol, E. 2003, ApJ, 594, 449
- Gaia Collaboration 2026, arXiv:2612.06171
- Gajdoš, P., Vaňko, M., & Parimucha, Š. 2019, RAA, 19, 41
- Morton, T. D., et al. 2016, ApJ, 822, 86
- Nauenberg, M. 1972, ApJ, 175, 417
