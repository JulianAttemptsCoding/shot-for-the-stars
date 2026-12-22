# DRAFT Research Note (RNAAS format): for Julian to review, edit and submit, or not

**Title:** White Dwarfs Posing as Transiting Planets: Six Occulted Companions in Gaia DR4 Orbits

**Author:** Julian [surname, affiliation or "Independent researcher"]

**Abstract (≤150 words):** A white dwarf orbiting a main-sequence star can produce a single shallow, planet-like dip: its own occultation. Gaia DR4 radial velocities reveal this by showing which body is in front. The star is in front of its companion at every dip of the validated planet Kepler-1541 b and of the planet candidates TOI-5761.01, TOI-5307.01, TOI-6493.01 and CTOI 290048573.01. The companion masses are 0.55, 0.58, 0.65, 0.53 and 0.61 M☉, and near-circular orbits without a deep second eclipse exclude normal stars. In CTOI 290048573 the companion outweighs the visible M dwarf. A search of other Gaia orbits found a sixth system, TIC 238067278: a G dwarf with a 0.60 M☉ companion in a 10.29 d orbit, whose dip and GALEX far-ultraviolet flux both imply about 18,000–20,000 K. White-dwarf temperatures range from about 4,300 K to 19,000 K.

## Method

For a transiting companion, the star's radial velocity falls through γ at mid-transit. If it rises instead, the star is in front of its companion at the dip, and the dip is the companion's occultation. A main-sequence companion is fainter per unit area than its host, so its occultation is always shallower than its transit. A lone occultation dip with no transit therefore requires a compact companion. I fitted Keplerian orbits to Gaia DR4 epoch RVs (valid, non-outlier) with P fixed to the photometric ephemeris and bootstrapped them 300 times. I screened all TESS and Kepler/K2 candidates with Gaia epoch RVs for this antiphase signature. As a check of the convention, 658 of 680 (97%) Gaia DR4 eclipsing binaries with circular SB1 orbits, near-main-sequence primaries and one dominant eclipse have the companion in front at that eclipse. None of the 22 exceptions has an eclipse shallower than 3.5%.

## Kepler-1541 b

Kepler-1541 b (KOI-4024.01) was validated statistically (Morton et al. 2016). Gaia Collaboration (2026, Sect. 6.2) found an astrometric orbit at this period with a ~0.5 M☉ dark companion and argued that it is a white dwarf.

The 20 Gaia RVS epochs give K₁ = 47 [43, 53] km/s and e ≈ 0.04. In 97% of bootstraps, the companion is behind the star within 0.1 in phase of the Kepler event, and in front of it in none. With sin i ≈ 1 and M₁ = 0.81 M☉, M₂ = 0.55 [0.49, 0.64] M☉. The star's implied orbit, a₁ = 85 µas, matches the astrometric a₀ = 81 [66, 107] µas.

The 17-quarter Kepler photometry, folded on the Gajdoš et al. (2019) ephemeris, gives a 153 ± 16 ppm dip at the event and −23 ± 16 ppm at phase 0.5 (positive = dimming). A white dwarf crossing the star blocks (R_WD/R⋆)² of its light while its gravitational lens adds 2(R_E/R⋆)² (Agol 2003), where R_E is the Einstein radius. Using the Nauenberg (1972) radius, the net phase-0.5 signal is +45, −15 and −72 ppm for 0.50, 0.55 and 0.60 M☉, consistent with the measured −23 ± 16 ppm and the RV mass. The occultation depth implies T_WD ≈ 4,600–4,900 K (blackbodies), an old white dwarf.

## TOI-5761.01

TOI-5761.01 (TIC 428703516, T = 11.7) is a K1 V star (5,220 K, 0.79 R☉, 0.87 M☉) at 193 pc with a 19.54 d dip, 4,400 ± 360 ppm deep after correction for neighbors' light. The 52 epoch RVs give K₁ = 35.94 [35.61, 36.31] km/s and e = 0.03 [0.02, 0.04], so M₂ = 0.58 M☉. In every bootstrap the star is in front at the dip, with the companion's occultation at phase +0.002. Ground-based data agree: two TRES spectra differ by 68 km/s, out of phase with a transiting companion (D. Latham, ExoFOP-TESS, 2022), against 2K₁ = 72 km/s, and the dip is 19.5 ppt deep in g but 5.7 ppt in i (R. Schwarz, ExoFOP-TESS, 2024), so the hidden body is bluer than the star.

In the TESS 2-min and 200-s data the dip lasts 3.6 h, matching a point-like body crossing behind the star. Its ingress is ≤ 10 min: 45–80 min is disfavoured by Δχ² = 15–24, and a 0.58 M☉ M dwarf would need ≳ 75 min. At phase 0.5 the depth is 140 ± 250 ppm (eight events), whereas an M-dwarf companion in this nearly circular orbit would produce a transit of ≥ 10,000 ppm.

The companion is therefore a white dwarf. At the Gaia distance, 0.55–0.60 M☉ hydrogen-atmosphere models (Bédard et al. 2020) fit the g, i and TESS depths jointly at T_WD ≈ 17,300–19,900 K (χ² ≈ 3.5 for three bands). Self-lensing should make the white dwarf's transit a net ~300 ppm brightening at phase 0.5. Systematics at phase 0.5 are too large to test this. Ultraviolet photometry (the white dwarf should be NUV ≈ 17) or a blue spectrum would confirm it.

## TOI-5307.01 and CTOI 290048573.01

I searched TESS light curves of late-type dwarfs with near-circular Gaia SB1 orbits for dips that occur only when the companion is behind the star. The search recovered the published white dwarf 2M07515777+1807352 (TOI-6936; Motherway et al. 2026) and two planet candidates.

TOI-5307.01 (107 pc) has K₁ = 66.5 km/s at P = 5.29799 d, so M₂ = 0.65 M☉, equal to the star's own mass (0.66 M☉). The dip is 3,580 ± 180 ppm and falls at the companion-behind conjunction to 0.001 ± 0.002 in phase. At phase 0.5 the dip is −3 ± 201 ppm; the white dwarf's transit (≈390 ppm) and its self-lensing (≈400 ppm) should nearly cancel. Public MuSCAT2 observations show depths falling from 17.8 ppt in g to 3.1 ppt in z, and the observers suggested a white-dwarf companion (F. Murgas, ExoFOP-TESS, 2022). At the Gaia distance, a 0.65 M☉ hydrogen-atmosphere model (Bédard et al. 2020) of ≈7,650 K fits all four bands.

TOI-6493.01 (105 pc), an M dwarf of ≈0.6 M☉, came from re-folding the epoch RVs of all TESS candidates. At P = 3.06670 d, K₁ = 72 ± 4 km/s (bootstrap) gives M₂ ≈ 0.53 M☉, behind the star at the dip (phase offset 0.012 ± 0.009). TESS shows 3,200 ± 180 ppm at the dip and −124 ± 175 ppm at phase 0.5. MuSCAT4 depths fall from 15.5 ppt in g to 3.2 ppt in z (R. Schwarz & K. Barkaoui, ExoFOP-TESS, 2024), matching a white dwarf of ≈6,000–6,400 K at the Gaia distance.

CTOI 290048573.01 (56 pc; Feliz et al. 2021) is a 0.38 M☉ M dwarf with K₁ = 115 km/s at P = 1.48339 d. The companion's minimum mass, 0.61 M☉, exceeds the star's, yet it is not seen. TESS shows a flat 5,630 ± 230 ppm dip over 51 events, at the companion-behind conjunction to 0.001 ± 0.002 in phase, implying ≈4,300 K. At phase 0.5 there is a tentative second dip. Its depth depends on the pipeline and baseline (≈1,100–2,000 ppm in SPOC, ≈700–1,050 ppm in QLP; 1–6 times the off-eclipse scatter), against ≈700–1,000 ppm expected for the white dwarf's transit minus self-lensing. If real, a joint fit gives a companion radius of ≈0.012–0.018 R☉, as expected for a white dwarf.

## TIC 238067278

The same search of 498 FGK dwarfs (P = 8–30 d) recovered TOI-5761.01 as its strongest hit. One further system passed all follow-up tests: TIC 238067278 (Gaia DR4 5504808387274770944, G = 11.9), a G dwarf at 291 pc.

The 35 epoch RVs, folded on the TESS period, give K₁ = 42.3 ± 0.6 km/s with the companion behind the star at the dip. For M₁ = 1.03 M☉, M₂ = 0.60 ± 0.02 M☉. The dip lasts 2.9 h and repeats with P = 10.2869 d and T₀ = BTJD 2993.870. Difference images from nine sectors place it on this star, not on the similarly bright star 30″ away, with a depth of 1,543 ± 63 ppm. Other baselines and quality cuts give 1,500–1,830 ppm, always at least 10 times the off-eclipse scatter. Half an orbit later no variant shows a significant change (−90 to +90 ppm, each ± 110–200), whereas a 0.6 M☉ dwarf would cause an eclipse deeper than 10%.

GALEX detects the star at FUV = 17.66 ± 0.05, far brighter than a G dwarf. For a 0.60 M☉ hydrogen-atmosphere white dwarf (Bédard et al. 2020 models), the dip implies 17,800–20,200 K (the full depth range) and the FUV flux 19,100 [18,200, 20,000] K, in agreement. The star is not in the TESS or Gaia DR3 eclipsing-binary catalogs (Prša et al. 2022; Gaia Collaboration 2022), but it may appear in UV-excess samples. A spectrum in the blue or ultraviolet would confirm it.

**Figure 1.** Rows, top to bottom: Kepler-1541, TOI-5761.01, TOI-5307.01, TOI-6493.01, CTOI 290048573.01 and TIC 238067278 (last four: TESS QLP flux; the TOI-5761.01 panel mixes light curves with and without correction for neighbors' light, so it understates the depth). (a) Gaia DR4 RVS velocities folded on the photometric ephemeris (phase 0 = observed dip), with a circular fit. (b) Photometry at the dip, in 8- to 30-minute bins. (c) The same at phase 0.5. The grey band marks the dip duration.

**Data and code:** Gaia DR4 (nss_two_body_orbit, epoch RVS), Kepler and TESS light curves (MAST), GALEX, ExoFOP-TESS (TRES, LCOGT, MuSCAT2, MuSCAT4). Scripts: https://github.com/JulianAttemptsCoding/shot-for-the-stars/tree/claude/moonshot/moonshot (folders kepler1541, wd_candidates and wd_rvfirst).

**AI disclosure:** Data queries, analysis code and a first draft of this note were produced with an AI assistant (Claude, Anthropic). The author checked the results and is responsible for the content.

## References

- Agol, E. 2003, ApJ, 594, 449
- Bédard, A., et al. 2020, ApJ, 901, 93
- Feliz, D. L., et al. 2021, arXiv:2103.05647
- Gaia Collaboration 2022, VizieR Online Data Catalog, I/358
- Gaia Collaboration 2026, arXiv:2612.06171
- Gajdoš, P., Vaňko, M., & Parimucha, Š. 2019, RAA, 19, 41
- Morton, T. D., et al. 2016, ApJ, 822, 86
- Motherway, E., et al. 2026, arXiv:2601.14378
- Nauenberg, M. 1972, ApJ, 175, 417
- Prša, A., et al. 2022, ApJS, 258, 16
