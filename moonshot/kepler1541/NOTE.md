# DRAFT paper for a refereed journal (CAOSP suggested): for Julian to review, edit and submit, or not

**Title:** White Dwarfs Occulted by Their Stars in Kepler-1541, CTOI 290048573 and TIC 238067278

**Author:** Julian Juan (independent researcher)

**Abstract:** A white dwarf that passes behind its companion star causes a shallow dip that can look like a transiting planet. Radial velocities tell the two apart, because they show which body is in front at the dip. I used the epoch velocities of Gaia DR4 with Kepler and TESS photometry to study three such systems. In Kepler-1541 the companion is behind the star at the event that was validated as the planet Kepler-1541 b. The Gaia Collaboration had already argued from astrometry that this companion is a white dwarf; the velocities show that the event is its occultation and not a transit. For CTOI 290048573.01, a planet candidate around an M dwarf, and TIC 238067278, a G dwarf, I found no earlier white-dwarf identification. The companion masses are 0.55 ± 0.07, 0.58 ± 0.03 and 0.60 ± 0.02 M☉, given model or empirical masses of the visible stars. No deep eclipse is seen when the companion is in front, which excludes a normal star. The depths of the occultations imply white-dwarf temperatures of about 4,800, 4,700 and 17,600 K. For TIC 238067278 the GALEX far-ultraviolet flux gives 17,800–19,700 K independently.

## Introduction

A main-sequence star is brighter per unit area than a cooler companion. When a binary shows only one eclipse per orbit, that eclipse is therefore normally the one in which the companion passes in front. A white dwarf breaks this rule. It is so small that it blocks almost no light when it is in front, but its own light disappears when it goes behind the star. If the white dwarf supplies a small part of the total light, the result is a single flat dip with the depth of a planet transit.

Velocities resolve the ambiguity. At a transit the velocity of the star falls through the systemic value; at an occultation of the companion it rises. This test is not new. Santerne et al. (2013) described velocities in antiphase with the ephemeris for binaries that show only their secondary eclipse, and Muirhead et al. (2013) used the velocity phase to show that the planet candidate KOI-256.01 is a white dwarf passing behind an M dwarf. After Gaia DR4 released epoch velocities on 2 December 2026, several authors compared them with TESS and Kepler ephemerides. Binnenfeld et al. (2026) fitted velocities at TESS periods. Stinga (2026) marked on which side the companion lies for open TESS candidates, MV2 (2026) named six white-dwarf candidates in this way, Daniel (2026) treated hot companions of A and F stars, and Canli (2026) covered community, K2 and Kepler candidates.

I applied the test to TESS, community and Kepler/K2 candidates with Gaia epoch velocities, and searched stars with Gaia single-lined orbits for dips that occur only when the companion is behind. The search also recovered TOI-5761.01, TOI-6493.01, TOI-5307.01 and TOI-6936.01. These are not discussed further, because others had proposed a white dwarf in each of them (MV2 2026; Fung 2026a; observers' notes on ExoFOP-TESS; Motherway et al. 2026). I did not study three further candidates of MV2 (TOI-6225.01, TOI-7689.01 and TOI-7723.01). This paper covers the three remaining systems.

## Data and method

**Velocities.** I used the Gaia DR4 epoch velocities that are flagged valid and are not flagged as outliers. A Keplerian orbit with a free jitter term was fitted by Markov chain Monte Carlo, with the period and the time of the dip taken from the photometry but the orbital phase left free. The time at which the companion is behind the star then follows from the velocities alone. As a check of the sign convention, I compared Gaia DR4 eclipsing binaries that have circular single-lined orbits, near-main-sequence primaries and one dominant eclipse. In 658 of 680 (97%) the companion is in front at that eclipse, as expected. The 22 exceptions all have eclipses deeper than 3.5%.

**Photometry.** Kepler-1541 was measured in the PDCSAP light curves of 17 Kepler quarters. For the two TESS stars I made light curves from the full-frame images by fitting the point-spread functions of the star and its neighbors, and compared them with the QLP and TESS-SPOC products. Each depth is the median over 36 combinations of window, baseline and detrending. The error is the scatter of the same measurement at other orbital phases.

**White-dwarf temperatures.** The depth gives the share of the white dwarf in the total light. With the brightness of the system and the Gaia parallax this becomes an absolute magnitude, which I compared with the hydrogen-atmosphere (DA) and helium-atmosphere (DB) models of Bédard et al. (2020).

## Results

Tab. 1 lists the results, and Fig. 1 shows the velocities and the dips. Kepler-1541 is Gaia DR4 2131643641112197888, CTOI 290048573 is Gaia DR4 6803255276634099456, and TIC 238067278 is Gaia DR4 5504808387274770944. The temperatures in the table are for hydrogen-atmosphere (DA) white dwarfs of 0.60 M☉.

**Table 1.** Orbits, companion masses and depths of the dips.

| | Kepler-1541 | CTOI 290048573 | TIC 238067278 |
|---|---|---|---|
| P (d) | 8.406934 ± 0.000034 | 1.4833884 ± 0.0000005 | 10.286921 ± 0.000018 |
| Mid-dip (BJD − 2,450,000) | 5714.6434 ± 0.0020 | 10173.4784 ± 0.0002 | 10004.1569 ± 0.0008 |
| Velocities used | 20 | 28 | 35 |
| K₁ (km/s) | 46.4 ± 3.8 | 116.1 ± 2.8 | 42.2 ± 0.6 |
| e (95% limit) | < 0.18 | < 0.07 | < 0.05 |
| Time offset (h) | −1.6 ± 3.7 | +0.1 ± 0.2 | −0.7 ± 1.4 |
| M₁ adopted (M☉) | 0.85 ± 0.05 | 0.318 ± 0.012 | 1.05 ± 0.06 |
| M₂ (M☉) | 0.55 ± 0.07 | 0.58 ± 0.03 | 0.60 ± 0.02 |
| Dip depth (ppm) | 168 ± 15 | 5,900 ± 400 | 1,560 ± 90 |
| Depth at phase 0.5 (ppm) | −34 ± 15 | 1,300 ± 390 | −14 ± 82 |
| White-dwarf temperature (K) | 4,840 ± 120 | 4,650 ± 110 | 17,640 ± 770 |

The time offset is the time at which the velocities put the companion behind the star, minus the time of the dip. It is consistent with zero, so in all three systems the companion is behind the star at the dip. A fit that forces it in front, with any eccentricity up to 0.9, is worse by 23, 54 and 70 in ln L.

### Kepler-1541

Kepler-1541 b (KOI-4024.01) was validated statistically as a planet (Morton et al. 2016). The Gaia Collaboration (2026a, Sect. 6.2) found a low-significance astrometric orbit at this period and argued that the companion is a white dwarf of about 0.5 M☉. A second Gaia paper lists a velocity orbit (Gaia Collaboration 2026b). The NASA Exoplanet Archive no longer lists the planet.

The first Gaia paper matched a predicted transit to the Kepler epoch. Astrometry alone cannot make this distinction: adding 180° to both the ascending node and the argument of periastron leaves the orbit on the sky unchanged and swaps front and back. The velocities remove the ambiguity and put the star in front at the Kepler event. The event is the occultation of the white dwarf. The 16 epochs that Gaia flags as invalid were not used, but they show the same phase with K₁ = 45 ± 8 km/s. Canli (2026) also found the dip at the opposite conjunction and drew no conclusion, because the Gaia orbits of this star disagree. DR4 contains three: a velocity orbit with P = 8.4060 ± 0.0027 d and K₁ = 39.2 ± 4.7 km/s, and astrometric orbits with 8.4076 ± 0.0019 d and 11.460 ± 0.004 d. The first two agree with the Kepler period and with my fit. The third agrees with neither.

When the white dwarf is in front, it blocks a part of the star's light, while its gravity magnifies the star by about 2(R_E/R⋆)², where R_E is the Einstein radius (Agol 2003). For 0.55 M☉ the two effects are 282 and 279 ppm and cancel. For 0.49 and 0.62 M☉ the net dimming is +83 and −70 ppm. The measured −34 ± 15 ppm agrees with the mass from the velocities.

### CTOI 290048573

This star lies at 56 pc. Its dip was listed as a planet candidate by Feliz et al. (2021). Shahaf et al. (2026) found that neither one main-sequence star nor a close pair of such stars explains the Gaia astrometric orbit, and Fung (2026b) lists the star among dwarfs with dark companions. I found no earlier link between the companion and the dip.

The absolute K magnitude of 6.79 gives a stellar mass of 0.318 M☉ (Mann et al. 2019). The companion is 1.8 times as massive as the visible star, but its light is not seen in the Gaia spectra. An ordinary star of 0.58 M☉ would outshine the M dwarf. With the Gaia FLAME mass of 0.379 M☉ for the visible star, the companion mass would be 0.62 M☉.

The dip has the same depth in four reductions (5,600–6,400 ppm) and in odd and even events. Half an orbit later there is a second, shallower dip of 1,300 ± 390 ppm in my light curves, and of 1,400 and 1,960 ppm in the QLP and TESS-SPOC data. The expected value for a 0.58 M☉ white dwarf crossing the star is about 1,100 ppm, from 1,560 ppm blocked and 460 ppm of lensing. The detection is only about three times the scatter, so I treat it as tentative. Kadlec (2026) reports no eclipse at the Gaia period; that search may not have been sensitive to dips this shallow.

### TIC 238067278

Gaia DR3 and DR4 list this G dwarf (G = 11.9, 291 pc) as a single-lined binary. I found no earlier report of the dip or of a white dwarf.

The dip lasts 2.9 h and was seen in 31–35 events, with equal depth in odd and even events. A neighbor of similar brightness lies 30″ away. The separate light curve of that neighbor shows −11 ± 49 ppm at the times of the dips, so the signal belongs to the target. The QLP light curves give 1,780 ± 140 ppm. Half an orbit later I find −14 ± 82 ppm, where a white dwarf of this mass should give −65 ppm.

GALEX measured a far-ultraviolet magnitude of 17.66 ± 0.05, much brighter than a G dwarf. For a 0.60 M☉ DA white dwarf this corresponds to 17,800 K without extinction and 19,700 K with E(B−V) = 0.06. The dip gives 17,640 ± 770 K. The two estimates use different data and agree.

## Why the companions are white dwarfs

The orbits are nearly circular, so a companion that is hidden behind the star must also pass in front of it. A main-sequence star with the mass found here would then block about 40% of the light of Kepler-1541 or TIC 238067278, and could cover the smaller CTOI 290048573 completely. The dimming seen at that time is below 0.03% in the first two systems and about 0.1% in the third. A close pair of low-mass stars would cause deep eclipses as well. Known neutron stars and black holes are heavier than about 1.1 M☉, and they would not supply the light that disappears in the dip. A white dwarf fits the masses, the missing eclipse, the depth and, for TIC 238067278, the ultraviolet flux.

## Limits

- The masses scale with the adopted masses of the visible stars, which are model or empirical values. The orbits were assumed to be close to edge-on, as the dips require.
- The temperatures depend on the white-dwarf radius from the models. For 0.55 and 0.65 M☉ they change by about 130 K for the two cool white dwarfs and by 1,400 K for TIC 238067278.
- Kepler-1541 and CTOI 290048573 have no ultraviolet or blue measurement of the white dwarf. A depth in the g band or a blue spectrum would test the identification.
- Earlier claims were searched in ExoFOP, VizieR, the NASA Exoplanet Archive, arXiv and public Zenodo files up to 25 December 2026. The search was not complete, and tables that are not public yet may contain these stars.

**Figure 1.** (a) Gaia DR4 velocities folded on the photometric period, with a circular fit. The dip is at phase 0. (b) Kepler (top row) and TESS QLP photometry around the dip. The grey band marks its duration. (c) The same half an orbit later.

**Data and code:** Gaia DR4, MAST (Kepler, TESS, GALEX). Scripts: https://github.com/JulianAttemptsCoding/shot-for-the-stars/tree/claude/moonshot/moonshot (folders kepler1541 and wd_rvfirst).

**AI disclosure:** An AI assistant (Claude, Anthropic) produced the data queries, the analysis code and the first draft. The author checked the results and is responsible for the content.

**Acknowledgements:** This work has made use of data from the European Space Agency (ESA) mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC), and of data collected by the Kepler, TESS and GALEX missions, obtained from the MAST archive. This research has made use of the NASA Exoplanet Archive and of the Exoplanet Follow-up Observation Program (ExoFOP; DOI: 10.26134/ExoFOP5) website.

## References

- Agol, E. 2003, ApJ, 594, 449
- Bédard, A., et al. 2020, ApJ, 901, 93
- Binnenfeld, A., et al. 2026, arXiv:2612.03385
- Canli, A. 2026, Zenodo, doi:10.5281/zenodo.25580018
- Daniel, N. 2026, Zenodo, doi:10.5281/zenodo.25530311
- Feliz, D. L., et al. 2021, AJ, 161, 247
- Fung, W. C. W. 2026a, https://skydex.org/gaia-dr4-548058859427458688
- Fung, W. C. W. 2026b, https://skydex.org/gaia-dr4-tess-four-ellipsoidal-compact-binaries
- Gaia Collaboration 2026a, arXiv:2612.06171
- Gaia Collaboration 2026b, arXiv:2612.15775
- Kadlec, R. 2026, Zenodo, doi:10.5281/zenodo.25594562
- Mann, A. W., et al. 2019, ApJ, 871, 63
- Morton, T. D., et al. 2016, ApJ, 822, 86
- Motherway, E., et al. 2026, AJ, 171, 159
- Muirhead, P. S., et al. 2013, ApJ, 767, 111
- MV2 of Munim, Inc. 2026, Zenodo, doi:10.5281/zenodo.25277292
- Santerne, A., et al. 2013, A&A, 557, A139
- Shahaf, S., et al. 2026, arXiv:2612.15890
- Stinga, S. I. 2026, Zenodo, doi:10.5281/zenodo.24857121
