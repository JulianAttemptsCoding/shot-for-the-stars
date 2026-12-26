# DRAFT paper for a refereed journal (CAOSP suggested): for Julian to review, edit and submit, or not

**Title:** Masses and Radii of Eight Low-mass Stars Eclipsing Sun-like Stars on 30–70 Day Orbits, from Gaia DR4 and TESS

**Author:** Julian Juan (independent researcher)

**Abstract:** I searched TESS photometry of 13,036 stars with Gaia DR4 single-lined spectroscopic orbits (periods 30–300 d) for eclipses at the predicted conjunctions. After vetting, 72 systems that are absent from the main eclipsing-binary catalogs show eclipses. Of these, 46 had been listed as eclipsing before, most of them in public deposits of September–December 2026, 6 more had been listed as unconfirmed candidates, and I found no earlier listing for 20. For eight systems, four of them without an earlier listing, I fitted the TESS eclipses together with the Gaia epoch velocities. The companions have masses of 0.24–0.48 M☉ and radii of 0.26–0.46 R☉, given model-based masses and radii of the primaries. Secondary eclipses are seen in four systems. On these wide orbits tides and irradiation are weak. The radii are on average 2.6 ± 1.5% larger than a 5 Gyr model isochrone. The same method applied to a published system reproduces its mass but gives a radius 8% too small, so I do not claim that the radii differ from the models.

## Introduction

Low-mass stars in close binaries are often larger than models predict, possibly because tides keep them active. Companions on wide orbits test this, but few with periods above 30 d have been measured (e.g., Lendl et al. 2020; Gill et al. 2020, 2022). Gaia DR4 provides thousands of spectroscopic orbits in this period range, and TESS has observed most of these stars.

## Search

I selected Gaia DR4 SB1-type orbits (`nss_two_body_orbit`) with periods of 30–300 d, significance above 10 and minimum companion masses of 0.05–1.4 M☉, and predicted the times at which the companion passes in front. Up to four TESS sectors per star (TESS-SPOC or QLP) were searched for dips near those times. Candidates were then checked in all available sectors for repeated dips of equal depth at the Gaia period, or one very strong dip where only one crossing was observed, and in TESS pixels for dimming centered on the star.

## Earlier listings

Systems were compared with five eclipsing-binary catalogs, the AAVSO VSX (copy of 18 October 2026), the TOI and CTOI lists, the Gaia DR4 variability tables, and about 3,300 data files from Zenodo records, including older versions. Several groups ran closely related searches (Banyal et al. 2026; Chopard-Vilhem 2026a, 2026b; Dmitriev 2026; Kadlec 2026a, 2026b; Kapsoulis 2026; Liendo 2026; Mukhanov 2026; Tekulapally 2026; Wallner 2026; Wurmser 2026). In all, 46 of the 72 had been listed as eclipsing and 6 more as unconfirmed candidates. The Gaia DR4 classifier puts three of the 72 (TIC 46744354, 23474553 and 192845785) in its planet-transit class, without a period.

Four of the eight systems measured here had been listed before:

- TIC 46744354 is in the first version of Mukhanov (2026; doi:10.5281/zenodo.24874720) with the same period and eclipses. It was left out of later versions because of its Gaia class.
- TIC 389013422 was listed as a candidate with P = 39.542 d (Dmitriev 2026).
- TIC 67669587 was tagged as an eclipsing binary by Planet Hunters TESS volunteers in November 2020, from the same single eclipse and without a period (Talk subject 52582893). Awasthi (2026) lists it as an eclipsing-binary candidate from the same TESS sector, with P = 13.4334 d, which the Gaia orbit rules out.
- TIC 198362901 is an eclipsing low-mass binary in the SuperWASP false-positive catalog (Schanche et al. 2019), with P = 12.054 d. The true period is three times longer: TESS shows 6.4% eclipses every 36.162 d, matching the Gaia orbit, and nothing in 35 windows at the other two thirds of the orbit.

I found no earlier listing for TIC 466336052, 34308477, 115944079 and 149847663.

## Masses and radii

Tab. 1, Tab. 2 and Fig. 1 show the results. The eclipses were fitted jointly with the Gaia DR4 epoch velocities that are flagged valid and are not outliers. The free parameters were the time of eclipse, the period, the radius ratio, the impact parameter, the orbit, a velocity jitter, the limb darkening and the share of the companion in the light. Each eclipse had its own quadratic baseline. The TESS light curves were corrected for light from neighbors. The mass of the primary had a Gaussian prior from Gaia and TIC values, with an error of at least 7%. The radius had a prior from the K magnitude, the temperature and the Gaia parallax. The posterior was sampled with an ensemble sampler (emcee; Foreman-Mackey et al. 2013). For stars with more than six observed eclipses, six spread over the full time span were fitted. TIC 67669587 has only one, so its period had a Gaussian prior from the Gaia catalog, 70.090 ± 0.035 d. That period comes from the same velocities that are fitted here. Without the prior the fit gives P = 70.091 ± 0.009 d and changes M₂ by 0.4% and R₂ by 0.1%.

I also searched for secondary eclipses, in which the companion passes behind the primary, around the time that the velocities and the primary eclipses predict. Four systems show them, with similar depths in every sector. In TIC 46744354 and 198362901 they fall within 1.2σ of the predicted time. In TIC 115944079 and 149847663 they fall 0.7 d and 1.0 d from it, about 3σ, and the velocities of these two stars scatter by 2.5–3 km/s more than their errors. I therefore call these two secondary eclipses probable. Fits without them change M₂ by +6% and +1%, and R₂ by −1% in both, all within the errors. The secondary eclipses of TIC 46744354, 115944079 and 149847663 were included in the fit. TIC 198362901 shows them in 20 sectors; they were left out of its fit, because one of the six selected windows is damaged by a trend in the light curve.

In the four other systems a missing secondary eclipse says little. TESS has no usable data near the predicted time for TIC 466336052 (nearest point 0.6 d away) and TIC 34308477 (7.7 d away), and data for only a part of the allowed times for TIC 67669587. The time was well covered only for TIC 389013422; there the eclipse may be grazing.

An earlier fit with separate code, which used the Gaia catalog orbits instead of the epoch velocities, gave the masses and radii of the eight companions to within 9% in mass and 4% in radius of the values in Tab. 2.

As an external test I applied the same program to TIC 320687387 (Gill et al. 2022). It gives 0.093 ± 0.008 M☉ and 0.107 ± 0.004 R☉. The published values are 96.2 Jupiter masses (0.092 M☉) and 0.117 R☉. The mass agrees. The radius is 8% too small, 2.7 times my formal error. Gill et al. fitted additional diluting light in the TESS data and I did not, which may explain a part of this. One system cannot show how large the systematic error is in general.

**Table 1.** Eclipse times and orbits of the eight systems.

| TIC | Gaia DR4 | G | P (d) | T₀ (BJD) | N₁ | N₂ | K₁ (km/s) | e |
|---|---|---|---|---|---|---|---|---|
| 46744354 | 2996021717990627328 | 11.2 | 43.0621 | 2459226.301 | 2 | 3 | 11.9 ± 0.2 | 0.10 ± 0.01 |
| 389013422 | 5194904540995596544 | 11.0 | 39.5426 | 2459339.454 | 5 | 0 | 14.0 ± 0.4 | 0.18 ± 0.02 |
| 466336052 | 2701727810087638016 | 11.5 | 32.1392 | 2460557.684 | 2 | 0 | 14.1 ± 0.4 | 0.24 ± 0.02 |
| 34308477 | 3192336529831629056 | 11.7 | 49.3168 | 2458442.698 | 2 | 0 | 13.2 ± 0.6 | 0.30 ± 0.02 |
| 115944079 | 5004789157961968640 | 12.6 | 30.4780 | 2458374.585 | 3 | 3 | 21.1 ± 1.1 | 0.53 ± 0.01 |
| 67669587 | 5028374919329160320 | 11.5 | 70.09* | 2459119.000 | 1 | 0 | 24.1 ± 0.9 | 0.70 ± 0.01 |
| 198362901 | 1432286209266157696 | 11.9 | 36.1618 | 2460584.840 | 6 | 0 | 24.2 ± 0.7 | 0.61 ± 0.01 |
| 149847663 | 5089212645744372992 | 11.6 | 31.5467 | 2458431.015 | 2 | 2 | 24.6 ± 0.5 | 0.25 ± 0.01 |

**Table 2.** Masses and radii of the eight systems.

| TIC | M₁ (M☉) | R₁ (R☉) | M₂ (M☉) | R₂ (R☉) | Secondary depth (ppm) |
|---|---|---|---|---|---|
| 46744354 | 1.14 ± 0.07 | 1.42 ± 0.03 | 0.242 ± 0.012 | 0.261 ± 0.005 | 1,300 ± 170 |
| 389013422 | 1.09 ± 0.06 | 1.06 ± 0.02 | 0.272 ± 0.012 | 0.284 ± 0.012 | not detected |
| 466336052 | 1.18 ± 0.07 | 1.44 ± 0.03 | 0.261 ± 0.012 | 0.283 ± 0.006 | no data |
| 34308477 | 1.16 ± 0.08 | 1.40 ± 0.03 | 0.278 ± 0.018 | 0.302 ± 0.007 | no data |
| 115944079 | 1.05 ± 0.06 | 1.14 ± 0.02 | 0.326 ± 0.024 | 0.309 ± 0.006 | 5,000 ± 490 |
| 67669587 | 0.82 ± 0.05 | 0.72 ± 0.02 | 0.379 ± 0.016 | 0.373 ± 0.009 | incomplete data |
| 198362901 | 1.25 ± 0.07 | 1.53 ± 0.03 | 0.415 ± 0.020 | 0.368 ± 0.008 | 5,300 ± 230 |
| 149847663 | 1.09 ± 0.06 | 1.21 ± 0.02 | 0.477 ± 0.020 | 0.465 ± 0.009 | 6,900 ± 380 |

In Tab. 1, P and T₀ are the period and the time of a primary eclipse. N₁ and N₂ are the numbers of primary and secondary eclipses in the fit. The asterisk marks the star with a single eclipse, whose period has a Gaia prior.

Compared with a 5 Gyr solar-metallicity isochrone (Baraffe et al. 2015), the weighted mean radius excess is 2.6 ± 1.5% (χ² = 7.1 for 7 degrees of freedom). This is smaller than the 8% discrepancy in the external test. The sample therefore gives no evidence for radii different from the models.

## Limits

- The masses and radii of the primaries are model-based, not measured. Errors in them carry over to M₂ and R₂.
- All eight have less than 4% contaminating light from Gaia neighbors, but none has high-resolution imaging, so an unresolved companion could bias them.
- Period, eclipse and orbit agree in each system, but spectra that show both stars would be needed for masses without a model.
- The search for earlier listings was not complete. Being unlisted is not proof of novelty.

**Figure 1.** Top: TESS primary eclipses (points) and fitted models (lines). Panels a to h follow the order of Tab. 1. Bottom: masses and radii of the same companions, and the 5 Gyr isochrone of Baraffe et al. (2015).

**Data and code:** https://github.com/JulianAttemptsCoding/shot-for-the-stars/tree/claude/moonshot/moonshot (folder longp_eb for the fits; selflens for the search, where `front_final.csv` lists all 72 systems).

**AI disclosure:** Under the direction of the author, AI assistants (mainly Claude, Anthropic) did the searches and the analysis and wrote the code and the text. The main numbers were recomputed with separately written programs, also by AI assistants, in part by a second system (OpenAI Codex). The author is responsible for the content.

**Acknowledgements:** This work has made use of data from the European Space Agency (ESA) mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC), and of data collected by the TESS mission, obtained from the MAST archive. It has made use of the VizieR catalogue access tool and of the International Variable Star Index (VSX) database, operated at AAVSO.

## References

- Awasthi, R. 2026, Zenodo, doi:10.5281/zenodo.20481440
- Banyal, R. K., et al. 2026, Zenodo, doi:10.5281/zenodo.24547891
- Baraffe, I., et al. 2015, A&A, 577, A42
- Chopard-Vilhem, T. 2026a, Zenodo, doi:10.5281/zenodo.22998328
- Chopard-Vilhem, T. 2026b, Zenodo, doi:10.5281/zenodo.23342415
- Dmitriev, S. 2026, Zenodo, doi:10.5281/zenodo.25322567
- Foreman-Mackey, D., et al. 2013, PASP, 125, 306
- Gill, S., et al. 2020, MNRAS, 495, 2713
- Gill, S., et al. 2022, MNRAS, 513, 1785
- Kadlec, R. 2026a, Zenodo, doi:10.5281/zenodo.24881307
- Kadlec, R. 2026b, Zenodo, doi:10.5281/zenodo.25320279
- Kapsoulis, D. 2026, Zenodo, doi:10.5281/zenodo.25305276
- Lendl, M., et al. 2020, MNRAS, 492, 1761
- Liendo, E. D. 2026, Zenodo, doi:10.5281/zenodo.25426672
- Mukhanov, M. 2026, Zenodo, doi:10.5281/zenodo.24874719
- Schanche, N., et al. 2019, MNRAS, 488, 4905
- Tekulapally, A. 2026, Zenodo, doi:10.5281/zenodo.25226268
- Wallner, J. 2026, Zenodo, doi:10.5281/zenodo.24677051
- Wurmser, A. 2026, Zenodo, doi:10.5281/zenodo.25239103
