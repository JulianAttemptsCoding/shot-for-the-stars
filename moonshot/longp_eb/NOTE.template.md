# DRAFT paper for a refereed journal (CAOSP suggested): for Julian to review, edit and submit, or not

**Title:** Masses and Radii of Eight Low-mass Stars Eclipsing Sun-like Stars on 30–70 Day Orbits, from Gaia DR4 and TESS

**Author:** Julian Juan (independent researcher)

**Abstract:** I searched TESS photometry of 13,036 stars with Gaia DR4 single-lined spectroscopic orbits (periods 30–300 d) for eclipses at the predicted conjunctions. After vetting, 72 systems that are absent from the main eclipsing-binary catalogs show eclipses. Of these, 46 had been listed as eclipsing before, most of them in public deposits of September–December 2026, 6 more had been listed as unconfirmed candidates, and I found no earlier listing for 20. For eight systems, four of them without an earlier listing, I fitted the TESS eclipses together with the Gaia epoch velocities. The companions have masses of @MLO@–@MHI@ M☉ and radii of @RLO@–@RHI@ R☉, given model-based masses and radii of the primaries. @SECABS@ On these wide orbits tides and irradiation are weak. The radii are on average @EXC@% larger than a 5 Gyr model isochrone. The same method applied to a published system reproduces its mass but gives a radius 8% too small, so this difference is within the systematic error.

## Introduction

Low-mass stars in close binaries are often larger than models predict, possibly because tides keep them active. Companions on wide orbits test this, but few with periods above 30 d have been measured (e.g., Lendl et al. 2020; Gill et al. 2020, 2022). Gaia DR4 provides thousands of spectroscopic orbits in this period range, and TESS has observed most of these stars.

## Search

I selected Gaia DR4 SB1-type orbits (`nss_two_body_orbit`) with periods of 30–300 d, significance above 10 and minimum companion masses of 0.05–1.4 M☉, and predicted the times at which the companion passes in front. Up to four TESS sectors per star (TESS-SPOC or QLP) were searched for dips near those times. Candidates were then checked in all available sectors for repeated dips of equal depth at the Gaia period, or one very strong dip where only one crossing was observed, and in TESS pixels for dimming centered on the star.

## Earlier listings

Systems were compared with five eclipsing-binary catalogs, the AAVSO VSX (copy of 18 October 2026), the TOI and CTOI lists, the Gaia DR4 variability tables, and about 3,300 data files from Zenodo records, including older versions. Several groups ran closely related searches (Banyal et al. 2026; Chopard-Vilhem 2026a, 2026b; Dmitriev 2026; Kadlec 2026a, 2026b; Kapsoulis 2026; Mukhanov 2026; Tekulapally 2026; Wallner 2026). In all, 46 of the 72 had been listed as eclipsing and 6 more as unconfirmed candidates. The Gaia DR4 classifier puts three of the 72 (TIC 46744354, 23474553 and 192845785) in its planet-transit class, without a period.

Four of the eight systems measured here had been listed before:

- TIC 46744354 is in the first version of Mukhanov (2026; doi:10.5281/zenodo.24874720) with the same period and eclipses. It was left out of later versions because of its Gaia class.
- TIC 389013422 was listed as a candidate with P = 39.542 d (Dmitriev 2026).
- TIC 67669587 was tagged as an eclipsing binary by Planet Hunters TESS volunteers in November 2020, from the same single eclipse and without a period (Talk subject 52582893).
- TIC 198362901 is an eclipsing low-mass binary in the SuperWASP false-positive catalog (Schanche et al. 2019), with P = 12.054 d. The true period is three times longer: TESS shows 6.4% eclipses every 36.162 d, matching the Gaia orbit, and nothing in 35 windows at the other two thirds of the orbit.

I found no earlier listing for TIC 466336052, 34308477, 115944079 and 149847663.

## Masses and radii

Tab. 1, Tab. 2 and Fig. 1 show the results. The eclipses were fitted jointly with the Gaia DR4 epoch velocities that are flagged valid and are not outliers. The free parameters were the time of eclipse, the period, the radius ratio, the impact parameter, the orbit, a velocity jitter, the limb darkening and the share of the companion in the light. Each eclipse had its own quadratic baseline. The TESS light curves were corrected for light from neighbors. The mass of the primary had a Gaussian prior from Gaia and TIC values, with an error of at least 7%. The radius had a prior from the K magnitude, the temperature and the Gaia parallax. The posterior was sampled with an ensemble sampler (emcee; Foreman-Mackey et al. 2013). For stars with more than six observed eclipses, six spread over the full time span were fitted. TIC 67669587 has only one, so its period was constrained by the Gaia value.

@SECTEXT@

An earlier fit with separate code, which used the Gaia catalog orbits instead of the epoch velocities, gave the masses and radii of the eight companions to within @AGREE@ of the values in Tab. 2.

As an external test I applied the same program to TIC 320687387 (Gill et al. 2022). It gives 0.093 ± 0.008 M☉ and 0.107 ± 0.004 R☉. The published values are 0.092 M☉ and 0.117 R☉. The mass agrees. The radius is 8% too small, 2.7 times the formal error.

@TABLE@

In Tab. 1, P and T₀ are the period and the time of a primary eclipse. N₁ and N₂ are the numbers of primary and secondary eclipses in the fit. The asterisk marks a period from Gaia alone.

Compared with a 5 Gyr solar-metallicity isochrone (Baraffe et al. 2015), the weighted mean radius excess is @EXC@% (χ² = @CHI@ for @DOF@ degrees of freedom). The formal errors do not include the systematic error of 5–10% that the external test allows. The sample therefore gives no evidence for radii different from the models.

## Limits

- The masses and radii of the primaries are model-based, not measured. Errors in them carry over to M₂ and R₂.
- All eight have less than 3% contaminating light from Gaia neighbors, but none has high-resolution imaging, so an unresolved companion could bias them.
- Period, eclipse and orbit agree in each system, but spectra that show both stars would be needed for masses without a model.
- The search for earlier listings was not complete. Being unlisted is not proof of novelty.

**Figure 1.** Top: TESS primary eclipses (points) and fitted models (lines). Panels a to h follow the order of Tab. 1. Bottom: masses and radii of the same companions, and the 5 Gyr isochrone of Baraffe et al. (2015).

**Data and code:** https://github.com/JulianAttemptsCoding/shot-for-the-stars/tree/claude/moonshot/moonshot (folder longp_eb for the fits; selflens for the search, where `front_final.csv` lists all 72 systems).

**AI disclosure:** An AI assistant (Claude, Anthropic) produced the data queries, the analysis code and the first draft. The author checked the results and is responsible for the content.

**Acknowledgements:** This work has made use of data from the European Space Agency (ESA) mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC), and of data collected by the TESS mission, obtained from the MAST archive. It has made use of the VizieR catalogue access tool and of the International Variable Star Index (VSX) database, operated at AAVSO.

## References

- Banyal, R. K., et al. 2026, Zenodo, doi:10.5281/zenodo.24547891
- Baraffe, I., et al. 2015, A&A, 577, A42
- Chopard-Vilhem 2026a, Zenodo, doi:10.5281/zenodo.22998328
- Chopard-Vilhem 2026b, Zenodo, doi:10.5281/zenodo.23342415
- Dmitriev, S. 2026, Zenodo, doi:10.5281/zenodo.25322567
- Foreman-Mackey, D., et al. 2013, PASP, 125, 306
- Gill, S., et al. 2020, MNRAS, 495, 2713
- Gill, S., et al. 2022, MNRAS, 513, 1785
- Kadlec, R. 2026a, Zenodo, doi:10.5281/zenodo.24881307
- Kadlec, R. 2026b, Zenodo, doi:10.5281/zenodo.25320279
- Kapsoulis, D. 2026, Zenodo, doi:10.5281/zenodo.25305276
- Lendl, M., et al. 2020, MNRAS, 492, 1761
- Mukhanov, M. 2026, Zenodo, doi:10.5281/zenodo.24874719
- Schanche, N., et al. 2019, MNRAS, 488, 4905
- Tekulapally, A. 2026, Zenodo, doi:10.5281/zenodo.25226268
- Wallner, J. 2026, Zenodo, doi:10.5281/zenodo.24677051
