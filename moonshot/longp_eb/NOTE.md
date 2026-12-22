# DRAFT Research Note (RNAAS format): for Julian to review, edit and submit, or not

**Title:** Eight Low-mass Stars Eclipsing Sun-like Stars on 30–70 Day Orbits, from Gaia DR4 and TESS

**Author:** Julian [surname, affiliation or "Independent researcher"]

**Abstract (≤150 words):** I searched TESS photometry of 13,036 stars with Gaia DR4 single-lined spectroscopic orbits (periods 30–300 d) for eclipses at the predicted conjunctions. After vetting, 72 systems absent from the main eclipsing-binary catalogs show eclipses. At least 48 were listed in independent public deposits in October–December 2026, one is a known SuperWASP binary, and I found no earlier listing for 23. For seven of these and the SuperWASP binary, whose catalogued period was a third of the true one, I derive masses and radii, given Gaia model parameters for the primaries. The companions have masses of 0.24–0.48 M☉ and radii of 0.26–0.46 R☉ on orbits of 30–70 d, where tides and irradiation are weak. Their radii are on average 2.0 ± 1.9% larger than a 5 Gyr model isochrone, which is not a significant excess.

## Search

Low-mass stars in close binaries are often larger than models predict, possibly because tides keep them active. Companions on wide orbits test this, but few with periods above 30 d have been measured (e.g., Lendl et al. 2020; Gill et al. 2020, 2022). I selected Gaia DR4 SB1-type orbits (`nss_two_body_orbit`) with periods of 30–300 d, significance above 10 and minimum companion masses of 0.05–1.4 M☉, and predicted the times at which the companion passes in front. Up to four TESS sectors per star (TESS-SPOC or QLP) were searched for dips near those times. Candidates were then checked in all available sectors for repeated dips of equal depth at the Gaia period, or one very strong dip where only one crossing was observed, and in TESS pixels for dimming centered on the star.

Systems were compared with five eclipsing-binary catalogs, the AAVSO VSX, the TOI and CTOI lists, the Gaia DR4 variability tables, and the text files of about 640 Zenodo records from 2026. Several groups ran closely related searches (Chopard-Vilhem 2026; Wallner 2026; Mukhanov 2026a, 2026b; Kadlec 2026; Tekulapally 2026). SIMBAD (mirror with data to October 2026) lists none of the remaining 24 as eclipsing. One of them, TIC 198362901, is an eclipsing low-mass binary in the SuperWASP false-positive catalog (Schanche et al. 2019), with P = 12.054 d. The true period is three times longer: TESS shows 6.4% eclipses every 36.162 d, matching the Gaia orbit, and nothing in 35 windows at the other two thirds of the orbit.

## Masses and radii

The eclipses were fitted jointly with the Gaia orbit. Priors were the Gaia semi-amplitude, eccentricity and argument of periastron, and the DR4 FLAME mass (7%) and radius (5%) of the primary. The size ratio and impact parameter were free, and the companion was assumed dark. TESS-SPOC light curves gave the adopted values; separate fits to QLP light curves changed the radii by at most 4%, and half of each difference is included in the errors. Five synthetic eclipses added to the real sampling were recovered to within 1.3σ in size ratio. As an external test, the same procedure applied to TIC 320687387 (Gill et al. 2022; 0.092 M☉, 0.117 R☉) gives 0.108 ± 0.017 M☉ and 0.109 ± 0.005 R☉, 0.9σ and 1.5σ from the published values.

| Gaia DR4 | TIC | G | P (d) | T₀ (BJD) | N | e | M₂ (M☉) | R₂ (R☉) |
|---|---|---|---|---|---|---|---|---|
| 2996021717990627328 | 46744354 | 11.2 | 43.062 | 2459226.30 | 2 | 0.10 | 0.238 ± 0.010 | 0.259 ± 0.006 |
| 5194904540995596544 | 389013422 | 11.0 | 39.543 | 2459339.44 | 5 | 0.17 | 0.268 ± 0.012 | 0.277 ± 0.010 |
| 2701727810087638016 | 466336052 | 11.5 | 32.139 | 2460557.67 | 2 | 0.22 | 0.264 ± 0.011 | 0.280 ± 0.009 |
| 3192336529831629056 | 34308477 | 11.7 | 49.317 | 2458442.70 | 2 | 0.31 | 0.281 ± 0.022 | 0.298 ± 0.010 |
| 5004789157961968640 | 115944079 | 12.6 | 30.478 | 2458374.57 | 3 | 0.55 | 0.359 ± 0.032 | 0.298 ± 0.011 |
| 5028374919329160320 | 67669587 | 11.5 | 70.09* | 2459118.99 | 1 | 0.69 | 0.373 ± 0.031 | 0.380 ± 0.010 |
| 1432286209266157696 | 198362901 | 11.9 | 36.162 | 2460584.84 | 20 | 0.61 | 0.389 ± 0.029 | 0.354 ± 0.012 |
| 5089212645744372992 | 149847663 | 11.6 | 31.547 | 2458462.56 | 2 | 0.23 | 0.482 ± 0.017 | 0.462 ± 0.012 |

N is the number of distinct eclipses seen in TESS (7 of the 20 of TIC 198362901 were fitted). An asterisk marks a period from Gaia alone.

Compared with a 5 Gyr solar-metallicity isochrone (Baraffe et al. 2015), the weighted mean radius excess is 2.0 ± 1.9% (χ² = 6.7 for eight stars), so the sample is consistent with the models.

## Caveats

- The primary masses and radii are model values, not measurements. Errors in them carry over to M₂ and R₂, and the external test allows a radius systematic of 5–10%.
- All eight have less than 3% contaminating light from Gaia neighbors, but none has high-resolution imaging, so an unresolved companion could bias them.
- Limb darkening was fixed, and light from the companion was neglected.
- Being unlisted is not proof of novelty.

## Data

Code and tables: https://github.com/JulianAttemptsCoding/shot-for-the-stars/tree/claude/moonshot/moonshot/selflens (`front_final.csv` lists all 72 systems, `final_mr.csv` the fits).

**AI disclosure:** Data queries, analysis code and a first draft of this note were produced with an AI assistant (Claude, Anthropic). The author checked the results and is responsible for the content.

**References:** Baraffe et al. 2015, A&A 577, A42; Chopard-Vilhem 2026, doi:10.5281/zenodo.23405354; Gill et al. 2020, arXiv:2002.09311; Gill et al. 2022, arXiv:2201.01713; Kadlec 2026, doi:10.5281/zenodo.25320279; Lendl et al. 2020, MNRAS 492, 1761; Mukhanov 2026a, doi:10.5281/zenodo.24876885; Mukhanov 2026b, doi:10.5281/zenodo.24923266; Schanche et al. 2019, MNRAS 488, 4905; Tekulapally 2026, doi:10.5281/zenodo.25226268; Wallner 2026, doi:10.5281/zenodo.24677051.
