# TIC 170081245 completes 48 orbits in one Gaia eclipse-model cycle

**Julian · 15 December 2026 · AI-assisted research note for review**

TYC 5417-2278-1 · Gaia DR4 3037915310035746432 · 2MASS J08042678−1041106
ICRS 121.11161°, −10.68624°

**The stars orbit each other every 13.14011 days.** Gaia DR4's eclipsing-binary light-curve model gives 630.76023 days. Seventeen eclipses observed by NASA's TESS mission establish the shorter period. The timing also predicts infrared dips in a separate mission, including three observations before the first TESS sector.

![Four consecutive eclipses in sector 34, the two eclipse profiles across TESS sectors, and infrared dimming near predicted centres](alias48.png)

## Prior work and scope

**The eclipses and short orbital period were reported before this study.** Michelle Morawski’s *Eclipses by Appointment* project [documented TIC 170081245 on 30 October 2026](https://github.com/Snowstar38/eclipses-by-appointment/blob/d261bb8464ed19f14bd68e8473e1679bbcfc964f/reviews/2026-10-30-final34/batch01/reports/170081245/REPORT.md). Its [catalogue, row R145](https://github.com/Snowstar38/eclipses-by-appointment/blob/main/catalogue/systems-table.csv), matches both the TIC number and Gaia source ID. That analysis measured a 13.14022437-day period from TESS and compared it with Gaia DR3 spectroscopy.

This study extends the timing baseline through TESS sector 111, tests the predictions in NEOWISE and quantifies the discrepancy with the [Gaia DR4 eclipse model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_variability/ssec_dm_vari_eclipsing_binary.html). A search by the TIC, Gaia, Tycho, 2MASS and GALAH identifiers and by period found no earlier report specifically quantifying this factor of 48. The search cannot establish priority. Related work includes [Kadlec (2026)](https://doi.org/10.5817/OEJV2026-0284) on other TESS binaries.

[SIMBAD](https://simbad.cds.unistra.fr/simbad/sim-id?Ident=TYC+5417-2278-1) already lists the system as TYC 5417-2278-1. No match was found in the [IAU Catalogue of Star Names](https://exopla.net/star-names/modern-iau-star-names/). A catalogue designation identifies the source unambiguously. This note proposes no proper name.

## Why there are two clocks

The light dips every 6.57 days. Alternate dips have different depths because a different star passes in front each time. The deeper events remove about 51% of the measured aperture light and the shallower events about 41%. The full pattern repeats after two dips. In sector 34 alone, TESS saw the deeper eclipse twice and the shallower eclipse twice in 25 days.

| Measurement | Period in days |
|---|---:|
| Gaia DR4 eclipse model, reciprocal of frequency | 630.76023 |
| Gaia DR3 double-lined spectroscopic orbit | 13.14065 |
| Gaia DR4 double-lined spectroscopic orbit | 13.14021 ± 0.00013 |
| TESS eclipse timing, this analysis | 13.14011 |

The [period ratio](orbit.csv) is 48.00266. This is consistent with a multiple-period alias in the catalogue light-curve fit. The Gaia model's primary centre at its reference cycle falls about 23 minutes from a predicted deeper eclipse after conversion from TCB to TDB. Sparse sampling could produce this near alignment. We did not reconstruct the individual Gaia brightness measurements, so the precise cause remains undetermined.

The result concerns the photometric model. The Gaia DR4 spectroscopic orbit agrees with the TESS estimate within its quoted period uncertainty.

## Testing the prediction

* **Later observations.** We fitted eight eclipses from TESS sectors 7 and 34. The nine later events in sectors 61, 88 and 111 all landed within 1.47 minutes of the extrapolated times. This retrospective check used early data for the fit. We inspected the full series during analysis.
* **Different photometry pipeline.** A second extraction from [MIT Quick-Look Pipeline](https://archive.stsci.edu/hlsp/qlp) light curves used quality-zero SAP flux for sectors 7, 34, 61 and 88. We measured midpoints between the two crossings of 80% flux without using the cutout fit. We excluded one sector 34 event because a 46-hour gap made interpolation unreliable. The [15 retained times](qlp.csv) agree with the cutout centres within 33 seconds. Separate linear fits to the shallow and deep events give 13.140109 and 13.140111 days. The two reductions share the underlying TESS exposures.
* **Older observations.** Of 296 clean NEOWISE measurements, seven across six visits fall within 90 minutes of a predicted midpoint. Every one dimmed by more than 0.2 magnitudes in both W1 and W2 relative to its visit median. None of the other 289 did. The [individual measurements](infrared.csv) include visits from 2014 to 2016, before TESS observations began. Shifting the clock by 2,000 evenly spaced offsets between 0.15 days and half an orbit minus 0.15 days captured no such double-band dips. The shifted windows exclude the actual eclipse zone by construction. Thresholds were explored using these data, and exposures within visits are correlated. This check is descriptive.
* **Location.** All 17 difference-image centroids are within 0.21 TESS pixels of the target. A Gaia neighbour about 7 arcsec away, source 3037915310032541440, has G = 18.23 against 10.43 for the target. With similar Gaia colours it contributes far too little light to explain a 40–50% dip. The [brightest nearby sources](neighbors.csv) also lie well below the target's brightness. Unresolved companions and dilution can affect the measured depths.

## What the orbit tells us

Gaia DR4 gives velocity semi-amplitudes of 53.30 and 56.88 km/s, with 34 good measurements reported for each component. Combining these with the TESS period and Gaia eccentricity 0.0055 gives **projected masses of 0.940 and 0.881 solar masses**. Each quantity is the mass times the cube of the sine of the orbital inclination. The calculation uses P (1 − e²)³ᐟ² (K₁ + K₂)² times the other star's amplitude divided by 2πG. An inclination fit and treatment of contaminating light would be needed for absolute masses.

## Eclipse timetable

The first measured shallower centre is near BJD TDB 2458493.77074. The linear fit uses an orbital period of 13.14010955 days with a separate deeper-eclipse intercept. The fitted offset from half an orbit is only four seconds, smaller than the timing scatter. The largest absolute residual is 25 seconds. See the [17 timings](eclipses.csv) and [upcoming midpoints in UTC](predictions.csv). Predictions assume a constant orbit and use the Earth's centre. Allow several minutes of margin and observe for several hours on either side for a full light curve. Local visibility varies.

## Selection and measurement details

The [Gaia query](screen.adql) returned 457 paired orbital and eclipse-model rows. It selects spectroscopic periods of 0.35–40 days, more than ten primary observations, relative period errors below 0.002 and eclipse periods over 2.5 times longer. Of those, [60 rows](screen.csv) have a ratio within 0.005 of an integer. TIC 170081245 gave the largest such integer. This was a targeted search for mismatches. The other rows are unverified leads. Both the selection and the comparison use Gaia data.

The TESS timing code uses no Gaia period. We extracted 7 × 7 pixel cutouts, kept quality-zero frames and subtracted the median beyond three pixels. We summed pixels within 1.85 pixels of the target and normalized by the sector median. We replaced the full-frame time correction with an Earth-centre correction at the target coordinates, neglecting the spacecraft's displacement. Timing uncertainties include that approximation, finite cadence, gaps, source variability and the assumed symmetric eclipse shape.

We grouped dips below 89% of normal brightness, separating groups at gaps over 0.18 days. A group needs at least five samples and a span of 0.09 days. We fitted a local linear baseline 0.17–0.36 days either side of each dip, then minimized the mean squared difference between its mirrored branches. Depth uses the median within 0.012 days of centre. The first four events supplied the initial spacing for assigning half-cycle numbers. Separate intercepts for the two depths share one fitted period. Across [24 fits](fits.csv) varying aperture, timing estimator and omitted sector, periods span 13.1401075–13.1401103 days. This stability range is not a formal confidence interval.

NEOWISE exposures require AA photometric grades, clean contamination flags and positive frame quality. Visits split at gaps over five days. We convert UTC to TDB and apply a geocentric barycentric light-time correction. The comparison uses the TESS clock without refitting infrared times.

## Reproduce

Use Python 3.12 and the repository [dependencies](../../requirements.txt) in this directory. The [flux series](flux.csv), timings, catalogue comparison and infrared measurements support the offline tests. The fetch and QLP scripts download missing raw data into the ignored search/groups cache. The other commands reproduce the results from that cache.

~~~sh
python fetch.py
python measure.py
python qlp.py
python verify.py
python figure.py
python -m unittest test_alias
~~~

To regenerate the optional offline HTML edition, install the Python Markdown package and run `python portable.py`.

Credit goes to ESA Gaia and DPAC for the [archive](https://gea.esac.esa.int/archive/) and [eclipse data model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_variability/ssec_dm_vari_eclipsing_binary.html), NASA TESS and STScI MAST for [TESSCut](https://mast.stsci.edu/tesscut/), and NASA/JPL-Caltech and IPAC for [NEOWISE single exposures](https://irsa.ipac.caltech.edu/Missions/wise.html). Identification checks used SIMBAD and VizieR at CDS. Include full mission acknowledgements and archive citations before submission.
