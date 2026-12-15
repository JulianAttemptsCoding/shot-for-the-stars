# Search and controls

The search sampled 651,511 stars in eight Gaia DR4 Parquet row groups. The file labels are indexing directions. Actual sky positions come from the stars themselves. Only the first row group of the first selected file in each direction was sampled. The initial restrictions were G < 18.5, RUWE < 1.45, parallax 0.18â€“1.85 mas and parallax error below 0.12 mas.

## Recovery

The [discovery code](verify.py) repeats the search on the 66,151-row field using three Cartesian unit-vector coordinates scaled by 0.065Â°, two proper motions by 0.15 mas/yr and parallax by 0.06 mas. The ranking favours dense inner counts relative to a larger neighbourhood. Three steps of median recentering and a final radius of 1.43 in scaled space yield 18 stars around the initial centre 531815430551081600. The script requires exact recovery of all 18 IDs when the original field is present.

For the optional broader search, first download inputs with fetch.py from the root. From the search directory run prepare.py, newsky.py, clscan.py and coldnull.py in that order. The search considered three angular scales. The saved [shortlist](results/pending.csv) was ranked using colour, concentration and proper-motion width. Some high-scoring groups already appear in older surveys. The colours of the discovery stars therefore do not supply independent confirmation.

## Validation

The larger DR4 cone and smaller DR3 cone use the same proper-motion and parallax windows. The exact queries are in [data](data). Measure separation on the celestial sphere. Require RUWE below 1.45. For each proper-motion component, divide the deviation from the discovery median by the quadrature sum of its error and 0.05 mas/yr. Require the length of the resulting two-component vector below 2.5, and the absolute parallax residual below 2.5 times its error combined with 0.02 mas in quadrature. These allowances are exploratory. The calculation omits astrometric covariances. The background is the area-scaled count between 12 and 28 arcminutes.

- Changing the cut to 1.8 gives 18 bright matches against 0.84 expected. Changing to 3.2 gives 27 against 5.34. A stricter RUWE threshold of 1.2 retains all 24 primary matches.
- For a check against crowding, the full prefiltered bright field has 311 stars in the central aperture against 251 expected. Its density excess is much smaller than the enhancement after the motion and parallax cuts. The 18 discovery stars are separated from one another by at least 13 arcseconds, though two have other neighbours within two arcseconds.
- Moving the proper-motion centre in 72 directions at each of three offsets (0.45, 0.9, 1.5 mas/yr) gives maxima of seven, seven and three matches in the same aperture.
- The Theilâ€“Sen fit uses only the 18 discovery stars. Extrapolating within 0.2 mag of that line gives nine and 25 fainter matches compared with expectations of 6.64 and 22.22.

## Survey checks

The eight null tables in results count neighbours around individual stars before recentering. Trial zero is the observed sky. Trials 1â€“20 permute positions within randomly offset 0.6Â° cells. The motion and parallax information remains paired. A count of at least 12 stars within scaled radius 1.42 and at most 60 within 3.3 yielded 28 real centres, seven among the candidate stars. No shuffled centre passed that particular test. Relaxing the inner count to ten yielded 41 observed and eight shuffled centres in total. These are overlapping neighbourhoods, not independent clusters. The thresholds were explored after selection, only one scale was shuffled, and 20 trials do not calibrate a survey-wide significance.

The footprint check against Gaia DR4 uses section 2 of the [Gaia team paper](https://arxiv.org/html/2612.03738v1). The source lists checked here are incomplete and no claim of priority follows from the null searches.

## A common parallax and a spread in motion

Before the [DR4 bias correction](distance.md), the inverse-variance mean parallax of the 18 stars is 0.2251 mas with a formal error of 0.0076 mas. A common-parallax fit gives Ï‡Â² = 11.78 for 17 degrees of freedom. The list was selected partly by parallax, so this is a consistency check. It cannot independently validate the discovery or account for a shared zero-point error.

The proper motions have more scatter than individual formal errors explain. A Gaussian fit allowing a common additional dispersion in both components gives 0.041 mas/yr, or about 0.78 km/s per component at an assumed 4 kpc. Omitting the two stars with multiple image peaks gives 0.0375 mas/yr. This model ignores selection, field contamination, source correlations and binary motion. It is unsuitable for estimating a dynamical mass.
