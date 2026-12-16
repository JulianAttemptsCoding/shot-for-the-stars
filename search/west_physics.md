# Cassiopeia • A shared distance for two stellar concentrations

**Current assessment** — The two peaks are credible candidates for parts of a larger stellar population. An independent choice of stars removes the apparent distance difference in the original lists. The data leave a single association, adjacent groups and a structured Galactic background in play. We have no confirmed discovery or personal designation.

![Parallax measurements in the two peaks and the surrounding region](west_parallax.png)

## Selecting stars without a parallax cut

The [ESA archive query](west_physical.py) covers 0.82 degrees around ICRS 20.44°, +57.34°. We selected bright stars (G < 18.5) within 0.16 mas/yr of the motion vector (−1.15, −1.14). Two circles of radius 8 arcmin define the peaks. The third region lies outside both circles within 24 arcmin of the field centre. These positions and motion were chosen using earlier data. This is a sensitivity test on the same survey.

| Region | Stars | Parallax component in mas | Approximate profile interval |
|---|---:|---:|---:|
| East, 35447 | 17 | 0.343 | 0.327–0.359 |
| West, 91779 | 22 | 0.345 | 0.324–0.364 |
| Surrounding region | 53 | 0.337 | 0.318–0.353 |

The [mixture fit](west_mixture.csv) combines a narrow Gaussian using each star’s formal error plus 0.015 mas in quadrature with a field distribution estimated from 100 nearby comparison stars in magnitude. Field parallaxes are smoothed by 0.045 mas. The intervals allow a log likelihood drop of 1.92 and omit selection and calibration uncertainty. The western fitted fraction hits 100%, so weights there provide little discrimination. The [42-star shortlist](west_shortlist.csv) selects bright stars with component weight above 0.8 for follow-up. Those weights are model dependent.

* [A shared parallax](west_shared.csv) of **0.341 mas**, roughly **2.9 kpc** by simple inversion, fits nearly as well as separate values. Twice the log likelihood gain from allowing three distances is 0.50. Varying the motion radius and extra scatter gives 0.339–0.344 mas. [Alternative comparison samples](west_sensitivity.csv) preserve the agreement. Omitting Gaia’s tentative bias correction changes the peak estimates to 0.283 and 0.286 mas. Absolute distance remains sensitive to calibration.
* At 0.341 mas, 14 and 20 bright stars lie within 1.5 combined errors in the two peaks. The largest count among [8,678 overlapping comparison apertures](west_check.csv) is nine at that parallax and 13 after scanning 0.15–0.55 mas. The motion and sky region were selected in advance of this check using the same data. The full [six-field replay](west_followup.md) better illustrates the search bias.
* The faint stars constrain distance poorly. At the same motion cut both peak intervals span the entire parallax grid. A fitted excess also appears in the outer faint control region.

## How well does one stellar population explain the colours?

We used [MIST v1.2](https://mist.science/) rotating tracks, Gaia EDR3 passbands as proxies, and the original 26 stars to select a curve. The [original 98 stars](west_estimates.csv) have 89 usable extinction estimates. For a fixed distance modulus of 12.35, the best [curves](west_fixed_grid.csv) shift from about 28 to 71 million years as extinction and binary treatment change. Allowing free distance drives one [fit](west_fit_grid.csv) to the grid boundary. Ages are unreliable. The Gaia parameters depend on the same photometry. The weighted variant mixes single and equal-brightness binary tracks 3 to 1 during training and scores the nearest branch for validation.

A [separate Pan-STARRS check](west_transfer.csv) fits reddening, age and metallicity on one region and scores another. We used g and i, extinction coefficients 3.518 and 1.971, a 0.7526 mag binary offset and a fixed modulus of 12.35. Of 5,000 magnitude, parallax and precision matched control draws with replacement, 67 matched or beat the western sequence when trained on the east, and three matched or beat the reverse. Training on both peaks and testing five surrounding stars gave 111. With extinction and motion included in matching, restricting the test to stars outside the original 26 left just six western and three eastern stars. Respectively 242 and 921 draws did as well. Selection in correlated Gaia colours explains part of the apparent agreement.

## Velocities and earlier catalogues

* [Projection of a common velocity](west_motion.csv) at an assumed −67 km/s leaves an east-minus-west declination motion of about −0.074 mas/yr. Resampling stars gives a central 95% range of −0.104 to −0.005. Adding independent region offsets with a hypothetical 0.02 mas/yr standard deviation expands it to −0.136 to +0.012. A velocity difference remains possible.
* Gaia source 413017356708686080 has −67.6 ± 11.5 km/s. The eastern bright star 413000279918923776 has an APOGEE mean near −66 with 12.8 km/s scatter and a [LAMOST observation](west_velocity.csv) near −89. These sparse measurements cannot establish shared motion. The earlier −44.5 km/s measurement belongs to a likely contaminating giant with component weight 0.021. [LAMOST](west_giant.csv) independently gives −43.8 km/s and low surface gravity for it.
* The [shortlist audit](west_prior.csv) found zero matches within 2 arcsec in ten VizieR membership tables, the UCC member snapshot and the 486-group list. Galactic longitude 127.03° falls outside the 140°–240° search in [Gaia’s DR4 cluster study, section 2.1](https://arxiv.org/pdf/2612.03738#page=4). [UCC coverage](https://ucc.ar/dbs_edits/) and these checks cannot exclude missing identifiers, unpublished work or associations defined on larger scales.

**Credit route** — A candidate report would need a full prior-designation audit and evidence that the structure can be distinguished from nearby populations. The most informative new data would be precise velocities for several bright stars in each peak. An authored catalogue could propose a label. Adoption by other researchers is uncertain.

## Reproduction

After the [wider-field workflow](west_followup.md) and main model download, run these commands from the search directory. The first command caches the new Gaia query. The other inputs use the previous catalogue, model and photometry caches.

```sh
python west_members.py
python west_mixture.py
python west_sensitivity.py
python west_kinematics.py
python west_fit.py
python west_transfer.py
python west_parallax.py
```

The [time-series and spatial tests](west_independent.md) recover a previously recorded stellar period and examine whether the wider structure separates into two groups.
