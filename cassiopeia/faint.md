# Faint neighbours in Cassiopeia

Seven Gaia sources with 20.5 ≤ G < 21 lie within eight arcseconds of the 24 bright candidates. Five agree relatively well with the group's astrometry. This is an exploratory signal from a small sample. **No gravitationally bound pair has been established.** Nearby stars in the same group could project close together. Crowding, correlated errors and selection after inspection can also affect this result.

![Individual weights and control scores](results/faint_pairs.png)

## Where the signal came from

We obtained [39,026 Gaia DR4 rows](data/faint.txt) down to the faint end of the catalogue, without the earlier proper-motion and parallax windows. The [quality table](results/faint_quality.csv) shows why we concentrated on 20.5 ≤ G < 21. Within 6 arcmin, 330 of 339 sources passed our astrometric cuts. For 21 ≤ G < 21.5 only 100 of 182 passed. These fractions describe sources already in Gaia. They cannot measure missing stars.

The weight is exp(−D²/2), where D is the Mahalanobis distance from the bright group's median proper motions and bias-corrected weighted mean parallax. We subtract each source's tentative parallax bias and use its three-component covariance with 0.05 mas/yr and 0.02 mas floors added in quadrature. We require RUWE below 1.45 and available covariance and bias information. An uncertain faint source can receive substantial weight even when it is physically unrelated.

- The score in a 6 arcmin circle was 27.72 versus a mean of 24.54 in 1,356 [overlapping control circles](results/faint_controls.csv). About 20% reached the observed score. A hard cut D < 2.5 yielded 81 versus 81.85 expected.
- Stars near the centre have smaller errors. [Resampling](results/faint_depth.csv) from similar magnitude, precision, visibility and flux signal-to-noise neighbours at 12–28 arcmin reduced the comparison score to 22.74. A [spatial cross-check](results/faint_spatial.csv) excluded training stars within 12 arcmin of each source. With 64 neighbours, about 3.3% of comparison circles reached the central excess.
- The excess largely disappears among the 266 sources with clean Pan-STARRS r, i and z photometry. Both [stellar tracks](results/faint_colours.csv) fail to isolate a compelling extension of the sequence. Inspection of the other 64 sources prompted the close-pair test. This sequence of decisions matters for interpreting the statistics.

## How unusual are the close neighbours?

We counted each source once using its nearest bright candidate. Among seven within 8 arcsec, five have weight above 0.3. Their combined contribution dominates the sum of 3.03 for all seven. The **count alone** is unremarkable. About 12% of rigid rotations found at least seven. The unusual feature is their agreement with the group's astrometry.

The [controls](results/pair_tests.csv) include 3,599 rotations, 10,000 translations of 20–120 arcsec and 5,000 sets of actual field stars matched to the bright candidates within 0.25 G mag. Rotations and translations preserve the bright-star configuration. Only the field-star control places a real bright star at every test position. At 8 arcsec the mean scores were 0.43, 0.38 and 0.27, respectively. The first two close neighbours occur around stars added after the 18-star discovery selection. Restricting the test to those original 18 and dropping flagged astrometry gives a smaller score of 1.26.

We also [conditioned on the number of faint neighbours](results/conditional_pairs.csv) and resampled weights from nearby stars of similar observational quality and distance to a bright star. Two of 10,000 draws matched the 8 arcsec score. The comparison at 18.5 ≤ G < 20.5 showed no similar excess. This lack of replication limits confidence.

For each rotation and translation we repeated 72 settings covering two primary lists, three faint-source selections, four radii and three statistics. The [maximum standardized statistic](results/pair_trials.csv) was equalled or exceeded in 1.19% of rotations and 1.34% of translations. The settings are dependent. These fractions omit earlier search decisions, the choice to test pairs after seeing the data and other catalogue systematics. They cannot establish a global false-alarm rate.

## What can be verified individually?

The [five leads](results/pair_candidates.csv) and [all neighbours within 12 arcsec](results/close_sources.csv) are listed by Gaia ID. The closest is Gaia DR4 531816804940667776 at 1.73 arcsec from 531816804945501568. At the assumed 3.5 kpc this corresponds to about 6,050 au in projection. Its parallax uncertainty alone is 0.89 mas, over three times the group's parallax. The two closest have Gaia DR3 positions but no DR3 proper motions. The releases share observations.

A [Pan-STARRS DR2 stack cross-match](results/pair_stack.csv) finds sources within 0.4 arcsec at three of the five locations. The closest pair is unresolved in this check. The 5.41 arcsec case has flagged Gaia astrometry and a different bright neighbour closer on the sky. These limitations warrant keeping the list provisional.

[VizieR comparisons](results/pairs_prior.csv) within 7 arcmin returned one [Washington Double Star entry](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=B/wds/wds) and eight [El-Badry catalogue entries](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/MNRAS/506/2269/catalog). Their listed primary positions miss the bright sample by at least 24 arcsec. The latter catalogue is designed for nearby systems and cannot resolve priority here.

Independent high-resolution imaging over multiple epochs would test relative motion. Comparing against the latest double-star supplements and archival images would be necessary before seeking credit. The [USNO FAQ](https://crf.usno.navy.mil/wdscfaq) describes discoverer designations. Whether a catalogue would credit an archival analysis depends on its review and existing designations. No designation has been requested.

Run the repository fetch and check commands to reproduce [the astrometry and control tests](faint.py) and [stack comparison](stack.py). Data come from Gaia/DPAC, Pan-STARRS via MAST and VizieR at CDS.
