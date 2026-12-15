# A second survey supports the bright sequence

Seventeen of the original 18 stars have clean Pan-STARRS matches. Their colours fall close to a line in the colour–magnitude diagram. A shared age and distance could explain this. The fainter stars provide much weaker support, and the test cannot establish priority.

## A blend explains the outlier

The lone large positional offset is 0.424 arcsec for Gaia 531815499275412992. Gaia resolves another star, 531815494976200320, 0.733 arcsec away in both DR3 and DR4. The combined DR4 G magnitude is 16.50. Their G flux weighted centre falls within 0.013 arcsec of the PS1 position. This strongly suggests blended photometry. The neighbour has DR4 astrometry from gaia_source_environment and no RUWE. Its DR3 RUWE is 1.51. The analysis excludes the blend from the fit and makes no assumption about physical association.

## Bright stars

[MAST Pan-STARRS DR2](https://catalogs.mast.stsci.edu/docs/panstarrs.html) mean PSF photometry was retrieved in nine overlapping cones with at least four detections, deduplicated by object ID. We required g and i fainter than 14, positive errors under 0.08 mag, a nearest position within 0.1 arcsec and no second match within 1 arcsec. Positions use catalogue coordinates directly. See [matches](results/ps_seeds.csv) and [queries](panstarrs.py).

The Theil–Sen fit gives g − i = 0.2663 i − 3.1787 over i = 15.00–17.95. The median absolute residual is 0.068 mag. We sampled 17 distinct non-seed stars per draw, matching each magnitude within 0.2 mag and refitting the line. Among 5,000 draws within 9 arcmin, 21 matched or beat that scatter when matched in i and 23 when matched in Gaia G. At 12–40 arcmin those counts were 9 and 5. Restricting distant controls to looser astrometric agreement (z < 5) gave 6 each. Smaller pools with fewer than five choices were skipped. See [all comparisons](results/ps_scatter.csv).

These are conditional comparisons within a prefiltered Gaia field. Selection of the target, varying extinction and the shared stellar spectra behind both surveys preclude interpreting these fractions as discovery probabilities.

## Faint stars

For 18.5 ≤ G < 20.5 and the original z < 2.5 cut, 15 clean stars within 6 arcmin follow the extrapolation to ±0.1 mag, against 10.01 expected from 12–28 arcmin. In 4,574 overlapping offset apertures, 9.6% reach this count. At 3 and 9 arcmin the fractions rise to 42% and 50%. Tightening z to 1.5 gives 8 versus 3.09 at 6 arcmin, with just one inside 3 arcmin. The result depends on the cuts. [Counts and sideband controls](results/ps_controls.csv) use width 99 for all clean colours and side for z from 3.5 to 6.

We also weighted stars by exp(−Σu²/2), where u denotes the three standardized astrometric residuals from [verify.py](verify.py). Without colour filtering the 6 arcmin sum is 10.05 versus a control mean of 10.08. Adding a Gaussian colour weight of width 0.1 mag gives 3.90 versus 2.63. With a Gaussian radial weight of scale 4 arcmin, 33% of controls match or exceed the joint score. [Weight tests](results/ps_weights.csv) use zero width for astrometry alone and truncate radial kernels at 9 arcmin.

Finally we added synthetic weights to random 6 arcmin control scores in 50,000 trials. Assuming independent unit-normal residuals, 11 extra detectable members already give a score as low as observed in fewer than 5% of trials. Increasing the residual scale to 1.5 or 2 raises this threshold to 22 or 43. This [sensitivity calculation](results/sensitivity.csv) conditions on stars already passing survey and field cuts. It ignores covariance and incompleteness and cannot constrain the total mass or exclude a dispersed population.

Reproduce with the repository fetch and check commands. Credit to the Pan-STARRS1 Surveys and contributing institutions, STScI/MAST and Gaia/DPAC. See [PS1 survey overview](https://arxiv.org/abs/1612.05560) and [archive description](https://arxiv.org/abs/1612.05243).
