# How much dust lies in front of the group?

Thirty field stars selected as candidate red clump giants give a median reddening amplitude of **0.69** in the units of the [stellar track comparison](distance.md). The four inside 6 arcmin give 0.74. At these values the combined optical and infrared fit favours the younger branch. The result depends on the dust calibration and assumed binaries. A secure age and a shared radial velocity remain open questions.

## A comparison using different stars

We queried [Gaia DR4](data/dust.txt) for stars with G-band extinction estimates and RUWE below 1.45 within 21 arcmin. We excluded the 18 seed stars and sources within 0.5 mas/yr of the group's proper motion, required a parallax error below 0.05 mas and subtracted the Gaia tentative parallax bias. Within 6 arcmin, the 31 field stars with corrected parallaxes of 0.23–0.33 mas have median A_G = 2.07 mag. Even the nearer 17 stars at 0.60–0.80 mas have median A_G = 2.06 mag. The [field profile](results/dust_profile.csv) suggests much of the dust is foreground. Stellar temperature, selection and distance errors also affect this comparison.

To estimate reddening without adopting Gaia's fitted extinction, we matched the field to [2MASS](data/infra20282.txt) within 0.8 arcsec. We required AAA quality, 000 contamination flags and parallax precision better than 10%. We selected giants by brightness alone after these filters, using −1.75 to −0.95 mag for apparent Ks minus the parallax distance modulus. This broad window accommodates extinction and intrinsic scatter around the red clump. It also admits other giants.

- The [30 tracers](results/clump_tracers.csv) within 14.7 arcmin and 0.22–0.33 mas have median log g = 2.41. The maximum positional mismatch is 0.127 arcsec after rounding up.
- For intrinsic J − Ks = 0.64 from [Nataf et al.](https://doi.org/10.3847/1538-4357/abe530), the median observed colour of 0.9785 implies (0.9785 − 0.64) / (0.7927 − 0.3026) = 0.691 using [Green et al., Table 1](https://doi.org/10.3847/1538-4357/ab5362). This is the track model's amplitude, with no conversion to a different reddening system.
- The central 95% of 3,000 resampled medians spans 0.65–0.74. This measures sampling variation only. Changing the intrinsic colour to 0.68 using the difference of the [Hawkins et al. calibrations](https://arxiv.org/abs/1705.08988) moves the median to 0.61. Changing the aperture and brightness window also [shifts the result](results/clump_sensitivity.csv).
- With intrinsic G − Ks = 2.18, the median inferred A_G is 1.69 mag versus 1.96 mag from Gaia for the same tracers. The median paired difference is −0.34 mag. Passband, population and extinction-model differences limit the precision.
- Nearby pairs separated by less than 5 arcmin differ in reddening by a median 0.099 versus 0.108 beyond 12 arcmin. Of 2,000 random permutations of reddening among fixed locations, 28.5% gave as large a difference. This [test](results/dust_checks.csv) has limited power to resolve small-scale dust structure.

## What changes in the age fit?

The [fixed-reddening profiles](results/iso_dust.csv) allow distance moduli 12.6, 12.7 and 12.8. At amplitude 0.70 the joint model gives loss 28.08 for about 20 Myr with six equal pairs versus 33.28 for about 562 Myr with eight. The optical-only single-star model reverses the preference. At amplitude 0.86 the older branch fits slightly better even in the joint model. These exploratory losses cannot establish a probability of youth.

[Gaia ESP-ELS](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrophysical_parameters/ssec_dm_ap_xp.html) provides H-alpha emission probabilities for 13 of 18 seeds. The maximum is 0.251. [AllWISE](data/infra_wise.txt) has 12 matches within 1.5 arcsec. Eight have A or B quality and no contamination flags in W1 and W2, one fitted component and no extension flag. Their largest W1 − W2 is 0.035 mag. None has A or B quality in W3. These [incomplete diagnostics](results/youth_checks.csv) reveal no compelling emission or warm dust signal. They cannot rule out a young population.

## Further velocity search

The [SDSS DR19 Astra MWM Lite catalogue](https://sdss.org/dr19/data_access/get_data/) has 50 entries inside 0.35 degrees. The nearest lies 32.28 arcsec from a seed and 11.75 arcsec from the expanded selection of 144. Neither positions within 2 arcsec nor exact Gaia identifier comparisons recovered a match. See [results](results/sdss19.csv).

Run the repository fetch and check scripts for dust and model results. To repeat the separate SDSS check, run `python cassiopeia/astra.py` then `python cassiopeia/astra_match.py`. This streams about 895 MB compressed and retains only a local cone extract. It is optional to avoid repeated bulk transfers. Credit to Gaia/DPAC, 2MASS, WISE/NEOWISE, IRSA and [SDSS-V](https://www.sdss.org/collaboration/citing-sdss/).
