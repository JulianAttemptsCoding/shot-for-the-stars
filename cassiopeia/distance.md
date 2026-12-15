# Distance, age and independent spectroscopy

The bright stars are consistent with a group roughly **3.4â€“3.5 kpc** away. They follow a common stellar sequence more closely than nearby field samples. The inferred age changes sharply with the treatment of dust and double stars. No measured common radial velocity or discovery priority has been established.

## Why the distance changed

The [Gaia DR4 data model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html) specifies subtracting tentative_parallax_bias from each catalogue parallax. This matters for these distant stars.

| Statistic for 18 stars | Raw | Corrected |
|---|---:|---:|
| Inverse-variance mean parallax (mas) | 0.2251 | 0.2830 |
| Median parallax (mas) | 0.2414 | 0.2988 |
| Inverse mean (kpc) | 4.44 | 3.53 |
| Inverse median (kpc) | 4.14 | 3.35 |
| Distance modulus from mean (mag) | 13.24 | 12.74 |

Omitting one star at a time gives corrected means of 0.280â€“0.294 mas. Removing both multiple-peak sources gives 0.282 mas. Splitting at G = 17 gives 0.280 and 0.296 mas. The formal standard error on the full mean is 0.00765 mas before correlated systematics. The range above describes two estimators. It has no confidence level attached. The original selection uses raw quantities for both target and controls. [Full sensitivity table](results/parallax_bias.csv)

## Comparing stellar tracks

![Two plausible fits to the Pan-STARRS and 2MASS measurements](results/isochrones.png)

At distance modulus 12.7, the optical fit with equal-brightness pairs allowed favours a 282 Myr track. Adding seven clean 2MASS measurements favours 13 Myr. Yet the younger track misses Gaia photometric temperatures by a median of 1,182 K compared with 361 K for the older optical solution. The median absolute residuals across withheld Pan-STARRS r, z and y are close to 0.07 mag for both. Gaia temperatures depend on stellar models and dust assumptions too.

Increasing the J and Ks extinction coefficients by 0.20 each as a sensitivity test reverses the age preference in the combined fit. The loss for older tracks drops from 28.27 to 20.11, compared with 23.30 to 21.80 for younger tracks. This perturbation tests sensitivity to cross-survey colour offsets. It has no independent calibration. Several optima sit on the upper metallicity boundary. Assigning a precise age, metallicity or binary fraction would be premature.

### Reproduction and limitations

- Use [MIST v1.2 rotating tracks](https://mist.science/model_grids.html) with initial rotation fraction 0.4. Join PanSTARRS and UBVRIplus by matching evolutionary points, ages, initial masses and phases. Use phases through 1, absolute i between âˆ’2 and 6, log age 6.0â€“9.5 in years and four metallicities from âˆ’0.50 to +0.25 dex. The split at log age 7.5 summarizes alternative fits.
- Test distance moduli 12.5â€“13.6 in steps of 0.1 and reddening amplitudes 0.34â€“1.12 in steps of 0.02 with the [Green et al. 2019 extinction vector, Table 1](https://doi.org/10.3847/1538-4357/ab5362). The same extinction applies to every star.
- For the 17 [clean optical matches](photometry.md), minimize squared distances in g âˆ’ i and i with scales 0.08 and 0.20 mag. For joint fits include i âˆ’ J and J âˆ’ Ks at scale 0.12 mag where 2MASS flags are AAA and 000. Equal pairs are brighter by 0.753 mag and incur one unit of loss. Cap each star's loss at nine. These are robust comparison scores with heuristic scales. They omit the mass function, evolutionary lifetimes and covariance. Compare scores only for the same observables.
- On a coarser optical grid, the score was 12.29 versus 26.78 for the closest of 500 [control draws](results/iso_control.csv), median 63.11. Each draw matches the 17 Gaia G magnitudes within 0.2 mag without replacement among clean non-seeds inside 9 arcmin in the prefiltered field. Refit all four metallicities at 0.1 dex age intervals, four distance moduli and 0.04 reddening steps. These draws reuse stars and test a selected target. They cannot calibrate the original search or establish a distinct cluster.
- [Distance profiles](results/iso_distance.csv) and [metallicity profiles](results/iso_metal.csv) give minima within each branch. J, Ks and temperature errors are median absolute residuals. The infrared bands participate only in joint and infra_shift fits. [Fit code](fit.py) and [model retrieval](model_inputs.py) run through the repository fetch and check scripts. The two model archives total about 251 MB and the extracted grids need roughly another 490 MB.

## Looking for velocities

The [LAMOST DR12 v1.1 cone services](https://lamost.org/dr12/v1.1/vo) returned 34 low-resolution and 216 medium-resolution records within 0.3Â° of (19.3029569Â°, +68.1296113Â°). None lies within 2 arcsec of an original seed or any of 144 Gaia sources inside 9 arcmin with z < 3 and RUWE < 1.45. The closest expanded matches are 14.09 and 11.73 arcsec. See the [cross-match](results/lamost12.csv).

An [APOGEE DR17 VizieR query](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=III/286/catalog&-c=19.3029569%20%2B68.1296113&-c.rm=18&-out.max=10000&-out=RAJ2000,DEJ2000) returned no catalogue rows inside 18 arcmin. Increasing the radius to 60 arcmin returned 20. Spectra with reliable temperatures and velocities for several bright candidates would directly test the competing age fits and physical association.
