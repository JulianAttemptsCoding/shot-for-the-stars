# Can these pairs stay together?

**Pair 28 is disfavored even after accounting for dust.** The two stars are substantially reddened. Their older Gaia GSP-Phot color-excess estimates of 0.977 and 1.109 mag would change BP−RP from 1.75 and 1.46 to about 0.77 and 0.35. Red color alone was a weak argument. The more useful test compares the estimated masses from [Gaia](https://gea.esac.esa.int/archive/) against the sky motion needed for escape.

| Row | Reference mass in Suns | Generous mass in Suns | Mass needed for sky motion alone, 5–95% | Fraction under generous limit | At twice projected distance |
|---|---:|---:|---:|---:|---:|
| 12 | 4.40 | 8.04 | 1.38–1.77 | 49% | 31% |
| 15 | 3.37 | 4.91 | 0.58–0.78 | 60% | 41% |
| 28 | 4.05 | 5.76 | 5.90–6.13 | 0% | 0% |

The reference adds each primary's reported mass to its companion's published lower estimate. The generous scenario gives each unseen companion the primary's upper mass estimate. Neither is a hard physical bound. These scenarios cover the two putative inner binaries and omit the possible extra member of row 15. The nominal 28 velocities fail even the generous scenario in 150,000 simulations. Adding hypothetical independent proper-motion errors of 0.15 mas/year per axis per star lets 13% through. A dark companion or biased motion could change the inference. There is no reason here to assume either.

[Mass test code](mass_test.py) draws the two individual astrometric vectors from their parallax and proper-motion covariance matrices. At common distance it adds the difference of refitted radial velocities with combined errors from the local orbital fits. The formal velocity errors include local fit covariance and residual inflation. Different releases are not combined as independent observations. The calculation assumes no covariance between stars and no radial-astrometric covariance. It ignores small perspective corrections. The fractions measure sensitivity to errors and geometry, **not probabilities of being bound**. A common cluster remains a strong alternative for 12. The faint source in row 15 has a 3.54 standard-error parallax offset and a nominal radial offset around 8 km/s, whereas four solar masses at 810 au allow only about 2.96 km/s. Its 4.24 km/s velocity error leaves considerable uncertainty.

[Inputs and corrected colors](neighborhoods/mass_inputs.csv) · [All scenarios](neighborhoods/mass_tests.csv) · [Gaia queries](neighborhoods/) · [Velocity fits](VELOCITIES.md)

For public inputs, run the saved correlations and old_extinction ADQL queries against the Gaia archive. The DR3 extinction table is used as a sensitivity check because the analogous DR4 request did not return those fields. The eight source numbers match across releases. Run `python mass_test.py` from this folder.
