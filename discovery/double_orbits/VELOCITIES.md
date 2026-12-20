# Four velocity curves, two different prospects

[View the four curves](four-clocks.png) · [Periods and cross-validation](period_challenge.csv) · [Mass limits](velocity_challenge.csv) · [Scan-angle tests](actual_angles.csv) · [Prior listings](PRIOR.md)

**Row 12 is the better follow-up target.** The two short-period velocity signals appear robust. Their projected outer separation is about 28,260 au, or 0.14 parsec. Their average velocities agree within uncertainties, but those uncertainties exceed the speed that would distinguish a likely bound system from two stars passing through the same region. The alternative of a cluster deserves a direct check.

**Row 28 has a serious mass problem.** If we take the reported sky motions literally, the pair already needs more than six solar masses to be bound, even with zero relative radial velocity. The two sources have red colors, with Gaia BP−RP of 1.75 and 1.46. A mass and extinction check is needed. The inner signals may be genuine even if the outer pair is not bound.

## Period tests on individual visits

The columns labeled A and B follow source1 and source2 in [the study table](prior_screen.csv), not a formal component designation. The primary data are [Gaia DR4 single-source epoch velocities](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html). This is an independent calculation on Gaia measurements used by the catalog, not a second observatory confirming the signals.

| Source | Valid measurements | Local Kepler fit, days | Held-out score at own period | Held-out score at partner period | Groups removed one at a time, restoring same peak |
|---|---:|---:|---:|---:|---:|
| 12 A | 24 | 5.57678 | 0.941 | −0.345 | 17/17 |
| 12 B | 51 | 2.72043 | 0.878 | −0.460 | 18/18 |
| 28 A | 27 | 2.58639 | 0.987 | −0.425 | 20/20 |
| 28 B | 22 | 3.87138 | 0.992 | −0.279 | 18/18 |

For each of these four stars the strongest unrestricted sinusoidal peak between 1/1,200 and 4 cycles per day matches the reported period to the grid resolution. In each case zero of 2,047 shuffles of velocities together with their errors produced as large a maximum anywhere in that grid. The finite-sample add-one fraction is 1/2,048. This is a check against shuffled noise under exchangeability. It is not a false-discovery probability for the selected sample. The full survey also includes stars with very short records.

The held-out score is one minus the weighted prediction error relative to a constant fit. The fits include the first two harmonics and reserve each group of observations linked by gaps of at most one day in turn. Periods in the prediction comparison are fixed at published values. We additionally re-searched the full grid after each omission, counting peaks within 1.5 inverse time spans of the published frequency. All four survive removing flagged outliers and averaging into blocks of at most six hours.

**One failed check is important.** Collapsing each chain of visits to a single time and velocity made 12 B peak at 1.80669 days. One chain spans 3.50 days, exceeding the 2.72-day period. This compression also breaks a noiseless signal with the fitted shape. The [uncompressed Kepler fits](alias_refit.csv) give reduced chi-squared 18.80 near the proposed alternative versus 2.30 near 2.72 days. The latter is favored but shows excess scatter. Formal errors should be treated accordingly.

## Viewing angle and possible blending

The [commanded scan law](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_auxiliary/ssec_dm_commanded_scan_law.html) was matched by transit field and barycentric time. As a geometry check, the predicted separation along the scan agrees with the time offset encoded in paired transit IDs to median absolute residuals of 0.06″ and 0.05″ for rows 12 and 28 respectively. Removing visits whose predicted cross-scan separation is at most 3″ retains all four periods. A two-harmonic scan-angle-only model performs worse than a constant on withheld groups for every star.

[Actual image astrometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) matches 120 of the 124 radial-velocity visits by exact transit ID. No matched entry is flagged as blended or multi-peak there. The four missing angles were left out of the actual-angle test. Astrometric image flags do not rule out overlapping spectra. The [visit-level table](actual_visits.csv) includes 83 additional epochs from row 15 as a comparison with a catalogued outer pair.

## Direct spectrum flags

The [epoch spectra](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_spectrum.html) matched all 207 transit IDs for rows 12, 28 and 15, with none explicitly flagged as contaminated. Processing had deblended at least one detector for 11/24 and 17/51 visits in row 12 and 1/27 and 2/22 in row 28. Removing every such spectrum leaves the strongest periods at 5.5853 and 2.7204 days for row 12, and 2.5863 and 3.8717 days for row 28. Only 13 epochs remain for 12 A. Its sparse-series peak is near the catalog period and shifted by 0.0084 day. These cuts check sensitivity to processing, and do not confirm the signals with an independent instrument. Gaia's own orbit flags retain 23, 51, 26 and 22 visits in the same order. Run `spectral_flags.py` for the [spectral flags and raw velocities](spectral_flags.csv).

## Conditional binding tests

With common distance and projected separation, the sky motion alone corresponds to mass floors of 1.57 and 6.01 solar masses for rows 12 and 28. Including the refitted center-of-mass radial velocities gives nominal mass floors of 1.69 and 7.03 solar masses. For four solar masses, row 12 would require an absolute radial-velocity difference below about 0.39 km/s. We obtain 0.09 with combined uncertainty about 0.96 km/s. This does not resolve the binding question. The calculation neglects perspective differences here, whereas the initial full-space search includes them. Either estimate is conditional on the astrometry tracing the centers of mass.

Row 15, a known outer pair, remains interesting. Its periods near 4.3844 and 6.5839 days survive every group omission, including all 15 and 29 groups respectively. Its mass floor with refitted velocities is about 3.04 solar masses. A near ratio alone does not establish a physical resonance.

## Replay and attribution

From this directory use `epoch_data.py` for public inputs and `blind.py` for the slow shuffle experiment. The latter saves one result per star. Then run `challenge.py`, `alias_test.py`, `angles.py`, `actual.py` and `plot_periods.py` with Python. The extra dependencies are PyArrow and Matplotlib. Use [the original methods](README.md) to reproduce the source selection. The exact unrestricted frequency grid differs slightly between the shuffle and group checks, at six and twelve samples per inverse baseline respectively. Local Kepler fits use five starting angles near the tested period and include a residual-scale inflation when needed. They are not global orbit posteriors.

This research uses the [ESA Gaia mission](https://www.cosmos.esa.int/gaia) data processed by the [Gaia Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac/consortium), supported by national institutions under the Gaia Multilateral Agreement. Catalog entries, independent reanalysis, and confirmation of gravitational binding are distinct levels of evidence.

## Final visit check

The [grouped tests](visit_controls.csv) kept each group of velocity observations together and randomly reversed its residuals about the weighted mean, searching the whole period range each time. For the six sources in rows 15, 12 and 28 all add-one fractions were below 0.0005 over 7,638 to 11,937 trials per source. This tests symmetric group noise, not binding or priority. [Full search](all_blind.csv) recovered both periods in 28 of 41 candidates.
