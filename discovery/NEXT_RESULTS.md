# Follow-up results · 17 December 2026 UTC

All data are free public catalog records, public pattern archives or local calculations. These findings are provisional. There has been no external submission.

## The possible fourth star

[CD-77 721 investigation](log/3-cd77-outer-priority.md) · [calculated limits](wide/outer_limits.csv)

The far star's transverse motion is consistent with a very wide companion under some plausible geometries. The corrected relative speed is 0.229 km/s at a projected 50,904 au. There is no reliable radial velocity. A close faint neighbor must also be verified before counting four stars. The nearest cataloged cluster has substantially different distance and motion. Checks found no earlier association in the available records. The VizieR mirror failed several new control queries, so keep priority open.

## Julian's Knight

[Proof and prior work](KNIGHT.md) · [earlier examples](shape_audit.csv) · [same-speed examples](speed_audit.csv)

The short shape has antecedents under four other rules. The exact minimum, the two-generator classification and the route from the long seed to the short seed remain the results worth reviewing. The new count of 2³² rules preserving both exact trajectories suggests a more general question. Which of those rules also preserve the minimum?

## Ten additional wide pairs

These are all ten cases from the broader screen outside the preferred sample after the same initial WDS and 5 kpc exclusions. They are weaker by design. The [table](wide/extra_candidates.csv) includes both component IDs and the [supplement slices](wide/extra_wdss.csv) record earlier entries. A missing VizieR response was never treated as a negative. No priority conclusion follows for the unresolved fields.

| Gaia primary | First assessment and next test |
|---|---|
| 3761161272663049472 | Best of this batch for imaging. At 5.92 arcsec and G 19.09, the companion has a DR3 identifier but missing DR3 parallax. Its DR4 parallax difference is 2.30 formal errors. Verify it on independent images. |
| 6210779690798250624 | At 6.05 arcsec, the projected mass floor is 2.44 solar masses. The secondary velocity is invalid. Check photometry, stellar masses and a second astrometric epoch. |
| 852572418668976896 | The measured velocities agree within errors, but projected motion alone needs 4.58 solar masses. Test the mass budget first. |
| 5421442354803252864 | Projected mass floor 4.57 solar masses. The secondary's velocity range exceeds 250 km/s. Check for blended observations or another binary. |
| 5444149640737927168 | A 13.5 km/s nominal radial discrepancy and missing robust transit statistics make this low priority. Test for a bad velocity before any further interpretation. |
| 4581688287504508288 | Already linked by Gaia multiplicity. Use as a positive control for a faint, close match. |
| 2844378208157573376 | WDSS 2311208+254745 lies 1.30 arcsec from the primary. Check component geometry before considering it new. |
| 4718309444840683648 | WDSS 0205001−572224 is 0.36 arcsec away and has historical measures. Set aside. |
| 997765334299331072 | WDSS 0625596+554351 and a third Gaia identifier linked to both components merit a component crosswalk. |
| 3842271249011176576 | Already linked in GBMS and within 1.23 arcsec of WDSS 0916159−000756. Use to check how multiple components are counted. |

## Ten orbital anomalies from a separate screen

Using the existing [Gaia DR4 query](wide/fetch.py), I screened the capped sample of 30,000 single-lined spectroscopic binary solutions. Requiring estimated absolute G above 3 without extinction correction, at least 25 reported primary observations, period over two days and eccentricity below 0.5 left 15,754 rows. Ten had a spectroscopic mass function above 0.4 solar masses. All ten are outside the original 1,198 and the subsequent 2,400 target lists. The search is exploratory. It gives no rate estimate.

The mass function is P K³ (1−e²)^(3/2) / (2πG), where K is the fitted velocity semi-amplitude. Errors in K are amplified by cubing. A high value can come from a false orbit, a blended spectrum, a luminous companion or an unresolved multiple. It cannot by itself identify a compact object. See the [Gaia SB1 methods paper](https://arxiv.org/abs/2612.07386), [fits](wide/checks/sb1details.csv), [spectroscopy checks](wide/checks/sb1rvs.csv) and [derived values](wide/mass_review.csv).

| Gaia DR4 ID | Period, days | Mass function, solar | Good / total | Assessment and next test |
|---|---:|---:|---:|---|
| 5996887295822366976 | 2.7513 | 0.461 | 32/33 | First choice. An alternative astrometric solution agrees within 0.00033 days. Check whether the solutions share inputs. Test the period and half-period in public photometry. |
| 1583774486095457664 | 4.9509 | 0.498 | 33/40 | Precise amplitude, catalog primary mass 0.87 solar. Look for eclipses or rotational modulation, then test the velocity curve. |
| 5258142235029970816 | 9.477 | 0.408 | 16/25 | Gaia also gives a 1.60689-day eclipse solution. The ratio is about 5.9. Test aliases and nearby variable stars before inferring two orbits. |
| 5252638006786418560 | 11.980 | 1.283 | 14/28 | Large implied mass, but 16 deblended spectroscopy transits. Compare clean velocities and variants of the light curve. |
| 2057684098122582656 | 6.884 | 17.681 | 14/51 | Extreme fit. Its amplitude is 299 ± 47 km/s. Reconstruct individual velocities and alternate periods before interpreting it physically. |
| 2046699324131310976 | 4.028 | 0.685 | 36/48 | Strong amplitude but nonzero flags and high goodness-of-fit statistic. Decode the flags and compare photometric period. |
| 2089581170959435136 | 8.820 | 0.701 | 25/45 | Amplitude is only 7.5 times its quoted error. Test period stability when withholding individual seasons. |
| 3407838266255396352 | 5.138 | 0.587 | 14/26 | Sparse accepted observations. Verify phase coverage before fitting another model. |
| 5516719985161534208 | 2.626 | 0.579 | 18/39 | Robust velocity range is 1.95 times the model's full span. Check rejected epochs and potential contamination. |
| 5786356760685928704 | 5.286 | 0.468 | 19/32 | Large fit statistic and 14 deblended transits. Check whether the signal survives cleaning. |

Run `python discovery/wide/mass_search.py` to reproduce the derived table from saved targets and public query results. To repeat the selection, use the original 30,000-row cache if present. A fresh unordered API query may return a different sample. The Gaia DR3 orbital query returned no rows for these IDs. That alone says nothing about historical discovery.
