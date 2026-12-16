# A candidate third star in Puppis

> Updated 16 December 2026. [Two candidates remain under review](../doubles/STATUS.md) after checking all six proposed pairings against additional Gaia DR4 tables.

Julian | AI-assisted archival analysis | 2026-12-15 Pacific time | Unpublished

**TYC 5405-1190-1 (TIC 405169627)** is already a spectroscopic binary. Gaia DR4 reports an inner period of 2.562316 days from 22 primary velocity observations. A much fainter star lies 5.849 arcseconds southwest. Its distance and motion make it a plausible third member. Both points were already cataloged. The potential discovery is their association as a wide pair around an inner binary.

The candidate system is roughly 2,130 light-years away. The projected gap is about 3,820 Earth-Sun distances. The true three-dimensional separation and orbital motion remain unknown. The fainter star lacks a measured Gaia radial velocity in the data used here. A chance alignment or shared motion without a bound orbit is still possible.

![Gaia position and motion comparison](3033874742246494848.png)

## Evidence

| Quantity | Inner pair, unresolved | Candidate companion |
|---|---:|---:|
| Gaia DR4 source | 3033874742246494848 | 3033874742246495744 |
| RA, Dec in degrees | 113.778132, -12.209474 | 113.776613, -12.210134 |
| G magnitude | 10.853 | 17.586 |
| Parallax (mas) | 1.5303 +/- 0.0091 | 1.4628 +/- 0.0972 |
| Eastward motion (mas/yr) | +1.008 +/- 0.005 | +1.042 +/- 0.062 |
| Northward motion (mas/yr) | -3.000 +/- 0.004 | -3.040 +/- 0.043 |
| Astrometric fit quality (RUWE) | 1.006 | 1.021 |
| 2MASS | J07350675-1212340 | J07350638-1212363 |

[Gaia DR4](https://gea.esac.esa.int/archive/documentation/GDR4/) positions at J2017.5 give position angle 246.054 degrees east of north, separation 5.849 arcsec. [2MASS](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=II/246/out) gives 246.48 degrees and 5.78 arcsec from catalog coordinates. The fainter detection has contamination flags in all three 2MASS bands. [Pan-STARRS DR2](https://catalogs.mast.stsci.edu/panstarrs/) source 93341137766648238 has 39 detections within a mean-position offset of 0.109 arcsec from the companion. Multiple surveys establish the faint source. Their positional precision does not demonstrate orbital curvature.

Parallaxes differ by 0.69 combined formal standard deviations. The motion difference of 0.0524 mas/yr corresponds to about 0.16 km/s projected at the primary's inverse-parallax distance. This is consistent with a wide companion. These calculations use raw parallaxes and neglect covariance and systematic errors. The motion difference is comparable to its uncertainty. Of 2,148 other stars with G below 18 between 33 and 720 arcsec, 2,122 had usable astrometry. Zero passed both the 1.3 mas/yr motion and four-sigma parallax cuts. This is a local comparison after selecting candidates. It is not a false-alarm probability.

## Priority and discoverer code

The [Washington Double Star Catalog FAQ](https://www.astro.gsu.edu/wds/faq.html) explains discoverer designations and the role of refereed publication. **JUL** was tested as a provisional abbreviation of Julian. It produced no discoverer match in the four [GSU WDS files](https://www.astro.gsu.edu/wds/), the reference list or the [VizieR WDS](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=B/wds/wds) Disc wildcard query. The STF control returned records. Catalog snapshots can lag, and an unpublished or reserved designation can still conflict. JUL 1 is only a suggested code to ask about. The primary USNO site timed out during this search. No designation, naming right or first publication is secured.

The 1,198 input systems came from the [earlier Gaia SB1 query](../eclipses/two-clocks/screen.adql) with positions available. [Targets](targets.csv) freezes that unordered subset. We checked companions within 32.4 arcsec, G below 18, starting above 0.3 arcsec separation, primary parallax above 0.25 mas and motion above 2 mas/yr. The initial cuts left 157 matches. Requiring separation above 0.9 arcsec, RUWE below 1.6 for both, projected escape-speed mass threshold below five solar masses and a WDS coordinate separation above 110 arcsec left 44. This broad screen is intended to miss some real pairs in exchange for fewer ambiguous matches.

* A 45 arcsec search of WDS and the [El-Badry et al. catalog](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/MNRAS/506/2269/catalog) excluded 34 fields. [Review table](review.csv) tracks the remaining ten. Missing control fields mean the test was unavailable or skipped.
* The [WDS Supplement](https://www.astro.gsu.edu/wds/Supplement/wdss_summ.txt) had a match for a different candidate. Its nearest listed system to this target was about 286 arcsec away.
* The [5 kpc Gaia catalog](https://zenodo.org/records/17957444) excluded three more pairs. We verified the full 3,286,529 rows against MD5 4068b94651cd376b40fc95e5bb25cc9a. Neither target ID appears. The nearest component by sky position is 286.31 arcsec away.
* The SIMBAD cone and searches by Gaia, TIC, TYC and 2MASS identifiers yielded no prior report of the outer pairing. These checks cannot exclude all papers, alternative IDs or pending submissions. The stronger alternate-ID defense is the coordinate check. The other candidates have weaker support, especially discrepant radial velocities or close blends.

[Astrometry](astrometry.csv) preserves the two rows. Use Python with numpy, pandas, requests, astropy and matplotlib. Run screen.py, index5.py, review.py, verify.py, then python chart.py 3033874742246494848. The first two steps use the network and write a large cache in search/groups. The local cache already supports repeating the final three steps. Live catalog changes may change counts. The plot is a catalog diagram.

## Unsent request for [WDS review](https://www.astro.gsu.edu/wds/wdstext.html#thanks)

Subject line - Prior measures and discoverer designation query for TYC 5405-1190-1 in Puppis

Dear WDS team,

I am assessing a possible wide companion to the Gaia DR4 spectroscopic binary TYC 5405-1190-1, at RA 113.778132 deg, Dec -12.209474 deg. Gaia DR4 positions for sources 3033874742246494848 and 3033874742246495744 give a separation of 5.849 arcsec and position angle 246.05 deg at J2017.5. Their proper motions differ by 0.052 mas/yr. The fainter component is also present in 2MASS and Pan-STARRS.

Could you check whether the pair has an existing or pending measure, designation or earlier reference in WDS or WDSS? If it is eligible, would a refereed analysis of the archival measures qualify for a discoverer designation, and is JUL available? I would appreciate any guidance on additional observations needed.

Thank you,
Julian
