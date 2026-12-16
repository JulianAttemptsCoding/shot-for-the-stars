# Two Gaia binaries with repeatable TESS eclipses

Julian | AI-assisted archival analysis | 15 December 2026 | Unpublished draft for review

**TIC 364822480 is the strongest candidate for a first report of eclipse timings.** TIC 454543162 is a second candidate with a small timing discrepancy. Both already have names, spectroscopic orbits and high automated eclipse scores from Gaia. No earlier target-specific eclipse epoch turned up in the sources checked. Priority remains open.

## Measurements

| Target | Primary epoch, BJD TDB | Period, days | Median QLP depth | Timed dips | Later dips timed | Worst early prediction error |
|---|---:|---:|---:|---:|---:|---:|
| [TIC 364822480](https://tessebs.villanova.edu/364822480) / TYC 3571-1230-1 | 2458705.03859 | 6.176624 | 6.87% | 28 | 22 | 2.43 min |
| [TIC 454543162](https://tessebs.villanova.edu/454543162) / TYC 9233-479-1 | 2458599.22732 | 2.486737 | 8.45% | 43 | 20 | 6.61 min |

Add an integer multiple of the period to the epoch for an approximate primary minimum. Digits preserve the fit. Residuals and method comparisons are diagnostics, not formal uncertainties. Use fresh timing before scheduling observations. No secondary eclipse or third body is claimed.

![Early and later sectors with a previously published comparison](predictions.png)

Blue points show early sectors. Orange points show later sectors. The third column is a rejected comparison. The upper panels show raw sector-normalized photometry clipped vertically for readability. The lower panels include only bracketed minima with usable difference images.

* **TIC 364822480**, Gaia 2089224272057900160, RA 301.1011375 deg, Dec +52.3933746 deg. Six minima through sector 41 predict 22 later minima across sectors 54-56 and 81-83. The independent 3 by 3 pixel extraction has a dip in all 41 windows with adequate sampling. The median aperture depth is 4.01%. Differences from QLP are plausible with different apertures and dilution. No usable IRSA ZTF measurements were returned.
* **TIC 454543162**, Gaia 5228121577547916800, RA 171.9493514 deg, Dec -72.1907623 deg. Twenty-three minima through sector 38 predict 20 later minima in sectors 64-65 about six minutes early. The alternate extraction recovers all 63 sampled windows, median depth 6.00%. Cadence, detrending and timing systematics need investigation before interpreting the drift.

## What was checked

The [Gaia archive](https://gea.esac.esa.int/archive/) gives DR4 SB1 periods of 6.176943 +/- 0.000392 and 2.486682 +/- 0.000036 days, respectively. Both photometric periods agree within twice the stated spectroscopic error. DR4 prob_ecl is 0.917 and 0.909 respectively, with blank best classes and no vari_eclipsing_binary row. Both have earlier DR3 spectroscopy. Credit Gaia for these prior indications.

[Screen](screen.csv) records 222 targets from the [initial query](screen.adql) after filtering and a broader second pass. TOP has no ordering, so use the frozen IDs for replication. Of those, 26 cleared the 12 arcsec VizieR and Eclipses by Appointment screen. This selection is exploratory. The earlier phase scouting included later data, so the early-sector fits are retrospective prediction checks.

[Priority results](prior.json) include live [VSX](https://vsx.aavso.org/) cones of 36 arcsec, SIMBAD references and aliases within 3.6 arcsec, NASA TOI lookup, and Villanova responses. Both Villanova pages explicitly returned no associated EB entries. Wider 150 arcsec [VizieR](https://vizier.cds.unistra.fr/) queries found nearby VSX eclipsers with different periods (5.858 and 6.2191 days) and unvetted [Kostov catalog](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/279/50) candidates starting at 26.2 and 24.8 arcsec. Those entries lack periods in table 2. They could include blended copies of these signals. No matching IJspeert candidate surfaced in either field. The nearest other Gaia source brighter than G=16.5 is 13.1 and 10.1 arcsec away. Maximum difference-image displacement was 3.5 and 3.1 arcsec at 21 arcsec per pixel, below 6.6 arcsec with a wider mask. Masks centered on the target can bias centroids. Unresolved blends remain possible.

[Identifier audit](audit.csv) lists 151 cached files including [Eclipses by Appointment](https://github.com/Snowstar38/eclipses-by-appointment), [Skydex](https://skydex.org/vultur-sb1-eclipsing-candidates), [RAVEN](https://zenodo.org/records/19661443), selected [MAST TCE files](https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_tce.html) and Zenodo supplements. The number after zen_ is the record ID. The checked column counts text members examined. This search can miss aliases, rounded IDs, nested archives, PDFs, coordinates alone, recent submissions and private work. A match needs inspection. Absence cannot establish worldwide priority.

### Previously reported systems excluded

* TIC 68814850 appears in [Jack Wallner's tables](https://zenodo.org/records/24677051), including secondary eclipse phase. TIC 299346246 appears in [Mitchell Coolican's objects.csv](https://zenodo.org/records/24842129). [Ground comparisons](profiles.png) independently recover both signals. The magnitude axis clips extreme outliers. The [shift counts](checks.csv) use dips above 0.08 mag and 2,000 phase shifts including zero, with nights grouped by integer BTJD. These are descriptive checks.
* TIC 63894419 matches the period under TIC 63894454 in [IJspeert et al.](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/691/A242), also flagged by [Tekulapally](https://zenodo.org/records/25226268). This is why nearby IDs matter.

## Reproduction

With Python, numpy, scipy, pandas, astropy, matplotlib and requests installed, run from this directory.

~~~sh
python candidates.py --fetch
python verify.py
~~~

The scripts use [MIT QLP](https://archive.stsci.edu/hlsp/qlp), [TESSCut](https://mast.stsci.edu/tesscut/) and ESA Gaia. The raw cache is in search/groups. The initial screen and audit scripts use the existing survey cache. The frozen CSVs preserve those results without requiring all the supplements. For the two rejected ground comparisons run python fetch.py followed by python report.py using [ZTF via IRSA](https://irsa.ipac.caltech.edu/Missions/ztf.html).

[Minima](eclipses.csv) use BTJD (BJD TDB minus 2457000), quality-zero SAP flux, local linear baseline, a 3.7% dip trigger and symmetry matching. The flux-deficit moment gives an alternate period within 0.000001 day for both retained systems. [Fits](candidates.csv) use the Gaia period for cycle assignment and unweighted least squares for epoch and period. [Pixel checks](pixels.csv) compare a 3 by 3 aperture within 0.045 day of early predictions against both sides at 0.135 to 0.270 day, requiring two samples per interval. This uses the same TESS exposures with a separate reduction. Timing cuts are stricter than the pixel test. No independent telescope confirmation is claimed.

## Suggested review request

Subject line - Checking prior eclipse timings for TIC 364822480 and TIC 454543162

I am preparing an AI-assisted analysis of public TESS photometry for two known Gaia spectroscopic binaries. I measured primary minima repeating every 6.176624 and 2.486737 days, respectively. Gaia already gives both high automated eclipse scores. I found no earlier target-specific eclipse epochs in the sources I checked. Are you aware of an earlier ephemeris, a blended detection under another identifier or a pending submission for either system? I would appreciate any references before making a priority claim.

Julian
