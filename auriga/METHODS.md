# Auriga verification notes

From the repository root run `python fetch.py` and then `python check.py`. The input directory preserves survey query text. Bulk extracts are fetched from the original services. Keep source identifiers as 64-bit integers or strings. No credentials or personal identifiers are required.

## Discovery and recovery

The [ESA Gaia DR4 archive](https://gea.esac.esa.int/archive/) supplied the measurements. The initial patch is row group zero in [this GaiaSource Parquet file](https://cdn.gea.esac.esa.int/Gaia/gdr4/GaiaSource/data/region=0111/sector_001/GaiaSource_0111_001_001.parquet). Of 431,530 rows, 94,030 met the brightness, parallax, RUWE and uncertainty cuts. The download script generates a compressed discovery CSV that preserves those rows and their order. All 16 selected source IDs and their G magnitudes, parallaxes and proper motions were checked against a separate ESA TAP retrieval. None had unreliable astrometry or G photometry flags. None showed a nonzero multi-peak image fraction.

[recover.py](recover.py) uses a unit-sphere position represented in three Cartesian components and scaled by 0.12°, both proper motions by 0.19 mas/yr, and parallax by 0.075 mas. Around each point it counts neighbours within 1.42 scaled units, visiting dense neighbourhoods first. Three median recenterings and a final radius of 1.43 recover the 16 candidate IDs around source 190644119280306048. The final membership list is a search selection. It is not a list of confirmed cluster members.

The wider scan explored multiple scales. The [survey controls](../search/README.md) describe the position shuffles. Results depend on the boundary of each file and the order in which adjacent peaks are suppressed.

## Local tests

The field comes from [deep79793.txt](data/deep79793.txt) in DR4 and [d379793.txt](data/d379793.txt) in DR3. The queries prefilter proper motions and parallax, so the chart shows a subset of the sky population. The comparison uses a fixed centre from the 16 stars, RUWE below 1.45, and parallax within 2.5 combined errors of 0.322 mas. A 0.025 mas allowance is added in quadrature. Require total two-dimensional proper motion residual below 2.5 error units after adding 0.065 mas/yr per component in quadrature. These allowances are exploratory. No source-specific parallax offset, dust model or covariance fit has been applied.

[verify.py](verify.py) calculates counts using 6, 9 and 12 arcminute radii. Expected counts scale the 15–50 arcminute annulus in DR4 or the 15–28 annulus in DR3 by the area ratio. The DR4 bright counts are 13, 21 and 27, versus 1.38, 3.10 and 5.51. At 9 arcminutes, tightening the 2.5 cuts to 1.8 retains 19 bright stars. Loosening to 3.2 retains 22.

[diagnostics.py](diagnostics.py) scans 4,520 overlapping nine-arcminute circles, with centres between 18 and 42 arcminutes away. None exceeds 11 bright matches at the main cuts. The target has fewer total bright stars in the prefiltered sample than the median comparison field, 548 vs 617. Fainter counts are less unusual and are sensitive to selection. A post hoc Theil–Sen colour fit to the discovery sample above G = 15.7, extrapolated with a ±0.16 mag tolerance, selects nine stars in G = 18.5–19.5 versus about three expected. The number is sensitive to the chosen trend and tolerance. Grid points are strongly correlated.

## Other surveys and possible confounders

The [IRSA TAP service](https://irsa.ipac.caltech.edu/TAP/) supplied the 2MASS point-source query. Fifteen positional matches agree with the number of Gaia DR3 2MASS links. With ph_qual AAA and cc_flg 000 the ten clean matches have Spearman correlation 0.915 between J and J−K. This trend alone cannot separate a cluster from reddened field stars.

The ESA external LAMOST DR9 tables yielded two matches within two arcseconds from 251 low-resolution rows and none from 112 medium-resolution rows. Both separations are below 0.12 arcseconds. The two LRS catalogue redshifts give approximate cz values of −38.7 ± 4.0 and −31.0 ± 1.8 km/s, using printed redshifts and formal uncertainties. The first spectrum has g-band signal-to-noise of only 7.42. [spectra.py](spectra.py) refits broad hydrogen absorption lines in the heliocentric vacuum spectra [43312021](https://www.lamost.org/dr9/v1.1/spectrum/fits/43312021) and [254912247](https://www.lamost.org/dr9/v1.1/spectrum/fits/254912247). The fitted line centres vary by tens of km/s across transitions. There is no precise common radial velocity. No Gaia catalogue radial velocity was available for these 16 stars.

Individual DR4 GSP-Phot ages range widely. Comparing single-star estimates to a cluster isochrone is only a screening test. Ten hot-star pipeline estimates have median visual extinction 2.36 mag. The GaiaDR4_OC_6 fit in [Table 7](https://arxiv.org/html/2612.03738v1) gives 2.67 mag and distance modulus 12.18. The possible overlap must be checked by coordinates or members. The paper directs readers to CDS for the full tables. The preprint source archive did not include them.

## Prior work and attribution

- [Unified Cluster Catalogue](https://ucc.ar/database/), file clusters_26061511.csv.gz from its web manifest, 18,299 centres. [Hunt & Reffert](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A+A/686/A42), 7,167 rows in the [archived comparison file](https://zenodo.org/records/19051090). Closest Hunt centre is HSC 1329 at 29.9 arcminutes.
- [SIMBAD](https://simbad.cds.unistra.fr/simbad/) at CDS Strasbourg, cone within 0.25° and exact Gaia DR3 identifier checks. The nearest listed infrared candidate [SUH2012] G169.921+02.052 is 12.05 arcminutes away. The three candidate centres have only one or two bright matches each inside 6 arcminutes, compared with 13 here.
- [Recent Perseus-arm search](https://arxiv.org/abs/2603.26572), table positions checked. [Dusty-disk search](https://arxiv.org/abs/2611.29181), Figure 1 screened only. An exact member-level comparison remains outstanding. A catalogue gap does not establish originality.
- This work uses data from the European Space Agency mission Gaia, processed by the Gaia Data Processing and Analysis Consortium. See [ESA's acknowledgements](https://www.cosmos.esa.int/web/gaia-users/credits). It also uses SIMBAD, the LAMOST survey operated by the National Astronomical Observatories, Chinese Academy of Sciences, and 2MASS, a joint project of the University of Massachusetts and IPAC/Caltech, funded by NASA and NSF. Check each archive’s attribution and reuse terms before any release.
