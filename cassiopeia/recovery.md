# Two close neighbours recovered in earlier images

The two closest faint sources in the Cassiopeia search appear in archival Pan-STARRS images as well as Gaia. The stronger new evidence concerns **two separate light sources at each location**. We cannot tell from these measurements whether either pair orbits together. Both components of each pair already have Gaia identifiers.

![Relative positions recovered in three filters compared with control fields](results/recovery.png)

## What the images show

| Lead | Bright and faint Gaia identifiers | Gaia separation | Position angle east of north | Pan-STARRS separations in r, i, z |
|---|---|---:|---:|---|
| 1 | 531816804945501568 and 531816804940667776 | 1.728″ | 39.12° | 1.783″, 1.810″, 1.753″ |
| 2 | 531815533635145984 and 531815533632837376 | 2.805″ | 83.02° | 2.756″, 2.793″, 2.808″ |

The [earlier catalogue match](faint.md) missed the first neighbour because the nearest Pan-STARRS stack entry was the brighter star. We therefore measured the light distribution directly in the [Pan-STARRS archive](https://ps1images.stsci.edu/).

1. For each close pair, fit the primary star with an elliptical Moffat profile plus a tilted background in a 29 × 29 pixel window. Search the smoothed residual between 1 and 3.25 arcsec for the brightest peak. This search uses the primary position and the selected separation range. It does not use the Gaia companion direction.
2. Fit two stars with a shared profile, allowing the secondary centre to move up to two pixels per coordinate from the peak. Compare the resulting displacement with the Gaia displacement projected through the image coordinates. The [largest disagreement](results/image_recovery.csv) across both pairs and three filters was 0.170″.
3. Repeat around nearby Gaia stars of G 14.5–19. The closest residual peak to the predicted displacement among [the control fits](results/image_controls.csv) was 0.978″ away. There were eight comparison stars per filter for lead 1 and sixteen for lead 2. Several bands reuse the same stars.
4. As a separate check, centre nearby comparison stars and subtract their median normalized halo at the predicted offset. Fit an empirical stellar profile to the residual. For lead 1 the i and z bands agree within 0.04″. The r-band fit runs to its position limit. Lead 2 agrees within 0.02″ in all three. The [contrast diagnostics](results/image_contrast.csv) depend on the local background and template stars. They are unsuitable for calibrated photometry or formal detection significances.

The stacked images have a nominal scale of 0.25″ per pixel. Their observation headers refer to 2012, but stacks combine exposures. The three bands and two methods share data and image systematics. The offsets are too uncertain to confirm relative motion at the level needed for a physical binary.

## What Gaia can establish

For lead 1 the difference in proper motion is −0.092 ± 0.412 and +0.021 ± 0.545 mas/yr in the two components. The parallax difference is −0.043 ± 0.894 mas. The formal errors allow a wide range of distances and motions. The brighter star itself has a corrected parallax of 0.201 ± 0.047 mas, about 1.8 formal errors below the group mean. Both close primaries entered through the expanded selection, outside the original 18. See [all five geometries](results/pair_geometry.csv).

The [Gaia DR4 checks](results/pair_archive.csv) used 39 unique source IDs from the bright sample and all nearby faint candidates. No row for the ten stars in the five leads appeared under the queried identifiers in the resolved pair, optical pair, acceleration, two-body orbit, multiplicity or environment results. The search includes both component columns for the pair tables. Catalogue selection restricts what an empty result means. See [Gaia's resolved pair processing](https://arxiv.org/abs/2612.05719).

The [Washington Double Star Supplement mirror](https://www.astro.gsu.edu/wds/Supplement/wdss.html) is dated August 2024. We parsed 7,434 component positions from entries with identifiers starting 0116 through 0118. No [component match](results/wdss.csv) lies within 5″. This limited interval could miss companions indexed under a distant primary. The mirror cannot exclude later publications or additions. A current literature and catalogue check remains necessary before any priority claim.

## Could field stars produce the signal?

We independently reproduced the seven neighbours within 8″ by spherical matching. Each faint star counts once. A second statistic compares each neighbour directly with its closest selected bright star using the faint source's covariance and the primary's diagonal variances. The score sums exp(−D²/2), where D measures astrometric disagreement in units of the combined errors. Cross-star correlations are unknown.

Each simulated set contains 24 distinct real primaries matched on brightness, proper motion and corrected parallax. The matching scales were 0.4 mag, 0.4 mas/yr per component and 0.12 mas. With 64 choices per target and a 9–29 arcmin field annulus, the relative score was 2.80 versus 0.51 expected. Two of 5,000 draws reached the observed score. After removing flagged faint astrometry, the score was 2.33 versus 0.28. We also varied the pool size and repeated the test within 12 arcmin. [All controls](results/matched_pairs.csv) reuse many of the same stars. These are conditional diagnostics of a pattern found after inspecting the field. They do not account for every earlier search decision or prove that any specific pair is bound.

## Reproduction and credit

The repository fetch and check commands run [cutout retrieval](imaging.py), [image fits](recover_pairs.py), [Gaia queries](associations.py), [supplement parsing](wdss.py) and [field comparisons](matched.py). The FITS cutouts and raw catalogue files stay outside Git. Credits include Pan-STARRS1, STScI/MAST, ESA Gaia/DPAC, USNO and the Georgia State University mirror.

The defensible result so far is an archival measurement of previously catalogued Gaia sources. A potential human contribution would be an independent observing campaign with calibrated multi-epoch relative astrometry and a documented analysis. Recognition depends on originality and review. The [USNO FAQ](https://crf.usno.navy.mil/wdscfaq) discusses discoverer codes. No name or discovery credit has been assigned.

## Can earlier positions establish relative motion?

The [Pan-STARRS detections](results/epoch_measures.csv) test both components on the same image with S/N at least 5 and PSF quality above 0.9. Leads 1 and 4 yield no paired detections. Leads 2, 3 and 5 yield 7, 11 and 37 on 5, 8 and 20 separate MJD days. Their [median residuals](results/epoch_summary.csv) of 89, 92 and 80 mas dwarf predicted shifts of only 2.5, 1.8 and 1.6 mas.

For lead 2, anchoring at Gaia epoch 2017.5 gives eastward motion of −13.6 mas/yr (night bootstrap interval −22.2 to −5.1). Fitting Pan-STARRS alone gives +50.5 mas/yr. The [seeing split](results/epoch_sensitivity.csv) shifts the median east residual from 20 to 65 mas. Night resampling cannot remove centroid bias. These images cannot establish binding. The [WDS supplement](https://www.astro.gsu.edu/wds/Supplement/wdss.html) also illustrates why a survey pair offers no assured personal designation. Reproduce with the [optional pipeline](../search/west.md).
