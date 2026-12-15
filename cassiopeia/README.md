# A compact stellar group in Cassiopeia

**15 December 2026 Â· Candidate for independent verification**

Eighteen stars in the direction of Cassiopeia share a small area of sky, distance range and proper motion. The strongest evidence is the concentration of bright stars. Whether they constitute a distinct open cluster remains unresolved. **Discovery priority is unverified.**

| Coordinate or measurement | Value |
|---|---|
| Median position in degrees | RA 19.30296Â°, Dec +68.12961Â° |
| Galactic position | â„“ 125.3384Â°, b +5.3784Â° |
| Median parallax | 0.2414 mas raw, 0.2988 mas bias-corrected |
| Proper motion, east and north | âˆ’1.4075 and +0.6842 mas/yr |
| Distance estimates | 3.35 kpc from the corrected median, 3.53 kpc from the corrected weighted mean, 3.36 kpc from median Gaia GSP-Phot estimates |

The [Gaia correction and stellar model fits](distance.md) bring the distance estimates into closer agreement. The age remains sensitive to dust and unresolved pairs.

![Sky positions, proper motions, brightness and counts in Cassiopeia](results/cassiopeia.png)

## What the tests found

Within six arcminutes, **24 bright stars** match the distance and motion criteria. The surrounding density predicts **2.59**. Among 5,640 nearby comparison circles, the largest count is nine. The circles overlap. The search selected this location for being unusually dense, so the count ratio is descriptive and does not give a discovery probability.

| Magnitude range | DR4 matches | Expected | DR3 matches | Expected |
|---|---:|---:|---:|---:|
| Brighter than 18.5 | 24 | 2.59 | 32 | 10.35 |
| 18.5 to 19.5 | 9 | 9.17 | 53 | 42.64 |
| 19.5 to 20.5 | 32 | 33.69 | 124 | 128.81 |

**The fainter sample is the main caution.** The DR4 data show no convincing excess in either fainter bin. A colour filter also gives only weak support. A common origin and a shared age are plausible but unproven. Tests of the 18 discovery stars found the following.

- The earlier Gaia release contains all 18 source IDs. The two releases share observations. The high-precision DR4 proper motions have dispersions of 0.052 and 0.058 mas/yr along the two axes.
- Two stars occasionally showed multiple image peaks. Excluding both leaves 16 stars with a strong colourâ€“magnitude trend, Spearman correlation 0.90. A shared trend can also arise among field stars.
- Sixteen have [2MASS](https://irsa.ipac.caltech.edu/Missions/2mass.html) positional matches within 1.5 arcseconds. Eight have AAA photometry. No radial velocities are available for the 18 in the Gaia extract, and the [LAMOST](https://www.lamost.org/dr9/) DR9 low-resolution cone was empty. DR12 spectroscopy misses the candidates too. A shared line-of-sight velocity remains untested.
- Gaia gives source 531815430551081600 a high eclipsing-class score. It has no dedicated Gaia eclipsing-binary row in the query. The classifier score alone cannot establish an eclipse or a distance.

## Has anyone reported this group?

The [Unified Cluster Catalogue](https://ucc.ar/database/) snapshot contains 18,299 entries. The nearest centre is [UPK 252](https://ucc.ar/_clusters/upk252/), 17.6 arcminutes away. Its 1.182 mas parallax and southward motion differ sharply from the candidate. [CWNU 3917](https://ucc.ar/_clusters/cwnu3917/) lies 32.6 arcminutes away and has an eastward component of âˆ’2.211 mas/yr. The nearest [Hunt & Reffert](https://zenodo.org/records/19051090) centre lies 62.9 arcminutes away. No cluster classification was found in the 112 returned [SIMBAD](https://simbad.cds.unistra.fr/simbad/) objects within 0.35Â°.

The position falls outside the stated search footprint of the [December Gaia DR4 anticentre study](https://arxiv.org/abs/2612.03738). The [November dusty-disc study](https://arxiv.org/abs/2611.29181) was screened visually using Figure 1, without a complete source-level comparison. Catalogue omissions and unpublished work remain possible. The group has no proposed personal name.

The strongest next evidence would be an independent membership comparison with newer catalogues, spectra of several bright members and an independent extinction constraint. If the result is original, someone who materially validates and documents it could seek recognition in a research note and propose a discoverer-linked catalogue designation. Its acceptance would depend on scientific review and subsequent use.

[Pan-STARRS follow-up](photometry.md) finds a narrow colour sequence among 17 clean matches. One close pair explains the positional outlier. Evidence for a faint population remains weak.

[Foreground dust and youth tests](dust.md) use 30 field giants to constrain reddening. The age remains model-dependent, and SDSS DR19 supplies no matching velocity.

[Individual membership and nearby groups](membership.md) compares all 24 bright candidates against the UCC and ten VizieR tables. No matches were found. The catalogue checks leave discovery priority open.

[Five faint neighbours](faint.md) show an exploratory concentration near the bright stars. The signal depends on astrometric weighting, and none is a confirmed binary.

[Pan-STARRS pixel measurements](recovery.md) recover the two closest neighbours in three bands. The observations confirm the image structure. Orbital motion and discovery priority remain open.

## Reproduction

From the repository root use `python fetch.py` followed by `python check.py`. The [source identifiers](results/stars.csv), [counts](results/counts.csv), [proper-motion controls](results/velocity_controls.csv) and [methods](METHODS.md) are included. This analysis uses [ESA Gaia / DPAC](https://www.cosmos.esa.int/web/gaia-users/credits), SIMBAD at CDS, the Unified Cluster Catalogue, LAMOST, and 2MASS, a joint project of the University of Massachusetts and IPAC/Caltech funded by NASA and NSF.

[Priority checks and the route to a catalogue designation](followup.md)
