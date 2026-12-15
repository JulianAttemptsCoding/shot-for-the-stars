# Does an existing cluster account for these stars?

**We found no published membership match for the 24 bright candidates in the catalogues tested.** The closest entries with similar motions also appear to be separate concentrations. This supports further investigation. It does not establish that the group is new, gravitationally bound or eligible for a particular name.

## Matching individual stars

We compared Gaia identifiers and independently searched by sky position in the [15 June 2026 Unified Cluster Catalogue release](https://zenodo.org/records/20705026). The 1,094,716 listed stars cover 18,299 entries. None of the 24 candidates shared a source ID with a listed star. The nearest positional match to any of the 24 was 459 arcsec away. The comparison used catalogue positions directly. A 2 arcsec tolerance also accommodates small epoch and frame differences.

The [recovered scan](../search/member_audit.csv) contains 74 detections across eight fields and three scales. Detections can overlap. Ranked by the original local contrast, the 18-star seed set is the highest-scoring detection without a UCC member. Every higher-scoring detection has at least 17 positional matches. However, **49 of 74** detections have zero identifier matches. These include sparse fluctuations and known structures.

A second check used [ten VizieR membership tables](results/vizier_members.csv) within 20 arcmin. The tables cover Cantat-Gaudin and collaborators, Hunt & Reffert including rejected systems, van Groeningen and collaborators, Chi and collaborators, He and collaborators, and two Kounkel catalogues. None matched within 2 arcsec. The nearest Kounkel entry was 13.2 arcsec away. The [12 groups](results/theia.csv) represented in the 2020 Kounkel sample have catalogue distances of 136–1,716 pc, well in front of the candidate. The two Hunt tables each return the same HSC 984 star.

The [positive controls](results/membership_controls.csv) explain why checking multiple catalogues matters. In another field, detection 15130 had zero UCC matches but five of its eleven stars appear in Kounkel's group 131. Seven of eight stars in detection 18164 match UBC 10a in Hunt & Reffert. The results use a 45 arcmin cone around the first control, wide enough to include both samples. See [VizieR queries](vizier_members.py) and the separate [486-cluster comparison](followup.md).

## Could this be an extension of a larger group?

We took UCC members within four degrees, retained entries with at least three stars in that region and median catalogue parallax 0.1–0.5 mas, and ranked the [neighbours](results/nearby_groups.csv) by median proper-motion offset. For the top two, all 50 identifiers matched [Gaia DR4](data/nearby.txt) within 0.02 arcsec of their UCC coordinates. These are membership lists supplied by UCC. Their physical reality is itself uncertain.

| Sample | Stars | Centre separation | Corrected parallax, mas | Median east, north motion, mas/yr |
|---|---:|---:|---:|---:|
| Candidate | 18 | 0° | 0.286 | −1.407, +0.684 |
| CWWDL 13054 | 25 | 1.21° | 0.247 | −1.531, +0.589 |
| FSR 0549 | 25 | 3.11° | 0.214 | −1.444, +0.612 |

These [means](results/neighbour_motion.csv) add 0.015 mas in quadrature to the parallax errors when weighting each star to limit the leverage of precise sources. The original [distance estimate](distance.md) uses formal errors. In 10,000 within-list resamples the candidate minus CWWDL 13054 eastward motion difference has a central 95% range of +0.086 to +0.181 mas/yr. The parallax difference interval includes zero. Against FSR 0549 the parallax difference spans +0.040 to +0.102 mas. These [resampling ranges](results/sample_offsets.csv) condition on preselected lists and ignore spatially correlated errors and projection effects.

A [fresh Gaia query](data/corridor.txt) recovers exactly the previous 24 stars inside 6 arcmin after correcting parallaxes individually. We applied the same motion and parallax residual scales as the [initial search](METHODS.md), centred on the table values, with RUWE below 1.45 and G below 18.5. We then looked along the 72.55 arcmin line to CWWDL 13054, excluding the first and last 12 arcmin along it. The central strip extends 6 arcmin each side. Comparison strips span 12–24 arcmin on each side, twice the area in total.

At residual cut 2.5, eight stars in the central strip fit the candidate versus 9.5 expected from the flanks. Accepting either group's motion gives 15 versus 17.5. We find no clear bright connecting population across the [width and cut checks](results/corridor.csv). A faint or kinematically varying connection remains possible. No candidate radial velocities are available to settle the issue.

## Reproduction

The repository fetch and check commands include the [membership audit](../search/member_audit.py), VizieR checks and [neighbour tests](neighbours.py). The UCC member download adds about 97 MB. To regenerate the [derived source lists](../search/audit_sources.csv) from the original eight fields, run `python prepare.py`, `python newsky.py`, `python clscan.py` and `python member_audit.py --recover` in the search directory after fetching. The files preserve repeated detections to allow checks across scales. The contrast is the original candidate ranking statistic and has no global probability interpretation.
