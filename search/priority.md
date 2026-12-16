# Cassiopeia 91779 — a candidate stellar group with unresolved priority

Julian · AI-assisted research note · 15 December 2026 · Draft for review

**The bright stars form a local concentration with similar motions. The evidence does not yet establish a separate stellar group or first discovery.** The candidate lies at ICRS 19.88206°, +57.48940°. The number 91779 identifies a search seed. The [22 stars](priority_members.csv) are candidates, and some could be unrelated field stars.

The [cross-release identification table](priority_crosswalk.csv) lists all 22 candidates with DR4 positions in degrees, G magnitudes, proper motions in mas/yr, corrected parallaxes and errors in mas, probable DR3 counterparts and positional DR2 matches. Import all source identifiers as text to avoid spreadsheet rounding. The [full neighbourhood links](priority_members.csv) preserve two alternative DR3 matches.

## Did anyone report it first?

**None of the 22 candidates appears in any of the 109 associations published by Ward, Kruijssen & Rix (2020).** The [original VizieR membership catalogue](https://doi.org/10.26093/cds/vizier.74950663) contains the individual Gaia DR2 identifiers in the table named `allstars`. This resolves the earlier uncertainty about list overlap. A shared physical origin with the wider population remains possible.

![Sky positions of all 312 Ward association 2 members and 22 candidates](priority_ward.png)

### Direct membership check

* The [original association 2 query](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FMNRAS%2F495%2F663%2Fallstars&Assoc=2&-out.max=1000) returned 312 distinct IDs. They agree exactly with the association 2 subset of the full download. The [312-star table](priority_ward2.csv) includes Gaia DR2 positions, motions, parallaxes and G magnitudes.
* All 109 raw group counts agree with VizieR Table A1. The full list has 1,775,465 rows and 1,766,983 distinct DR2 IDs. Some stars occur in multiple groups. Association 79 has 20 repeated rows within the group. These do not change the result.
* All [22 positional counterparts](priority_ward.csv) in DR2 are within 0.004 arcsec and 0.023 mag of the DR4 entries. The [Gaia DR3 to DR2 neighbourhood check](priority_ward_links.csv) confirmed all 22 primary identifications. Including alternate DR3 neighbours gave 28 paths to 24 distinct DR2 IDs. None appears anywhere in the Ward list.
* The [closest candidate–member pair](priority_ward_matches.csv) is 7.18 arcmin apart using DR2 coordinates on both sides. The nearest Ward member to the search centre is 13.94 arcmin away, outside the 8 arcmin aperture. Plots use small-angle offsets. The reported distances use spherical separations.

[Ward et al., section 2 and Table A1](https://arxiv.org/pdf/1910.06974#page=21) place association 2 about 1.10° north of the peak at a mean distance of 3,145 pc. Fourteen candidates have [DR2 distance intervals](priority_ward.csv) spanning that distance. The authors used neighbours of OB stars and velocity cuts. A population missed by that selection could still be physically related. The direct comparison settles only whether these specific stars were listed.

| Check | Outcome |
|---|---|
| [Unified Cluster Catalogue, 15 June 2026](https://zenodo.org/records/20705026) | No match among 1,094,716 membership rows for the 22 DR4 IDs or 24 possible DR3 links, including 22 probable matches. Nearest listed member is 63.65 arcsec away. |
| [Ten VizieR membership tables](priority_vizier.csv) | Eight supplied field rows. None of the 22 stars matched within 5 arcsec. The closest entry is 33.17 arcsec away. Some catalogues share source material. |
| [Centres within 2°](priority_neighbors.csv) | 20 entries in the local UCC centre table and 13 in a SIMBAD object-type query. CWNU 3279 and HSC 1021 are nearest at 0.38° and 0.43°. Both differ by about 0.97 mas/yr in proper motion. HSC 1001 is the closest motion match with available data. See the [velocity comparison](west_hsc_shear.md). |
| [Gaia DR4 cluster paper, section 2.1](https://arxiv.org/pdf/2612.03738#page=4) | Its new-cluster search covered Galactic longitudes 140°–240°. This peak is near 126.7°, outside that search. The paper also revisited known clusters. I could not cross-check its complete updated membership files. |

The [earlier catalogue checks](west_independent.md) complement this audit. Catalogue omissions, new work since the UCC snapshot, broad associations without public member lists and alternative designations limit any priority claim. The two nearby UCC entries may also trace overlapping populations.

The [earlier distance-based upper bound](priority_overlap.csv) is retained for reproducibility. The individual identifiers supersede it.

## Does it behave like a cluster?

We repeated the same colour-independent count at the peak and two nearby catalogue positions using fresh Gaia cones. The table compares stars inside 8 arcmin with the count expected from the surrounding 8–24 arcmin ring, which covers eight times the area.

| Gaia DR4 field | Bright observed | Bright expected | Faint observed | Faint expected |
|---|---:|---:|---:|---:|
| Western peak | 21 | 6.75 | 12 | 10.75 |
| HSC 1001 | 26 | 9.00 | 14 | 13.50 |
| HSC 1021 | 23 | 4.63 | 8 | 6.25 |

About 14 bright stars above the local background is a statistical excess. It cannot identify which stars belong. All 21 bright detections came from the original shortlist. Gaia DR3 gives 14 versus 7.38 expected, again all previously selected. The releases share measurements. The faint sample does not independently recover the peak, but the same test is also weak for the two comparison objects.

The [fixed comparisons](priority_controls.csv) use 12 ≤ G < 18.5 and 18.5 ≤ G < 20.5 (DR3 stops at 19), RUWE below 1.4 and motion within 0.16 mas/yr of the [field reference values](priority_inputs.py). We require parallax within the quadrature sum of 0.06 mas and twice the formal error around each reference. We subtract the tentative DR4 bias or add 0.02 mas for an approximate DR3 sensitivity check. The western motion reference is (−1.15, −1.09) mas/yr and parallax is 0.34 mas. Comparing the centre and ring against stars 0.30–0.55 mas/yr from that motion gives bright-star odds of 2.47 (one-sided Fisher p = 0.0042). The table includes all nine aperture and tolerance choices per sample.

## Letting the motion vary

The [local scan](priority_scan.csv) tries 3,474 combinations at the western position. It varies sky radius (6, 8, 10 arcmin), motion radius (0.10, 0.16, 0.25 mas/yr) and motion centre on a 0.05 mas/yr grid within the query. It ranks counts by the upper hypergeometric tail given the population inside 24 arcmin. Each shuffle repeats the entire scan, permuting sky radii within one-magnitude bins.

The strongest bright peak lies at (−1.20, −1.15) mas/yr, 0.078 mas/yr from the prediction. It has 17 stars versus 5.42 expected under uniform assignment of the observed motions to the observed radii. **15 of 4,999 shuffles** matched or exceeded that score. Also matching BP−RP in thirds of a magnitude and parallax error in factors of two gives 12 of 4,999. The faint peak is far from the prediction and 2,942 of 4,999 shuffles match or beat it.

These are local tests. The sky centre, parallax and broad motion range were chosen from earlier work. The permutations cannot correct the [original search across fields](west_followup.md), spatially varying extinction or a structured background. The fractions are not probabilities of discovery.

## Do the stars share an iron abundance?

The [22 Gaia XP iron estimates](priority_iron.csv) show no unusually tight grouping. Their median absolute deviation is 0.147 dex. Typical [matched samples](priority_iron_test.csv) give 0.143–0.149 dex. Between 47% and 55% of the comparison samples are at least as tight. Restricting the comparison to temperatures below 7,000 K leaves 18 candidates and 32%–41% of comparison samples as tight.

We selected 1,694 comparison stars between 10 and 36 arcmin from the peak within the western motion query, with G below 18.5 and corrected parallax within 0.18 mas of 0.34 mas. We drew 10,000 sets per configuration without replacement within sets. Each candidate drew from its 25 or 50 nearest neighbours in scaled Euclidean distance, in random target order. Both methods used G and parallax with scales of 0.5 mag and 0.06 mas. One added BP−RP at 0.12 mag, the other effective temperature and log surface gravity at 400 K and 0.2 dex. These [Gaia GSP-Phot estimates](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu8par/sec_cu8par_validation/ssec_cu8par_qa_apxp.html) depend on stellar models and noisy low-resolution data. They share inputs with the selection. A real group could have a small intrinsic spread obscured by measurement errors.

## Can existing spectra settle the question?

The [Gaia DR4 flags](priority_rvs_flags.csv) give a misleading first impression. Although 21 stars have the epoch velocity flag, all 21 have epoch spectrum code 1. [ESA documents a known issue with the velocity flag](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_flags.html) and says the pipeline computed no epoch velocities for code 1. The remaining star has no epoch spectrum. All 22 lack a median radial velocity. Of the 16 mean spectra, seven are extremely weak and nine are weak. [Gaia generally shifts mean spectra to the stellar rest frame](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_mean_spectrum.html), so reading their line positions as observed velocities would be unreliable.

The [additional sky matches](priority_archives.csv) cover four [SDSS DR20](https://skyserver.sdss.org/dr20/) tables and the [DESI DR1 Milky Way Survey table](https://datalab.noirlab.edu/data/desi). No entry falls within 5 arcsec of a candidate. The nearest BOSS target is 9.16 arcsec away. The DESI query returned no stars in this rectangle. These are coverage limits, not evidence against membership.

## What would resolve this?

[None of the 22](priority_spectra.csv) have a reported Gaia radial velocity in the shortlist or a match within 5 arcsec in the cached LAMOST and APOGEE data. [Six spectroscopy targets](priority_targets.csv) are the brightest candidates within 0.10 mas/yr and 0.05 mas of the reference, with RUWE below 1.2. Repeated velocities would help identify binaries and test for a shared velocity against nearby field stars. The Ward membership comparison is complete. Wider discovery priority remains open. Even a shared velocity would not establish gravitational binding or naming rights.

## Reproduce

From the search directory, first complete the [six-field](west.md) and [independent follow-up](west_independent.md) workflows with the UCC inputs. Then run

~~~sh
python priority_inputs.py
python priority_check.py
python priority_scan.py
python priority_spectra.py
python priority_ward.py
python priority_bound.py
python priority_archives.py
python priority_chem.py
python priority_crosswalk.py
python ward_members.py
python ward_plot.py
python -m unittest test_priority test_priority_followup test_west_motion test_ward_members
~~~

The input, Ward, archive and chemistry scripts fetch missing inputs from ESA Gaia, CDS VizieR, SIMBAD, SDSS and NOIRLab. The full Ward catalogue download is about 43 MB. Other inputs use the existing local caches. The earlier ten-table VizieR check uses the original 49 arcmin cones with validated row counts. The new narrow queries encountered mirror errors and were excluded. Unit tests read the saved results offline. Keep source identifiers as 64-bit integers or strings.

Data credit goes to ESA Gaia / DPAC, CDS SIMBAD and VizieR, UCC, Bailer-Jones et al., LAMOST, SDSS/APOGEE/BOSS, DESI, NSF NOIRLab Astro Data Lab and the cited catalogue authors.
