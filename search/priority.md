# Cassiopeia 91779 — a candidate stellar group with unresolved priority

Julian · AI-assisted research note · 15 December 2026 · Draft for review

**The bright stars form a local concentration with similar motions. The evidence does not yet establish a separate stellar group or first discovery.** The candidate lies at ICRS 19.88206°, +57.48940°. The number 91779 identifies a search seed. The [22 stars](priority_members.csv) are candidates, and some could be unrelated field stars.

## Did anyone report it first?

The closest unresolved lead is a wider population. [Ward, Kruijssen & Rix (2020), section 2 and Table A1, association 2](https://arxiv.org/pdf/1910.06974#page=21) report 312 stars, including nine OB stars, at approximately 3,145 pc. The [SIMBAD centre](https://simbad.idia.ac.za/simbad/sim-id?Ident=%5BWKR2020%5D%202) is 1.10° north of this peak. At their distance the candidates lie 54–66 pc in projection from the published centre. The authors report sky-plane dispersions of 38 and 23 pc. These describe spread, not a membership boundary.

All 22 have [Gaia DR2 counterparts and historical distance estimates](priority_ward.csv). Each positional match is closer than 0.004 arcsec and agrees within 0.023 mag in G. Fourteen of the [Bailer-Jones et al. estimates](https://arxiv.org/abs/1804.10121) have intervals spanning 3,145 pc. Only three point estimates fall within 75 pc of it, the reported line-of-sight dispersion. The estimates are broad. Neither count reproduces the paper's neighbour and velocity selection. Its appendix gives aggregate properties. I could not verify individual membership or find a separate identification of this peak there.

| Check | Outcome |
|---|---|
| [Unified Cluster Catalogue, 15 June 2026](https://zenodo.org/records/20705026) | No match among 1,094,716 membership rows for the 22 DR4 IDs or 24 possible DR3 links, including 22 probable matches. Nearest listed member is 63.65 arcsec away. |
| [Ten VizieR membership tables](priority_vizier.csv) | Eight supplied field rows. None of the 22 stars matched within 5 arcsec. The closest entry is 33.17 arcsec away. Some catalogues share source material. |
| [Centres within 2°](priority_neighbors.csv) | 20 entries in the local UCC centre table and 13 in a SIMBAD object-type query. CWNU 3279 and HSC 1021 are nearest at 0.38° and 0.43°. Both differ by about 0.97 mas/yr in proper motion. HSC 1001 is the closest motion match with available data. See the [velocity comparison](west_hsc_shear.md). |
| [Gaia DR4 cluster paper, section 2.1](https://arxiv.org/pdf/2612.03738#page=4) | Its new-cluster search covered Galactic longitudes 140°–240°. This peak is near 126.7°, outside that search. The paper also revisited known clusters. I could not cross-check its complete updated membership files. |

The [earlier catalogue checks](west_independent.md) complement this audit. Catalogue omissions, new work since the UCC snapshot, broad associations without public member lists and alternative designations limit any priority claim. The two nearby UCC entries may also trace overlapping populations.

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

## What would resolve this?

[None of the 22](priority_spectra.csv) have a reported Gaia radial velocity in the shortlist or a match within 5 arcsec in the cached LAMOST and APOGEE data. [Six spectroscopy targets](priority_targets.csv) are the brightest candidates within 0.10 mas/yr and 0.05 mas of the reference, with RUWE below 1.2. Repeated velocities would help identify binaries and test for a shared velocity against nearby field stars. A direct comparison with the original association 2 membership list would address prior identification. Even a shared velocity would not establish gravitational binding or naming rights.

## Reproduce

From the search directory, first complete the [six-field](west.md) and [independent follow-up](west_independent.md) workflows with the UCC inputs. Then run

~~~sh
python priority_inputs.py
python priority_check.py
python priority_scan.py
python priority_spectra.py
python priority_ward.py
python -m unittest test_priority test_west_motion
~~~

The first and fifth scripts fetch missing inputs from ESA Gaia and SIMBAD. Other inputs use the existing local caches. The VizieR check uses the original 49 arcmin cones with validated row counts. The new narrow queries encountered mirror errors and were excluded. Unit tests read the saved results offline. Keep source identifiers as 64-bit integers or strings.

Data credit goes to ESA Gaia / DPAC, CDS SIMBAD and VizieR, UCC, Bailer-Jones et al., LAMOST, SDSS/APOGEE and the cited catalogue authors.
