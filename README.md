# Shot for the Stars

Exploratory research record • 15 December 2026

A search for previously unreported stellar groups using public astrometry, photometry and spectra. The candidates are provisional. This AI-assisted work needs independent scientific review.

| Field | Assessment | Evidence |
|---|---|---|
| [Cassiopeia](cassiopeia/README.md) | Strong bright-star concentration. Identity and priority remain open. | [18 candidate stars](cassiopeia/results/stars.csv) · [Diagnostics](cassiopeia/results/cassiopeia.png) |
| [Auriga](auriga/README.md) | Promising concentration of 16 stars. Priority unresolved, especially against GaiaDR4_OC_6. | [Local verification](auriga/METHODS.md) · [Search controls](search/README.md) |
| [Orion](orion/Orion.md) | Lower priority. All ten were already listed within Ori–Per. | Run `python fetch.py` then `python replicate.py` inside `orion` for the local test. |

## Six new double stars, ready to submit

[Julian's six new double stars](doubles/README.md) are wide companions to Gaia DR4 spectroscopic binaries, and probably triple stars. The [manuscript](doubles/JDSO_manuscript.docx) is formatted for the refereed *Journal of Double Star Observations*. Once it is published, the Washington Double Star Catalog can list the pairs under a discoverer code in Julian's name. Under IAU rules, this is the realistic route for archival discoveries.

## Eclipse timing

[Julian found that the eclipses of TIC 454543162 are drifting](eclipses/third-body/README.md). A curve fitted to TESS eclipse times from 2019 to 2023 predicted that 2017 eclipses would arrive 13.2 minutes late; independent Gaia photometry measures 13.0 ± 1.2 minutes. The likely cause is an unseen third star, and the two leading models disagree by about 40 minutes for eclipses in 2027.

[Julian measured 17 eclipses in TIC 170081245](eclipses/alias48/README.md). The binary completes 48 orbits during one cycle of the Gaia DR4 eclipse model. Independent NEOWISE infrared observations support the TESS timing.

## Quick start

Use Python 3.12 and the packages in [requirements.txt](requirements.txt). From the repository root run `python fetch.py` to download the public inputs, then `python check.py`. The latter command reruns the Cassiopeia and Auriga checks and the saved survey summary without network access. The optional larger search is documented separately. CSV source IDs must be handled as strings or 64-bit integers.

Raw archives and derived tables retain the original projects’ attribution requirements. This repository makes no claim of formal submission, scientific priority or ownership.

[Earlier work on eclipses and stellar companions](eclipses/README.md)

See the [six-field extension](search/west.md) for two additional candidate stellar groups, independent photometry and limits on their interpretation.

The [wider Cassiopeia study](search/west_followup.md) tests whether the excess survives after removing both centres and repeating the search on shuffled skies.

The [physical follow-up](search/west_physics.md) tests a common distance without preselecting stars by parallax and examines the colours and velocities of a 42-star shortlist.

The [time-series and spatial tests](search/west_independent.md) recover a previously recorded stellar period and examine whether the wider structure separates into two groups.

The [HSC 1001 comparison](search/west_corridor.md) tests whether the Cassiopeia population connects to a known cluster.

[Julian’s kinematic analysis](search/west_hsc_shear.md) finds a 3.02 km/s difference between the western peak and HSC 1001 at an assumed common distance of 3 kpc, even after allowing for Galactic rotation.

[Discovery priority audit](search/priority.md) finds a local bright-star excess in western Cassiopeia. None of the 22 candidates appears in the 109 associations catalogued by Ward et al. (2020). Their physical relationship and broader discovery priority remain open.
