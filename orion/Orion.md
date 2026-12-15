# Is there a distinct group near HD 35549?

**A lead for investigation only · 15 December 2026**  
The ten stars have unusually similar motions in a small area of Orion. Every one already appeared in [Kerr et al. 2023, Table 1](https://doi.org/10.3847/1538-4357/ace5b3) as a possible member of the large Ori–Per complex. The open question is whether the ten form a distinct subgroup. There is insufficient evidence to claim a discovery or propose a name.

## What survived testing

In 334,931 Gaia DR4 records between 200 and 400 parsecs, a search for stars moving together recovered six around right ascension 81.06°, declination −9.42°, about 336 pc away. Two are the components of HD 35549, so the six represent at most five independent systems. Five of six catalog line-of-sight velocities fall within 2.5 km/s of 18 km/s. HD 35549 A differs by nearly 7 km/s. The six bright stars set the position and motion used for a second search.

The deeper field contained four more matches fainter than the initial magnitude cut. In 1,500 nearby comparison circles using the same space velocity, an average of 0.51 faint stars matched. Two circles had four or more. **That count is descriptive.** The circles overlap, the cut sizes were explored after selection, and many possible groups were screened. It does not give a discovery probability.

![Sky position and colour versus absolute magnitude](Orion.png)

The dashed circle marks 7 projected parsecs. Grey points meet the motion and depth cuts farther out. The close pair overlaps in the sky plot. The colour plot uses inverse parallax distances without correcting for dust.

| Check | Finding |
|---|---|
| Smaller aperture | Two faint matches within 5 pc. 89 of 1,500 comparison circles also had two or more. |
| Tighter motion cut | At 0.8 km/s instead of 1.25, two faint matches remain inside 7 pc. 41 circles do as well. |
| Earlier Gaia processing | All ten pass the transverse velocity cut in DR3, eight pass the depth cut too. The releases share measurements. |
| Age | Three faint stars were in the founding sample of Ori–Per. Two bright solar-colour stars have low photometric youth scores. A common age remains unproven. |
| Radial velocities | No measurements for the four fainter stars in this extract. Source 3014289794447612544 changed from −15.0 ± 4.9 to +16.0 ± 2.7 km/s between releases. Treat its velocity as uncertain. |
| Previous groups | Six of ten match IDs in [SPYGLASS I](https://doi.org/10.3847/1538-4357/ac0251). The outermost star is already listed under CWNU 1022 in [He et al.](https://doi.org/10.3847/1538-4365/ac7c17). No direct ID match in [Qin et al.](https://doi.org/10.3847/1538-4365/acadd6). No [Kounkel & Covey](https://doi.org/10.3847/1538-3881/ab339a) match within 1.5 arcseconds. Source identifiers can change. |

## A wider check

After collapsing likely close pairs, only one of the six bright stars had four other independent-looking neighbours within 5 projected pc, 12 pc in depth and 0.85 km/s in transverse motion. Across all ten search regions 3,210 stars reached this threshold. Moving each retained system by 10 pc in a random sky direction while holding velocities fixed still gave an average of 2,140 qualifying stars in 30 trials. Such small concentrations are common in these regions. Counts refer to overlapping neighbourhoods, not distinct groups. This comparison includes known clusters and is a sensitivity test, not a calibrated false-positive rate.

## What would support a name

Treat this as a search for substructure in Ori–Per. First establish that the concentration survives a survey-wide control and separation from nearby associations, and that independent velocities and ages support it. Check detailed regional membership lists and later papers before making a priority claim. If a distinct group remains, a researcher who materially validates and writes up the result could propose a catalogue designation in a paper. [IAU designation guidance](https://cdsarc.cds.unistra.fr/ftp/catx/iau/how.pdf) describes the process. Historical surname-based cluster names are precedents. Community adoption is uncertain. No identity was used or name reserved.

## Reproduce the local test

In this directory run `python fetch.py` and then `python replicate.py`  with Python, NumPy, pandas, SciPy and Matplotlib. It regenerates the figure, candidates.csv and controls.csv. Read Gaia source IDs as text or 64-bit integers. The package starts with the six selected stars. It reproduces the local test, excluding the exploratory survey-wide selection. Run `python south.py` and then `python fieldnull.py` for the optional survey check. These download several hundred thousand Gaia records. It holds the original sky directions fixed in the velocity projections while perturbing positions.

The input is the [ESA Gaia Archive](https://gea.esac.esa.int/archive/) cone query in groups/hd35549.txt. Its 22,006 rows include the six bright targets. The DR3 comparison query and Kerr table extract are included. The working velocity takes the componentwise median of the six transverse velocities plus a common radial component of 18 km/s. The script projects this fixed vector separately onto each star’s tangent plane. Require RUWE below 1.5, parallax uncertainty below 0.13 mas, distance within 15 pc of the centre distance, transverse residual below 1.25 km/s and projected radius below 7 pc. The grid uses 1 pc spacing between 12 and 25 pc offsets. All three motion cuts and both radii appear in controls.csv. No parallax zero-point model or extinction correction was applied.

This analysis uses observations from the European Space Agency mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC). [Gaia credits](https://www.cosmos.esa.int/web/gaia-users/credits). Prior-work screening used the [Unified Cluster Catalogue](https://ucc.ar/database/) and SIMBAD at CDS, Strasbourg.

