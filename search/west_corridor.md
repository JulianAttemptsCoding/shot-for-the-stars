# Cassiopeia and HSC 1001

**The evidence is insufficient to tell whether these stars form a separate group.** The two Cassiopeia peaks lie at similar estimated distances. Farther west, [HSC 1001](https://ucc.ar/_clusters/hsc1001/) has similar parallax but a different median motion. There is a modest excess between them. Its strength depends on which stars and comparison areas we use.

![Map and conditional odds for stars between the western peak and HSC 1001](west_corridor.png)

## How far does the original structure extend?

We projected the 2.4° Gaia cone onto the axis joining the two original concentrations. [The directional comparison](west_directions.csv) counts stars in opposite 15° half-angle sectors and compares their motion distribution with the same sectors rotated around the field centre. For bright stars within 0.10 mas/yr and 0.08 mas of the reference motion and parallax, the contrast at 0.45°–1.05° is 2.21 times the median across orientations. At 1.05°–2.30° it falls to 1.00. Masking known cluster members and areas within 0.25° of UCC centres gives 2.10 and 0.99. The [outer density maxima](west_outer_peaks.csv) shift when the magnitude and motion cuts change. No clear extension follows the original axis across the field.

## Testing the line toward HSC 1001

The [western peak and HSC 1001](west_endpoints.csv) are 1.27° apart. We linked 26 of the 27 UCC HSC 1001 source identifiers to the bright Gaia DR4 field. Their median corrected parallax is 0.325 mas versus 0.336 mas for the western peak. Their median proper motions differ by about 0.18 mas/yr.

We queried a wider motion range around the midpoint, removed UCC members and the 42 shortlisted stars, and tested a linear transition in motion. The main strip has a half-width of 0.20°. We excluded 0.25° at both ends and compared the strip with two adjacent strips, each the same size as the main strip. Stars within 0.16 mas/yr of the predicted motion were compared with stars 0.18–0.30 mas/yr away.

| Selection | Inside | Both flanks | Adjusted odds ratio and approximate 95% interval |
|---|---:|---:|---:|
| Bright, motion only | 44 | 85 | 1.38 (0.91–2.10) |
| Bright, adding parallax | 37 | 60 | 1.89 (1.08–3.33) |
| Faint, motion only | 66 | 126 | 1.22 (0.81–1.84) |
| Faint, adding parallax | 33 | 42 | 1.95 (0.96–3.93) |

The [adjusted comparison](west_link_tests.csv) uses magnitude, parallax uncertainty, extinction and sky position, with errors grouped into 0.12° tiles. The parallax window is 0.34 ± 0.16 mas. Adding an extinction-corrected colour and gravity cut leaves broad intervals. Trimming 0.37° from each end retains a bright-star excess under the parallax cut, but the motion-only comparison remains inconclusive.

[Rotating the whole test](west_link_angles.csv) puts the main geometry among 26 of 360 orientations that match or exceed its score. Allowing all 18 tested combinations of motion path, width and tolerance at each orientation raises that number to 46. Orientations overlap and the endpoints were selected after studying the sky. These comparisons measure sensitivity to the chosen geometry.

## Why the velocities do not settle the question

The [spectroscopy audit](west_link_spectra.csv) uses a wider 0.28° half-width. Only one hot star in that selection has a measured velocity. TYC 3677-760-1 gives −72.78 ± 1.03 km/s in one usable LAMOST observation. Its projected position is 1.00° along the 1.27° line, just 0.27° from HSC 1001. It falls outside the more heavily trimmed strip. The five Gaia velocity measurements in the strip belong to lower-gravity stars and range from −60 to −3 km/s.

The only HSC 1001 member here with a Gaia velocity is LS I +57 8, classified as an eclipsing binary in SIMBAD. [Two LAMOST visits](west_link_quality.csv) give −28.34 and −85.39 km/s. Its Gaia value cannot stand in for the systemic velocity. The data lack a chain of precise velocities linking the original peaks to HSC 1001.

## Reproduce

After the [physical follow-up](west_physics.md), run these scripts in the search directory. The input scripts use Gaia TAP, SIMBAD TAP, VizieR APOGEE DR17 and LAMOST DR12. Large downloads stay in the local cache.

```sh
python west_axis.py
python west_outer.py
python west_link_input.py
python west_bridge.py
python west_link_test.py
python west_link_angles.py
python west_link_refs.py
python west_link_spectra.py
python west_link_plot.py
```

The next useful distinction is whether projection and Galactic rotation account for the motion difference at a common distance. Until the kinematic relationship and prior designations are resolved, this remains a research candidate without a proposed name.
