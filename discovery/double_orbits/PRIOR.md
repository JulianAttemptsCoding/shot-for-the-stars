# Which pairs still need a literature check?

**Two outer-pair leads remain after a first catalog pass.** Each Gaia source and orbital solution was already public. Our question is whether another catalog or paper had already connected the two sources and identified both inner orbits.

| Row in [screen](prior_screen.csv) | Periods in days | Separation | Reasons for caution |
|---|---:|---:|---|
| 12 · Gaia DR4 2019084161908732544 and 2019084161912601216 | 5.577 and 2.720 | 46.74″, about 28,260 au | A projected system this wide would be fragile. The uncertainty on the velocity difference is 0.97 km/s, much larger than its central value. |
| 28 · Gaia DR4 258295587972796672 and 258295592269399808 | 2.586 and 3.871 | 4.46″, about 1,122 au | The projected mass threshold is already 7.24 solar masses. Spectral blending, aliases and uncertain velocities could explain the apparent match. |

The [31-row screening table](prior_screen.csv) uses fixed zero-based row numbers. Of 29 nominal cases, 18 are in the [5 kpc catalog](https://zenodo.org/records/17957444) by two positions at epoch J2016.0 within 2″ in either order. Twenty have a precise [WDS](https://crf.usno.navy.mil/wds/) position within 10″ of either component at J2000.0. One has a [Multiple Star Catalog](https://www.ctio.noirlab.edu/~atokovin/stars/) component within 15″, using the 2026-06-19 snapshot. The three sets overlap. We used Gaia proper motions from J2017.5, ignoring changes in motion and perspective acceleration. The WDS standard reader parsed 157,527 precise coordinate records. Proximity is a conservative reason to investigate prior coverage, with no assertion that every hit is the same pair. HJ 4304, for example, is already listed with observations back to 1836.

For the five nominal pairs with no such match, we checked both positions against the [Washington supplement](https://www.astro.gsu.edu/wds/Supplement/wdss_summ.txt) covering 4,879,030 rows. We verified byte ranges and right ascension coverage. Rows 15, 18 and 20 have a prior record within 1.1″ of one endpoint and a separation consistent with the pair. Rows 12 and 28 have zero entries within 60″ of either endpoint. A recorded outer pair can still have unreported inner orbits. We have not established that all the other systems are known as quadruples.

[WDS](wds_matches.csv) · [Supplement](wdss_check.csv) · [Wide pairs](wide_matches.csv) · [Multiple stars](msc_matches.csv) · [Published 925-pair comparison](compared.csv)

Run `python prior_sources.py` and `python supplement_check.py` here with the project's original public catalog caches in `search/groups`. The script uses both Gaia source numbers and coordinate propagation across releases. Next tests include epoch velocities, alias fits, mass feasibility, independent stellar identifiers and a moving-group check for the very wide pair. No priority claim is warranted.
