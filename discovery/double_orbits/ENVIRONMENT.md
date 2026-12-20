# What the surrounding stars tell us

**Row 12 is in NGC 6793.** The [Unified Cluster Catalogue](https://zenodo.org/records/20705026) lists both stars as members, each with a score of 1.000. This is a catalog score, not a probability that the two stars orbit each other. The same catalog contains 439 members and 102 unordered member pairs as close on the sky as the proposed pair. Three such pairs agree at least as well in their catalog proper motions. The median published velocity of the 23 members with reported uncertainty under 3 km/s is −19.79 km/s. Both targets have refitted velocities near −19.1 km/s. The [cluster has been studied independently](https://arxiv.org/abs/2503.19015). A common cluster can explain the observed similarity. This weakens the case for a distinct gravitationally bound quadruple, though binary membership and cluster membership can coexist.

**Row 15 is the strongest lead for a more complex system.** Neither bright source appears in the membership list. Their roughly 41.2″ separation is already recorded by the Washington supplement. The two short-period orbits were both published in Gaia DR3, at 4.383803 and 6.583950 days. [Gaia DR4 resolved-pair processing](https://arxiv.org/abs/2612.05719) also associates the first with a different source, Gaia DR4 6185430931253573376, at 2.225″ or about 810 au in its common-distance linear model. This suggests a possible system of three stars and two stars. It does not establish a fifth star or a new quadruple.

The faint additional source has an individual parallax of 2.979 ± 0.061 mas compared with 2.759 ± 0.011 mas for the bright neighbor, a 3.54 standard-error discrepancy if errors are independent. The discrepancy also occurs in DR3. The releases overlap and cannot be counted as independent tests. Its DR4 RUWE of 1.94 raises concern about the single-source model. Its radial velocity is about 8.3 ± 4.2 km/s compared with 16.3 ± 0.3 km/s for the bright binary. A linear fit with a shared distance cannot independently verify that distance. The [model flags](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_resolved_pair.html) are not a test that every orbit in the hierarchy is bound. Obtain a velocity and mass consistency check before promoting this candidate.

**Row 28 has an optical neighbor.** Gaia already identifies 258295592268832384 as a projected neighbor of 258295592269399808. Its own parallax (about 0.45 mas) is very different from the two targets near 3.98 mas, and it is not one of the two binaries under investigation. It is a possible contaminant. No other object in the tighter local motion and distance window appears within one degree. The [mass problem](VELOCITIES.md) remains.

## Matched fields

We started with a one-degree cone around each midpoint, G under 20, parallax signal-to-noise above 5, within 0.6 mas of the mean parallax and 6 mas/year in each proper-motion component. The table counts *additional* sources within 0.1 mas and 1.5 km/s of the pair mean. This is a test of the environment. Membership in that window is not required for the two selected targets. The alternatives at 0.3 mas and 2.5 km/s are saved in the [full controls](neighborhoods/controls.csv).

| Row | Broad field | Tighter neighbors within 1° | Within 60″ of center | Mean per control circle |
|---|---:|---:|---:|---:|
| 12 | 2,198 | 277 | 4 | 0.283 |
| 15 | 40 | 0 | 0 | 0 |
| 28 | 16 | 0 | 0 | 0 |

Each field has 180 equal-area 60″ comparison circles with centers distributed uniformly in area 4–24 arcminutes from the targets. Circles can overlap and the cluster density varies with position. They do not furnish independent significance tests. The single loose neighbor in row 15 is the faint star discussed above. No companion can be excluded below the survey magnitude, sky resolution or quality cuts.

## Reproducibility

Run `fields.py`, `earlier.py` and `environment.py` from this directory after the initial [pair search](README.md). The public ESA [archive](https://gea.esac.esa.int/archive/) queries and results are together in [neighborhoods](neighborhoods/). The local UCC snapshot matches the published file digest. All eight selected IDs are unambiguous probable DR3 counterparts with unchanged source numbers. This is not guaranteed for other samples. The [cluster pair list](neighborhoods/cluster_pairs.csv), [membership matches](neighborhoods/membership.csv), [earlier orbits](neighborhoods/old_orbits.csv) and [additional resolved links](neighborhoods/nss_resolved_pair.csv) are saved. No names or priority are claimed.
