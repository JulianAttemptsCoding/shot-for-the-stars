# Can Galactic rotation explain the motion gap in Cassiopeia?

**Julian · AI-assisted research note · 15 December 2026 · Draft for review**

At a shared distance of 3 kiloparsecs, the western Cassiopeia peak and [HSC 1001](https://ucc.ar/_clusters/hsc1001/) differ by **3.02 km/s in one component of motion** after accounting for Galactic rotation. No choice of radial velocities can remove that component at the adopted positions and distances. The two groups could still belong to a larger association with internal motion.

![Pairwise residuals with bootstrap intervals and the effect of changing the distance to HSC 1001](west_velocity.png)

## What the sky geometry lets us measure

The [spectroscopy audit](west_corridor.md) found only one HSC 1001 star with a Gaia radial velocity, an eclipsing binary. We can still compare velocities along the direction perpendicular to both sightlines. A radial velocity at either endpoint projects to exactly zero along that direction.

For each ordered pair A → B, take the unit normal **n** along the cross product of the sightlines A × B. Convert Gaia proper motions to vectors in the local east and north directions, using pmra with its cosine factor already included. Multiply by 4.74047 times distance in kpc to convert mas/yr to km/s. Project B minus A onto **n**, then subtract the same projection of the difference in circular velocities. The Sun's velocity cancels. Each pair has its own normal, so the signed values cannot be added.

We assume a flat circular speed of 236 km/s and a solar Galactocentric radius of 8.15 kpc, using the local scales of [Reid et al. (2019)](https://arxiv.org/abs/1910.03357). This simple model excludes streaming and other noncircular motions.

## Results in km/s

| Pair | Measured at 3 kpc | Circular prediction | Residual at 3 kpc (central 95%) | Residual using separate parallaxes (central 95%) |
|---|---:|---:|---:|---:|
| West → HSC 1001 | −2.89 | +0.13 | −3.02 (−3.64 to −2.61) | −2.67 (−3.92 to −1.81) |
| East → HSC 1001 | −4.15 | +0.32 | −4.47 (−4.79 to −3.60) | −3.86 (−4.58 to −2.81) |
| East → West | −1.02 | +0.17 | −1.19 (−1.66 to −0.20) | −0.97 (−1.62 to +0.22) |

The [62 stars](west_motion_stars.csv) reproduce the [previous centroids](west_endpoints.csv) from 14 eastern, 22 western and 26 catalogue stars. We resampled whole stars with replacement within each list 20,000 times, recomputing coordinate medians and projection axes. The separate-distance calculation inverts each resampled median corrected parallax. This is a sensitivity check. The [earlier mixture analysis](west_physics.md) supports a shared distance for the two peaks. Neither approach establishes the distance of HSC 1001.

## How easily can the western result change?

* At 3 kpc, dropping each star in turn gives −3.05 to −2.99 km/s. Projecting individual proper motions before taking medians gives −2.94 km/s. Nine combinations of circular speed (210, 236, 260 km/s) and solar radius (7.8, 8.15, 8.5 kpc) give −3.04 to −3.00 km/s.
* Moving the two median parallaxes independently by up to ±0.020 mas in 0.001 mas steps gives −4.12 to −1.22 km/s. Holding West at 3 kpc, the component crosses zero at **3.85 kpc** for HSC 1001. This would be about 850 pc of line-of-sight separation. A zero in this component alone would still leave two velocity components unconstrained.
* Adding independent Gaussian shifts to each region per bootstrap draw (0.020 mas/yr per motion axis and 0.020 mas in parallax, one standard deviation) widens the central 95% range to −3.99 to −2.10 km/s at 3 kpc and **−5.32 to −0.33 km/s** with separate distances. These hypothetical shifts illustrate sensitivity. They do not measure Gaia calibration errors.

The main limitation is membership. The western sample was selected partly by motion and HSC 1001 uses a different catalogue selection. Resampling fixed lists cannot correct that mismatch, field contamination or the earlier search across many fields. The intervals describe the selected samples. An independent membership selection across both regions would test whether the difference belongs to the stellar populations. This analysis establishes neither a new cluster nor discovery priority.

## Reproduce offline

From `search/` with the repository dependencies installed, run

```sh
python -m unittest test_west_motion
python west_motion.py
python west_velocity_checks.py
```

The scripts regenerate the [measurements](west_hsc_shear.csv), print the sensitivity checks and draw the figure. To rebuild the input table after the [corridor workflow](west_corridor.md), run `python -c "from west_motion import extract; extract()"` first. Data credit goes to ESA Gaia / DPAC and the [Unified Cluster Catalogue](https://ucc.ar/_clusters/hsc1001/). Source identifiers require 64-bit integers or strings.
