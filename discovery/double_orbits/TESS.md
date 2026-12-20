# Two spatially distinct signals near the orbital periods

**The independent TESS images support variability at both positions in pair 15.** The two stars are almost two TESS pixels apart. In sectors 37 and 64, fits at 4.384 and 6.584 days put the strongest in-phase pixel within 0.20 pixel of the corresponding Gaia position in each case, over two pixels from the other component. The signals are consistent with activity on two stars. They do not establish eclipses, gravitational binding or discovery priority.

[Pixel amplitude maps](tess-positions.png) · [All sector fits](tess/signals.csv) · [Free period search](tess/period_free.csv)

| TESS sector | A, distance of peak from A in pixels | B, distance of peak from B in pixels | Free period estimates in days, A and B |
|---|---:|---:|---|
| 10 | 0.44 | 4.65 | 4.56 and 4.21 |
| 37 | 0.20 | 0.18 | 4.52 and 6.72 |
| 64 | 0.12 | 0.14 | 4.19 and 6.36 |
| 101 | 0.53 | 4.72 | 4.42 and 7.35 |

A localizes in all four sectors. B fails the spatial test in two. In sector 64, the second harmonic of B peaks near A, so it is specifically excluded as corroboration. Positions of maxima are distances from predicted positions, not precision measurements of the photocenters. Blending and pointing effects remain possible, especially for the faint extra star just 2.2 arcseconds from A.

We used [NASA TESS full-frame images](https://heasarc.gsfc.nasa.gov/docs/tess/data-products.html) via [MAST TESSCut](https://mast.stsci.edu/tesscut/) for 22 public sector cutouts spanning five fields. The 11-by-11 pixel stamps were quality filtered and binned to half hours. The fit uses a quadratic trend on each sector half, the first three components of sky-pixel variability, and simultaneous sine and cosine terms at each reported frequency and twice that frequency. A local aperture supplies the phase for the peak search. As a sensitivity test we changed the signs of residual blocks 4,095 times with 0.5, 1 and 2 day blocks. These are conditional diagnostics with many correlated trials. They do not model evolving spots. A second search used spatially separated profiles and no period prior. Its peaks drift, as shown above.

A periodic box search covering three Gaia period errors either side of the nominal values does not establish fixed eclipse timing. Against 2,047 independent phase shifts of whole sectors, the add-one fractions are **0.800 for A and 0.116 for B**. These tests preserve the shape of each sector light curve. They do not exclude shallow eclipses or establish that either brightness period is exactly orbital. See the [A](tess/coherence_15_1.csv) and [B](tess/coherence_15_2.csv) control results.

Replay with `photometry_data.py`, `request_cutouts.py`, `tess_check.py`, `clock_test.py`, `clock_test.py --long`, then `show_tess.py`. The raw archives are cached locally. No external submission has been made.
