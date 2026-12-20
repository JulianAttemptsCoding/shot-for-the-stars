# The eclipse clock and velocities of TIC 454543162

**Local research note for Julian · 19 December 2026 UTC · AI-assisted, unpublished**

TYC 9233-479-1 · 2MASS J11274789−7211269 · Gaia DR4 5228121577547916800  
ICRS 171.9493514°, −72.1907623° · inner binary period about 2.4867 days

![Comparison of historical eclipse times and the separate velocity test](eclipse-test.png)

## Finding

The times of the primary eclipses depart from a constant-period prediction. The strongest new evidence here comes from two tests of the same 6.1-year circular light-travel delay fitted to space-based eclipse times.

* **Older photometry supports the predicted times.** Two ASAS-3 fields from 2000–2009 both show a dip. With the original clocks held fixed, the best-fit central depth is 0.083 mag at the circular prediction, 0.052 at the linear reference and zero at the quadratic prediction when depth is constrained to be nonnegative. The smooth-change and circular predictions differ by 81–298 minutes over these observations.
* **The velocities challenge that proposed orbit.** Differentiating the circular delay predicts a 2.55 km/s velocity semi-amplitude for the binary's center of mass. Adding this fixed prediction to a freely refitted short Kepler orbit worsens the fit from χ² 24.75 to 33.36 on all 27 valid Gaia visits and from 12.15 to 17.11 on the 20 stricter visits. The mismatch remains if the small time shift in the inner orbit is omitted.

The historical measurements test a clock outside the interval used to fit it. They cannot uniquely identify its cause. A change in the inner orbital period can reproduce much of the old signal. Longer outer orbits can also give smaller velocity residuals. A tertiary object remains unconfirmed. The system was already known to Gaia as a spectroscopic binary. Priority for the eclipse analysis is unresolved.

## Reproduce offline

Extract the ZIP. Use Python 3.10+ with NumPy, SciPy, pandas, Astropy and Matplotlib installed. From the extracted folder run `python replay.py` with assertions enabled. It checks file hashes, recomputes the measurements in a temporary directory and compares key results against the enclosed tables. It does not need credentials or a network connection. To retain new outputs, run `python asas.py`, `python recheck.py`, `python velocity.py`, `python velocity_map.py` and `python plot.py` in that order in a working copy. The plot uses the reviewed results or regenerated tables. Preserve the original ZIP.

This reproduction starts from raw ASAS records, Gaia epoch velocities, 63 TESS primary timings, an empirical TESS eclipse profile, and two usable Gaia photometric offsets. It does not include the TESS image cubes or the earlier reduction of Gaia G photometry. The original project's eclipses/third-body directory documents those steps. File hashes detect changes to this copy. They do not establish a public priority date.

## How to check the numbers

1. **Space-based fit.** `model.py` uses TESS sectors 11, 12, 37, 38, 64 and 65. The linear reference in BJD TDB minus 2457000 is 1599.228596533 + 2.486734591567 × cycle. The quadratic and circular fits also use the Gaia 2017 and 2019 offsets. The 2015 bound was excluded. The circular model scans 300–40,000 days. Original timing-only minimum near 2,227 days.
2. **Historical test.** In `asas.py`, the 2,570 downloaded rows include duplicated fields and slightly different source names. Matching within 8 arcseconds and retaining one copy per field and exposure gives 1,284 distinct records. After field-size, grade, magnitude and shared secondary-eclipse exclusions, 783 remain. Aperture columns are read by name. HJD is treated as UTC, converted to barycentric TDB with the Sun's barycentric projection. Shifting times by ±2 minutes does not change the ordering. The template has one depth scale and a separate offset per field. In `results/scores.csv` the negative quadratic depth is the unconstrained diagnostic. It contributes no physical eclipse gain.
3. **Stress tests.** The figure bins primary residuals by 30 minutes with per-field medians measured outside all three windows. The ±30-minute core differs from a single bin. Median dimming near the circular prediction is 0.093 and 0.083 mag in the two fields. An independent cosine profile weights each integer HJD day equally. The fixed circular prediction beats both fixed alternatives in 4,096 of 4,096 paired day resamples. This is a stability check on correlated data, not a false-alarm probability. The late half is weaker. The large ASAS pixels, third light and a changing eclipse shape can affect the depth.
4. **Refitted clocks.** `results/best.csv` compares models under three different error assumptions. The score combines the space timing χ² and the reduction in ASAS residual cost over no eclipse. Compare only within a scenario. A discontinuity in period, a delayed onset of gradual change and a circular delay can each recover the historical eclipse. Even a revised quadratic can recover the dip with larger seasonal error allowances. The scans use sampled settings and local minimizations and do not correct for multiple comparisons or different parameter counts.
5. **Velocity check.** For delay τ, the additional line-of-sight velocity is c dτ/dt. Fit the 2.49-day orbit at the emission time t − τ. `results/velocity_test.csv` gives the auxiliary harmonic fits. Scale 1 is the prediction and 0 removes it. The unconstrained original scale is −0.084, with a nominal unit-χ² profile range of −0.434 to 0.271. `velocity_map.py` independently solves Kepler's equation. The combined diagnostic re-ranks the timing curves with velocities evaluated at the timing-fit parameters. Sampled minima near 3,240–3,750 days vary with assumptions. These numbers are neither a measured outer period nor a confidence interval. The spectroscopy shares Gaia observing times and potential systematics with the photometry.

## Data sources and credit

* The [All Sky Automated Survey](https://www.astrouw.edu.pl/asas/?page=aasc), ASAS-3 V-band photometry, provides [112748-7211.4](https://www.astrouw.edu.pl/cgi-asas/asas_cgi_get_data?112748-7211.4,asas3), [112749-7211.4](https://www.astrouw.edu.pl/cgi-asas/asas_cgi_get_data?112749-7211.4,asas3) and the query control [052650-8135.1](https://www.astrouw.edu.pl/cgi-asas/asas_cgi_get_data?052650-8135.1,asas3). The attached text files retain their original headers. See the [photometric format](https://www.astrouw.edu.pl/asas/i_kepler/asas_data_desc.html).
* NASA's [TESS mission](https://heasarc.gsfc.nasa.gov/docs/tess/), observed through [MAST TESSCut](https://mast.stsci.edu/tesscut/). The template comes from sectors 64 and 65.
* This work uses data from ESA's [Gaia mission](https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC). See [Gaia DR4 documentation](https://gea.esac.esa.int/archive/documentation/GDR4/) and [individual velocity fields and time convention](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html). The exact source identifier and transit IDs are in `gaia_rv.csv`.

For an internal citation use “The eclipse clock and velocities of TIC 454543162,” unpublished review packet dated 19 December 2026, with the named input archives. No DOI, external publication, discovery designation, or human endorsement exists for this packet. Verify current archive acknowledgments, redistribution terms, journal policies, authorship, dates and priority before any external use.
