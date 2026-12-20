# CD-77 721 and its distant neighbor · 17 December 2026 UTC

Question | Does Gaia DR4 5779383451783347328 belong to CD-77 721, and is the association already on record?

Evidence | The distant star is a **co-moving candidate with uncertain binding**. A fourth member requires both the close and distant associations to be real. The inner spectroscopic pair is known. These are three Gaia sources, including the unresolved inner binary. At 228.697 arcsec the outer projected separation is about 50,904 au, or 0.247 pc.

Check | Run `python discovery/wide/outer_audit.py` and `python discovery/wide/outer_limits.py`. The former uses the existing public 5 kpc, WDS and UCC caches. The latter needs only the frozen Gaia tables. The vector calculation agrees with a separate Astropy Cartesian velocity check. The two Gaia releases share observations and cannot be counted as independent detections.

| Diagnostic | Result |
|---|---|
| [Gaia DR3 and DR4 comparison](../wide/outer_projection.csv) | Parallax differences are 0.27 and 0.73 combined formal errors. Transverse residuals after projection are 0.124 and 0.229 km/s. |
| [Perspective correction](../wide/outer_limits.csv) | The original 0.130 km/s used different sky bases. Projecting the binary's full velocity into the outer star's tangent plane increases the DR4 estimate to 0.229 km/s at a common distance. |
| Sensitivity | At the projected separation, the central transverse motion alone requires about 1.50 solar masses to remain below escape speed. With two solar masses, the allowed line-of-sight residual is ±0.132 km/s about 18.356 km/s. At 1.5 times that separation even zero residual fails that illustration. |
| Measurement errors | 100,000 draws with Gaia proper-motion covariance give a 16th–84th percentile transverse range of 0.194–0.270 km/s. These are formal errors conditional on a common distance, without orbital jitter or cross-source systematics. The primary's 0.210 km/s velocity uncertainty alone exceeds the two-solar-mass allowance. |
| [Velocity quality](../wide/checks/extra_rvs.csv) | The catalog marks both faint stars' single-star velocities invalid. Do not interpret their extreme numbers. |
| [Catalog distances](../wide/outer_catalogs.csv) | No component ID in the 3,286,529-pair [5 kpc file](https://zenodo.org/records/17957444). Closest listed component to the far star is 87.4 arcsec away. Neither end is close to an entry in the cached WDS main list. Both [inner](../wide/wdss.csv) and [outer](../wide/extra_wdss.csv) WDSS slices have zero entries within 60 arcsec. Two known WDSS fields and a known 5 kpc pair served as controls. |
| [Unified Cluster Catalogue](https://zenodo.org/records/20705026) | None of the three source IDs occurs in 1,094,716 membership rows. Nearest listed members belong to HSC 2609, with median parallax 2.77 mas and median motion (−11.03, −9.97) mas/yr, far from the target's 4.49 mas and (−15.04, −15.61). Pleiades control recovered. This does not exclude a loose association. |
| Prior pairing | No exact far link in six Gaia tables. VizieR returned no entry in the far [El-Badry](../wide/checks/more_5779383451783347328_eb.tsv) and [WDS](../wide/checks/more_5779383451783347328_wds.tsv) queries. The original [central cone](../wide/checks/viz5779382867667792128.tsv) and two earlier positive controls are saved. Fresh control requests timed out or failed at the mirror. Treat the nulls as provisional. |

Decision | Retain the distant association. The correction makes binding more demanding, and the line-of-sight separation and motion remain unconstrained. The closer star's color remains suspect. Neither a bound quadruple nor priority is established.

Next | Use a second public endpoint for historical pairs and young moving groups. Test for a local population with comparable motion and color. Seek independent photometry for the closer star and spectroscopy for the distant one. Do not repeat unchanged Gaia scans.
