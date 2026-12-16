# The eclipses of TIC 454543162 are drifting: a likely hidden third star

Julian | AI-assisted archival analysis | 16 December 2026 | Unpublished draft for review

TYC 9233-479-1 · TIC 454543162 · Gaia DR4 5228121577547916800 · 2MASS J11274789−7211269
ICRS 171.94935°, −72.19076° (Chamaeleon / Musca border) · G = 11.60 · parallax 3.051 ± 0.030 mas (about 1,070 light-years)

**The 2.49-day eclipses of TIC 454543162 do not keep a constant period.** Eclipse times from NASA's TESS in 2019, 2021 and 2023 bend away from a straight-line ephemeris by several minutes. A curve fitted to TESS alone predicted that in 2017 the eclipses would arrive 13.2 minutes later than a constant period gives. ESA Gaia's independent 2017 photometry measures **+13.0 ± 1.2 minutes**. The secondary eclipses drift with the primaries, and a control binary observed in the same TESS sectors does not drift at all.

The simplest explanation is light-travel time. The eclipsing pair would be orbiting an unseen third star, so its eclipses reach us early or late as it moves toward or away from us. This is a candidate interpretation, not a confirmed detection. See *What it is and isn't* below.

![TIC 454543162 eclipse timing, a control binary in the same TESS sectors, and the 2017 Gaia eclipse](third-body.png)

## The evidence

| Test | Result |
|---|---|
| Constant period vs. curved ephemeris, 63 TESS primary minima | χ² = 1099 → 81 for one extra parameter (QLP extraction: 1327 → 86, 53 minima) |
| Implied period change, if smooth | dP/dt = +2.07 × 10⁻⁸ day/day, **+0.65 s per year** |
| Gaia DR4 epoch photometry, 2017 (prediction made from TESS only) | predicted +13.2 min, measured +13.0 ± 1.2 min |
| Gaia DR4 epoch photometry, 2015 | later than +9 min (lower limit, as the curve predicts) |
| Gaia DR4 epoch photometry, 2019 (simultaneous with TESS sectors 11–12) | +4.5 ± 2.6 min vs. TESS +1.6 min |
| Gaia photometry, constant-period vs. TESS-curve ephemeris | χ² = 290 vs. 84 for 85 epochs, with no parameter tuned to Gaia |
| Secondary eclipses, stacked per season | early in 2021 by 3–5 min relative to 2019 and 2023, like the primaries |
| Control EB Gaia DR4 5234338972201852160, same camera, 1.85° away | 88 minima; season means within 0.1 min of a constant period |

**Timing.** Every primary minimum was fitted with an empirical eclipse template built from the 200-second data in sectors 64–65. The fit is integrated over each sector's exposure time (30, 10 and 3.3 minutes) and includes a local linear baseline. We timed two extractions of the same TESS frames: [MIT QLP](https://archive.stsci.edu/hlsp/qlp) light curves and our own aperture photometry on [TESScut](https://mast.stsci.edu/tesscut/) images. A third estimator, mirror symmetry in the [earlier study](../two-clocks/README.md), gives the same pattern. Uncertainties come from the fit covariance, scaled by the residuals. The quadratic fit leaves reduced χ² ≈ 1.3. Building the template from sectors 37–38 instead of 64–65 changes the season offsets by at most 0.03 minute.

**Gaia check.** Gaia DR4 publishes 85 epoch G-band fluxes for this star between 2014 and 2020. We converted times from TCB to TDB and BTJD. Then we fitted the same TESS template, letting only the baseline flux and depth scale float and inflating the errors so that out-of-eclipse scatter has χ² = 1. A pair of Gaia measurements 106 minutes apart on 2017-01-27 (BTJD 781.05 and 781.12) caught one eclipse on the ingress and near the minimum. A constant period puts these 9.6σ and 8.0σ off; the TESS curve fits them within 1.2σ. Three other in-eclipse epochs point the same way. The result does not rest on one point. [Gaia scan](gaia_scan.csv) and [season offsets](gaia_offsets.csv) are saved.

**Why not a TESS clock or reduction problem.** We ran the same code on a control eclipsing binary in the same sectors and camera. Its season means stay within 0.1 minute of a straight line. TESS and Gaia are different spacecraft with different clocks, so a shared timing error would be very unlikely.

**Why not apsidal motion.** Rotation of an eccentric orbit moves primary and secondary eclipses in *opposite* directions. Here both shift early in 2021. Gaia's spectroscopic orbit has e = 0.008 ± 0.022, consistent with circular. Light-travel time shifts both eclipses together, as observed.

## What a third star would look like

TESS and Gaia together span only about nine years, so the outer orbit is not determined. A circular light-travel-time model fits with outer periods around **5.3 to 8 years** (Δχ² < 4 region) and a semi-amplitude near **4.5 minutes**. The eclipsing pair would then swing about 0.54 AU (divided by the sine of the outer orbit's inclination) around the system's centre of mass. The [scan](ltte_scan.csv) gives a mass function of 0.003–0.006 solar masses. We assume an inner pair of about 1.1 + 0.34 solar masses. The 0.34 comes from Gaia's inner mass function of 0.018 at an eclipsing inclination. On that assumption the third star would have **at least about 0.2–0.26 solar masses, likely a red dwarf** too faint to see in the combined light. The outer-orbit numbers are illustrative because nearby periods fit almost as well. A slower drift, for example a magnetic-activity (Applegate) cycle, also remains possible. The required fractional period change of about 2 × 10⁻⁵ over eight years would be large for that mechanism.

Two other hints are consistent with an outer orbit but do not prove one. First, Gaia DR4 lists RUWE = 2.14. The 2.49-day orbit moves the light centre by at most about 0.03 milliarcseconds, far too little to matter. A third body on a several-year orbit would move the pair by about 1.6 milliarcseconds. Second, the centre-of-mass velocity is −3.2 ± 0.8 km/s in DR3, covering 2014–2017, and −1.0 ± 0.6 km/s in DR4, covering 2014–2020. The two releases share data, so this difference is weak evidence.

## A test anyone can run in 2027

The two models fitted here disagree by about 40 minutes for eclipses in 2027:

| Eclipse cycle (date) | Smooth period change | 6-year third-star orbit |
|---|---:|---:|
| 1153 (2027-03-01 21:34 UTC) | +24 min | −14 min |
| 1226 (2027-08-30 12:00 UTC) | +28 min | −13 min |

Offsets are measured from the TESS constant-period ephemeris, T = BTJD 1599.22732 + 2.4867346 × E. The smooth-change ephemeris is T = 1599.229957 + 2.48671804 E + 2.5685 × 10⁻⁸ E² (BTJD = BJD TDB − 2457000). The primary eclipse is 8% deep and lasts about 3 hours. The star has V ≈ 12 and is circumpolar from sites south of latitude 18° S. One well-timed eclipse from a small telescope, or a new TESS sector, would tell the models apart.

## Prior work

As of 16 December 2026, we found no earlier eclipse ephemeris, timing study or third-body report for this star:

* [VSX](https://vsx.aavso.org/) cone search returned no entry. The [Villanova TESS EB catalogue](https://tessebs.villanova.edu/454543162) returned no associated EB. [SIMBAD](https://simbad.cds.unistra.fr/simbad/sim-id?Ident=TYC+9233-479-1) lists only the Gaia DR3 multiplicity paper. These checks were run on 15 December for the [earlier study](../two-clocks/README.md); SIMBAD and VSX were unreachable on the 16th.
* A web search on 16 December for the TIC and Tycho names returned no papers. The 2,101-row [Eclipses by Appointment catalogue](https://github.com/Snowstar38/eclipses-by-appointment/blob/main/catalogue/systems-table.csv) has no match by TIC, Gaia or Tycho ID. Neither does the [151-file identifier audit](../two-clocks/audit.csv).
* Gaia DR3 and DR4 already found the 2.49-day spectroscopic orbit and gave a 0.91 eclipse probability. They have no eclipsing-binary model row. Credit Gaia for that.

None of this rules out unpublished or very recent work.

## Reproduce

Python with numpy, scipy, pandas, astropy and matplotlib. The TESS files are in `search/groups` (fetched by [two-clocks](../two-clocks/README.md)); `control_fetch.py` downloads the control cutouts. [gaia_epoch.csv](gaia_epoch.csv) came from the Gaia DR4 DataLink `EPOCH_PHOTOMETRY` service.

~~~sh
python timing.py      # primary_times.csv  (both extractions)
python secondary.py   # season_offsets.csv (primary and secondary stacks)
python control.py     # control_times.csv
python gaia.py        # gaia_offsets.csv, gaia_scan.csv
python model.py       # joint fits, LTTE scan, 2027 predictions
python figure.py      # third-body.png
python verify.py      # offline assertions of the numbers above
~~~

## Limitations

The 30-minute cadence of 2019 limits those timings, and the template is assumed constant in time and colour. Within-season slopes are **not** used as evidence. The control binary shows slopes of up to 1.5 minutes per 100 days, so they are not trustworthy at their formal errors. Only season-level offsets and Gaia carry weight here. Spot activity can shift eclipse minima, but it usually moves primaries and secondaries in opposite directions. Contamination from a neighbour is unlikely: the nearest Gaia source brighter than G = 16.5 is 10 arcsec away, and the eclipse centroids sit on the target. Third-star properties assume circular orbits and a rough inner mass. Independent review is needed before any discovery claim.

## Suggested note to an eclipsing-binary specialist

Subject line - Eclipse timing variation in TIC 454543162 (TYC 9233-479-1)

I am preparing an AI-assisted analysis of public TESS and Gaia DR4 photometry of the Gaia spectroscopic binary TYC 9233-479-1. Its 2.49-day eclipses deviate from a linear ephemeris. A quadratic fit to TESS 2019–2023 predicted a +13.2 minute offset in 2017, and Gaia epoch photometry measures +13.0 ± 1.2 minutes. Secondary eclipses follow the primaries, and a control binary in the same sectors is flat. I read this as a candidate light-travel-time effect from a third star. Are you aware of earlier timings or a pending study of this system? Would you be willing to look over the analysis?

Julian
