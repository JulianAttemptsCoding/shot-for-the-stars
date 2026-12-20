# TIC 282168160 · two competing periods

Gaia DR4 5786356760685928704 · research in progress · 19 December 2026 UTC

The 5.28643-day catalog orbit and a 1.60394-day alternative each have a reason to look persuasive. A simple sinusoid at the shorter period beats one near the longer period on the 19 clean visits. Once eccentricity is available to both, the order reverses. Their χ² values are 125.88 for the catalog neighborhood and 143.94 for the short one, both poor compared with 13 residual degrees of freedom. The fitted systemic velocities differ by 37 km/s. Do not report the shorter clock as a corrected orbit.

[Full fit table](solutions.csv) · [withheld predictions](held.csv) · [independent aperture check](positions.csv) · [initial search](../sky_followup/southern.csv)

* The published model predicts χ² = 125.87583 on exactly 19 visits, matching 125.87584 in [the Gaia table](../sky_followup/raw/orbits.csv). A local refit returns the same solution.
* Holding out each of 16 visit groups in turn gives mean absolute errors 26.20 and 26.76 km/s for long and short eccentric orbits. The windows were chosen with the full data. This only checks sensitivity within those neighborhoods.
* Dropping the earliest clean velocity (+173.84 km/s) flips the ranking to 84.88 versus 56.29. The other 11 valid visits carry blend flags. They disagree less with the shorter clock, but their distribution may be biased. Neither subtraction nor inclusion is a decisive test.
* Two independently extracted TESS apertures peak at 1.555 and 1.603 days in sectors 11 and 101. The two difference maps place the changing light within about 2.2 arcseconds of the target at aperture radius 1.65 pixels. A much fainter catalog neighbor is also inside those uncertainties. A varying signal, rotation, blending and orbital motion remain distinct possibilities. Sector 101 is checked directly from pixels because its quick-look flux has abnormal scaling.

Run `python fit.py` and `python light.py` here. Free public [Gaia visits](../sky_followup/raw/rv7.url), [orbital query](../sky_followup/raw/orbits.csv.url), [TESS sector 11](../sky_followup/raw/tess7s11.zip.url) and [sector 101](../sky_followup/raw/tess7s101.zip.url) are cached in the adjacent folder. The fit profiles out the offset and both velocity coefficients at each eccentricity, phase and frequency. The search varies frequency by up to 0.48 cycles over the clean baseline around each seed. Eccentricity is bounded at 0.85.

## What the observation times can explain

[Recovery results](calibration.csv) cover 33,280 synthetic data sets. In each case the two periods under comparison are fixed neighborhoods, as selected using the observations. This is a conditional recovery check, not a blind search or a probability that the catalog is correct.

| Extra scatter | Injected period | Wrong local winner | Rate |
|---|---|---:|---:|
| 15 km/s | 5.286 d | 3 / 8,448 | 0.04% |
| 15 km/s | 1.604 d | 11 / 8,448 | 0.13% |
| 25 km/s | 5.286 d | 261 / 8,192 | 3.19% |
| 25 km/s | 1.604 d | 316 / 8,192 | 3.86% |

With 15 km/s added scatter, only 2.0–2.2% of trials fit as poorly as the observed data under *both* local models. Fitting the extra scatter instead of fixing it gives a score difference of 4.87 in favor of 5.286 d under near-Gaussian residuals. It falls to 1.04 with a Student t model with four degrees of freedom. [Results](robust.csv) compare twice the negative log likelihood within each error model, omitting constants. The cadence alone usually distinguishes the clocks under the injected assumptions. The actual outliers, model mismatch and photometric identification still prevent a secure reinterpretation.

Run `python audit.py` to verify 66 batches and redo eight selected difficult fits with three times as many phase starts. No winner changed. The 15 km/s totals include independent pilot parts 0 and 1 (8 and 248 pairs). To regenerate from scratch, run `python calibrate.py --pairs 8 --part 0` and `python calibrate.py --pairs 248 --part 1` before the main recovery. The experiment was completed locally. Each noise level uses different simulated vectors.

The separate recovery experiment injects each fitted orbit at the actual clean epochs. Both injections in a pair share the same synthetic noise vector. The two assumed extra scatters are 15 and 25 km/s. Each trial refits both period neighborhoods. Run `python recovery.py` for the full experiment, which saves completed batches and can take hours on one CPU. Run `python calibrate.py` to summarize completed batches. Local recovery rates condition on two preselected periods, one noise assumption and fixed sampling. They cannot establish the probability of a genuine orbit.
