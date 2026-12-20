Question | Can the two 2027 eclipse predictions for TIC 454543162 be reproduced at the printed cycles from the frozen through-2023 inputs? Check the printed reference clock, convert time scales independently, and test whether the UTC labels are usable for an observer. Exclude later observations from this run.

Evidence | [The original model](../../eclipses/third-body/model.py) gives the weighted TESS linear clock BTJD 1599.228596533 + 2.486734591567 E. The former 1599.22732 matches the rounded template-search starting epoch in timing.py. With the formerly printed period this placed the reference about 109 seconds early at both cycles. The model's offsets reproduce. The old March 21:34 and August 12:00 UTC labels do not match the linear reference or either fitted prediction. The [observing table](../../eclipses/third-body/README.md) was corrected.

Check | All six original TESSCut headers use TDB at the solar-system barycenter with BJD reference 2457000. The 63 primary times from sectors 11, 12, 37, 38, 64 and 65 map to unique integer cycles 0 through 602 with gaps. An independent centered fit matches the linear clock. Astropy's TCB–TDB conversion agrees with gaia.py to 0.000081 seconds on the cached epochs. The two accepted Gaia seasons have mean cycles −315.667 and 16, rounded by model.py to −316 and 16. The edge-limited 2015 point stays excluded. QR refits agree with both extrapolations within 0.0000001 day. Inverting Earth's projected light travel time and applying it back recovered each BTJD within 0.00001 seconds.

Decision | Freeze both predictions before looking for further data. The smooth and circular fits separate by 37.89 and 41.68 minutes. This is a test of specific extrapolations. It cannot identify the physical cause by itself.

Next | Use the first usable fully covered primary event in an unused season after 2023. Set the cycle from the saved linear clock before examining residuals. Use the existing TESS template and evaluate both frozen predictions in BJD TDB with the timing errors and baseline systematics. Do not refit the forecast to the new event.

| Cycle | Linear BTJD | Smooth BTJD | Circular BTJD | Approximate geocentric UTC, linear / smooth / circular |
|---|---:|---:|---:|---|
| 1153 | 4466.433581 | 4466.449997 | 4466.423686 | 2027-03-01 22:22 / 22:45 / 22:08 |
| 1226 | 4647.965206 | 4647.984874 | 4647.955932 | 2027-08-30 11:10 / 11:38 / 10:57 |

The [forecast](../timing/2026-12-17-forecast.csv) covers cycles 603–1300. Fixed-model standard errors come from the weighted design matrix, inflated by at least unity using the residual scatter. They condition on the selected circular period and treat input timing errors as independent. They exclude template systematics, correlations with the Gaia offsets, future noise and model misspecification. The scan limits span the fitted predictions at all sampled periods within Δχ² < 4 of the minimum. They are a sensitivity range, not a confidence interval.

UTC estimates use the stored sky direction (171.9493514°, −72.1907623°), Astropy's built-in Earth ephemeris and current leap-second table. The Earth's projected corrections are approximately +87 and −71 seconds, respectively. Local observatory or spacecraft position, future leap seconds and target direction affect the conversion. Apply the observer correction only once.

Run `python discovery/timing_clock.py` from the repository root. The script replays the original scan in a temporary directory and refuses to overwrite a differing snapshot. [SHA-256 hashes](../timing/2026-12-17-sha256.txt) cover the forecast, model and input tables. The local date and hashes document this checkpoint without establishing an independent timestamp.
