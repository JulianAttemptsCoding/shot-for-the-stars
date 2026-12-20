Question | On the 16 actual clean Gaia observation times of TIC 463549712, can a TESS-period circular velocity generate a blind 9.477 d peak or vice versa? Scan 0.5–30 d without inserting either clock into the grid, count wins within one inverse baseline of each frequency and repeat with fewer harmonics, different noise and one visit removed. Check the actual velocities and a constant control. Blind dominance by other aliases or unstable rankings weakens any period choice made from these velocities alone.

Evidence | The two fitted predictions correlate at 0.965 (inverse-variance weighted) on the 16 clean visits, but 0.672 on all 25 valid ones. For 10,000 random subsets of 16 valid times the central 90% of correlations spans 0.529–0.803. The median predicted velocity difference is 13.0 km/s in the clean set and 99.6 in the nine blended visits. All six valid visits with predicted discrepancies over 80 km/s are blended. These are post-fit diagnostics. The models were fitted on the retained subset, so this comparison has selection bias.

Check | Run `python discovery/gaia5258/recovery.py` and `python discovery/gaia5258/window_check.py`. Seed 52581422. Used the [run 9 templates](../gaia5258/comparison.csv), 34,240 frequencies spaced by 1/(10 × 1741.011 d) and 1,024 independent noise realizations per model and noise setting. Quoted errors alone and errors with an extra 19.48 km/s added in quadrature bracket two illustrative noise levels. The latter is the larger additive error needed to make each fitted model's reduced χ² one. A pure sinusoid also fits exactly at twice the period with two harmonics, so [results](../gaia5258/recovery.csv) list that case separately. The Astropy cross-check of both fixed frequencies agreed to better than 10⁻⁶ in χ². No constant simulation reached the observed peak improvement at either noise level. All 19 discovery tests passed.

| Injection | Extra scatter | Harmonics | Wins at 1.60689 d | Wins at 9.47732 d | Wins at twice the eclipse period |
|---|---:|---:|---:|---:|---:|
| Eclipse sine | 0 | 1 | 1024 | 0 | 0 |
| Published SB1 | 0 | 1 | 107 | 527 | 0 |
| Eclipse sine | 0 | 2 | 284 | 0 | 740 |
| Published SB1 | 0 | 2 | 15 | 952 | 6 |
| Eclipse sine | 19.48 | 1 | 698 | 6 | 0 |
| Published SB1 | 19.48 | 1 | 161 | 231 | 0 |
| Eclipse sine | 19.48 | 2 | 235 | 4 | 178 |
| Published SB1 | 19.48 | 2 | 70 | 165 | 50 |

Decision | Sampling makes the templates resemble each other, but the 9.477 d frequency rarely wins when injecting a simple eclipse-locked velocity. The reverse confusion is more common. The observed best sinusoid moves from 1.92668 to 1.60679 d as the errors change. A two-harmonic fit instead prefers 1.73436 d. Comparing only the two nominated periods, [single-visit deletions](../gaia5258/leverage.csv) favor the eclipse period 13/16 times with one harmonic and 6/16 with two at quoted errors. The tested Fourier algorithm does not reproduce the Gaia period search or velocity extraction. No additional physical orbit is established, and the previously measured photometric period stands.

Next | Seek independent, resolved public velocities where the predictions diverge. Check for line blending or component swaps in contemporaneous spectra before treating the nine deblended points as confirmation. Avoid selecting observations by their measured velocity.
