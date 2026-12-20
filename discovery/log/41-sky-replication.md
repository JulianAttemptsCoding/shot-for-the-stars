Question | Do HAT 199-50537 and TIC 282168160 show credible new orbital discrepancies after checking previous entries and selection effects?

Evidence | [HAT](../sky_followup/README.md) is already an eclipsing binary in ASAS-SN and ZTF. Its second-harmonic semiamplitude is 12.63–13.81% versus a nominal 1.29% in the specified Roche calculation. The bright star model or the geometry needs work. [TIC 282168160](../south_alias/README.md) shows a second 1.604-day candidate against the published 5.286-day orbit. The latter wins a clean eccentric fit but loses when just the first observation is excluded. Average held-group errors differ by less than 1 km/s.

Check | Reran `python discovery/sky_followup/qa.py`, including recovery of an injected 1.3% signal. Ran `python discovery/south_alias/fit.py` and `python discovery/south_alias/light.py`. Recovered Gaia's 125.87584 objective and checked two TESS sectors directly from pixels. A nearby source limits localization.

Decision | Both measured discrepancies are reproducible. Neither a new binary nor a revised orbital period is established.

Next | The separate, longer two-noise injection experiment is underway. Verify full batch counts and controls before quoting rates. Compare alternative explanations for the HAT amplitude.
