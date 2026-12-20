# A joint test for TIC 454543162

Local research note for Julian, 19 December 2026 UTC. AI-assisted, unpublished. This analysis uses the [existing public observations](../review/README.md) of Gaia 5228121577547916800. It adds a simultaneous refit and a comparison that asks whether a cyclic timing signal needs a corresponding velocity shift.

**The data do not identify a third star.** A circular light-travel delay and a cyclic variation within the binary fit almost equally well in the main analysis. The original 2,227-day physical interpretation fares worse, even when its timing amplitude and phase can move. Allowing a longer period removes most of that tension. The timing changes themselves remain clear.

## Fit results

The main scenario allows a shared timing uncertainty of 0.5 minute per TESS season, adds the same floor to each Gaia photometric offset and uses 0.060 mag per ASAS observing day. Lower scores fit better within a scenario. The score is the space timing χ² plus the RV χ² minus the improvement over a flat ASAS light curve. It omits a common additive constant and does not penalize model complexity.

| Clock | Period or break | Timing χ² | ASAS gain | RV χ² | Score |
|---|---:|---:|---:|---:|---:|
| Cyclic timing only | 2,203 d | 66.72 | 27.50 | 26.24 | 65.46 |
| Circular orbit with velocity | 3,386 d | 70.62 | 29.84 | 24.95 | 65.73 |
| One period jump | cycle 170 | 77.56 | 27.42 | 26.17 | 76.31 |
| Gradual change after a break | cycle −74 | 82.40 | 27.77 | 26.26 | 80.90 |
| Constant curvature | — | 78.88 | 0.00 | 26.12 | 105.01 |
| Constant period | — | 143.81 | 19.42 | 26.98 | 151.37 |

The two cyclic models have the same number of parameters. The best circular example has a 5.35-minute delay amplitude and a 2.07 km/s outer velocity amplitude. Its period is weakly constrained. The sampled physical profile within four score units of its minimum spans 2,791–4,700 days in the main scenario. This describes sampled fits, without a coverage guarantee. The timing-only sinusoid is a phenomenological alternative. No specific mechanism for an intrinsic variation has been established.

The [joint fits](main.csv), [period profiles](profiles.csv), [alternate cuts](checks.csv), [sector checks](stress.csv) and [free inner Kepler fits](kepler.csv) give the details.

* Letting the inner orbit fit its own phase, period and eccentricity changes the best cyclic score difference from +0.27 to +0.63, where positive favors a clock without outer velocity. At 2,227.32 days fixed, that difference is +7.59, compared with +14.66 with the eclipse-locked circular inner orbit.
* At the two other error settings the best linked minus intrinsic score is +1.68 or −1.11. The stricter 20-velocity sample gives +3.77. The independent QLP reduction of the same frames gives +11.90. QLP and the aperture reduction show sector-dependent differences of several tenths of a minute [on shared eclipses](reductions.csv). They cannot count as two independent data sets. Removing individual seasons can change the preferred period substantially.
* Removing all velocities makes the cyclic fits identical. Removing Gaia timing, retaining only ASAS grade A, changing aperture, adding 2 km/s RV jitter and introducing per-sector timing uncertainties of 12 or 30 seconds are additional stress tests. The exercise does not exclude eccentric outer orbits, magnetic activity, profile changes or calibration effects.

## Conditional simulation

In [the predictive test](predict.csv) the timing curves and their grid were fitted **without velocities**. Each simulated set refits the inner amplitude and constant velocity and repeats the comparison across the grid, including period selection. The primary grid has 452 sampled periods. The statistic is the minimum linked score minus the minimum cyclic timing-only score. The measured value is +0.290, slightly different from the full joint fit because the timing coefficients are now fixed at each period.

| Simulated velocity law | Event | Count / 16,384 | Fraction and 95% Wilson bounds |
|---|---|---:|---:|
| No outer motion | As favorable to linked motion as observed, or more | 3,663 | 22.36% (21.73–23.00%) |
| 2,227-day orbit, timing coefficients refitted without velocities | As unfavorable to linked motion as observed, or more | 338 | 2.06% (1.86–2.29%) |
| 3,400-day example selected using the data | As unfavorable to linked motion as observed, or more | 3,616 | 22.07% (21.44–22.71%) |

These [intervals](simulation_intervals.csv) describe simulation counting error alone. They condition on the measured timing curves, the assigned Gaussian errors, actual visit dates and a circular 41 km/s inner signal. They omit photometric uncertainty in the generator, correlated Gaia errors and any selection of this system. The 3,400-day example was chosen after seeing the velocities. The simulations give neither discovery probabilities nor a general exclusion of third stars.

## Observable predictions

[Forecast table](forecast.csv) gives BTJD on TDB and offsets in minutes from 1599.228596533 + 2.486734591567 × cycle. Dates are barycentric calendar dates. They require conversion to an observing site's time before use.

| Cycle | Approximate date | Physical clock | Cyclic timing only | Jump |
|---|---|---:|---:|---:|
| 1153 | 1 March 2027 | −15.19 | −14.83 | +3.48 |
| 1226 | 30 August 2027 | −18.12 | −13.88 | +3.89 |
| 1520 | 30 August 2029 | −25.24 | −13.48 | +5.56 |

A complete primary eclipse accurate to roughly one minute around cycle 1226 could test the jump. The cyclic models overlap considerably across assumptions. Even the best-fit velocity increase of +3.73 km/s between cycles 1226 and 1814 changes sign for some other near-minimum profiles. Several seasons of velocities covering the inner orbital phase, with a common zero point, would be more informative than a single visit. No observation or contact has been arranged.

## Can one more eclipse distinguish the models?

The preferred examples for 30 August 2027 differ appreciably, but other periods and break dates also fit. [An independent forecast scan](windows.csv) takes the minimum and maximum prediction at each cycle over each model's period or break grid, including the three error scenarios. A positive gap separates these ranges. A negative gap means overlap. These are sensitivity ranges, without the interpretation of probability intervals.

Run `python windows.py` to reproduce the scan and compare its independent formula with the forecast table. At cycle 1226 the cyclic and jump bands are separated by 3.41 minutes if each profile is allowed only one score unit above its own best. At four score units, across 461 sampled fits, the ranges overlap by 4.20 minutes. They overlap through all of 2027. At nine units there is no complete separation at any sampled eclipse in 2027–31. The physically linked and intrinsic cyclic envelopes overlap throughout 2027–31 at four units. One eclipse can reject particular predictions. Distinguishing the model families will likely require more than one epoch and an independent velocity baseline.

## Methods and reproduction

Run from this directory with Python, NumPy, SciPy, pandas and Astropy. No network is required.

~~~sh
python scan.py
python stress.py
python kepler.py
python predict.py
python verify.py
~~~

The first four commands write the fit tables. The last one checks the objective against direct residual sums, finite differences of gradients and the physical derivative, an independent Kepler parameterization and the identical-model control. It generates the forecast, simulation intervals and [input hashes](inputs.sha256). Preserve the hashes before rerunning if checking input integrity. The inputs are the existing [63 TESS primary times](../../../eclipses/third-body/primary_times.csv), [two usable Gaia offsets](../../../eclipses/third-body/gaia_offsets.csv), [783 ASAS measurements over 625 days](../historical/tested.csv) and [27 Gaia velocities](../historical/gaia_rv.csv). The 2015 Gaia edge constraint is excluded.

[Model details](model.py) use an offset and linear trend plus the chosen clock. For a circular delay τ in minutes, the outer velocity in km/s is 299792.458 × (dτ/dt) / 1440 with t in days. Only the periodic term contributes to this extra velocity. All clocks adjust the inner phase by the timing offset evaluated at the reference cycle, to first order. The primary inner model uses −K sin(phase) with fitted K and systemic velocity. The free Kepler check independently minimizes all residuals around the preferred periods. The historical profile is a nonnegative cosine bell of half-width 90 minutes, weighted by inverse observations per integer HJD day, with a separate mean per field and 365.25-day bin. The formal variant instead uses 0.045 mag, per-field means and zero timing floor. The wide variant uses a 105-minute half-width and a one-minute floor.

The circular grid ranges from 300 to 40,000 days. Continuous local refinements and multiple starts improve the sampled fits without proving global optimality. The change models scan break points in units of binary cycles. The primary code assumes nearly circular inner motion and an eclipse at conjunction. The independent Kepler check relaxes these assumptions. Shared epochs, sparse Gaia coverage, uncertain scatter and ASAS blends remain limitations. No priority, detection or designation is claimed.
