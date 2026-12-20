# No replication of the apparent 3-to-2 grouping

Three of 29 initial candidates, rows 0, 15 and 28, had ratios within 0.25% of 1.5. In a prospectively defined second set, **zero of ten** met that same criterion. A direct enumeration confirmed that among all 190 possible two-period combinations of the 20 new endpoints, the closest possible combination misses by 0.627%. This means the conditional permutation test has no power in this particular second sample. The result is a failure to reproduce the observation, with little information about the broader population.

[Local plan](PLAN.md) · [Start record with checksum](started.json) · [Second sample](holdout.csv) · [Evidence table](results.csv) · [Original sensitivity tests](exploratory.csv)

## Initial sample

We kept one pair per component and shuffled the 58 measured periods into pairs 100,000 times. A ratio within 0.25% of 1.5 occurred 0.157 times per shuffle on average. Only 38 trials reached the observed count of three. That count was noticed after looking at the data. Allowing the center of the same fractional window to fall anywhere, about 8.9% of shuffles showed a cluster of at least three ratios. That calculation still does not account for choosing the window width and sample. At a mass floor below four solar masses the original count falls to two and 65% of shuffles have at least two ratios equally close somewhere. Descriptive counts depend on measurement quality and selection.

## New sample

We queried the [ESA Gaia archive](https://gea.esac.esa.int/archive/) in 48 disjoint source-number ranges. The 133,325 unique records include the entire 87,878-source original parent and 45,447 additional sources. The [audit](audit.json) and [receipt](receipt.json) document removal of 2,250 previously examined endpoints and full sky coverage. The remaining 131,075 sources produced 1,649 neighbors within 180″ and ten distinct nominal pairs including two with both stars outside the original parent. The 32 shifted skies yielded one passing pair combined. Nine real-sky candidates pass the stricter mass floor and none qualifies for the ratio window. No threshold was changed following the null result.

A [previous study of eclipsing systems](https://doi.org/10.1093/mnras/staf364) already explored this ratio, and [Tremaine (2020)](https://doi.org/10.1093/mnras/staa643) discusses the demanding physical conditions for resonance. A close numerical ratio alone cannot establish a resonance between very widely separated inner orbits. Keep these ten candidates for separate tests of hierarchical structure. Do not present the ratio as a discovery.

## Reproduce

Run `python ratio_test.py` for the original sensitivity tests, `python fetch_parent.py` for the second sample, then `python apply_test.py`. Cached sky slices are reused after validation. The analysis verifies exact integer identifier ranges, original-parent inclusion, disjoint components and the checksum of the plan. Every randomization mean is checked against the exact expected count obtained by enumerating qualifying edges in each exchangeable group.
