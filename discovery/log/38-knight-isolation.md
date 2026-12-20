Question | With isolated cells dying, can another three-cell shape or a faster, cheaper route reach Julian’s exact J?

Evidence | [Classification](../knight_isolation/README.md). Only one starting shape survives all-time exclusion. Nine additional classes are necessary and sufficient. The only qualifying nine-change rule enters at tick 33. With ten changes, tick 16 is attainable. Exactly 2^25 of the 2^43 rules achieve the 16-tick minimum through two different histories. Another nine-change rule grows indefinitely by 12 cells every 82 ticks. A third gives a period-308 oscillator.

Check | From the repository root run `python discovery/knight_isolation/census.py` and `python discovery/knight_isolation/check.py --full`. Both passed. The second uses a different decoder, all 88 box shapes and an independent bounded optimality test. The all-time enumeration explicitly resolves the growing branch by induction, including two early cases where a separation-only shortcut fails. These results concern whole-pattern entry.

Decision | Verified conditional minimum and timing tradeoff. [Previous small puffers](https://conwaylife.com/forums/viewtopic.php?t=5830) disqualify a claim about first three-cell growth in general. No external priority established.

Next | Check independent two-Knight reactions, then test whether useful outcomes can coexist with the J under the original rule. Preserve the S0 distinction.
