# Independent calculation of the carry geometry

19 December 2026 UTC · AI-assisted internal verification for Julian · external review open

**Result.** The fixed J rule passed a second derivation that does not import the original simulator, trajectory code or ray-separation helper. The proof covers all finite input widths under the stated geometry. Separately, every supported width and ordered operand pair passed the calculator test. Both implementations were developed within the same project, so this is internal verification.

## Quick challenge

Copy [independent.py](independent.py) alone to an empty directory. Run `python independent.py` with standard Python 3.10+ and assertions enabled. The entire input is the hardcoded 512-bit MAP, the nine-cell J and the coordinate formulas from the [construction](README.md). The script gathers each candidate cell's nine neighbors in row order. It computes the eight J phases, verifies translation, derives the velocities and checks every pulse path and the carry alignment. It uses no saved trajectory or fit.

## Why the all-width calculation is finite

A Knight on a free lane has displacement v in eight ticks. If p is any occupied position at time t, write **8p = vt + e**. The possible integer offsets e repeat every eight ticks and are read directly from those phases. Site i is displaced by iS and delayed by iT, with S = (142, −24) and T = 471. Its effective displacement in these scaled coordinates is i times **d = 8S − Tv**. All eight incoming lanes have a strictly positive horizontal component of d.

1. **Approaching pulses.** Take two free pulses, using the earlier site's coordinates. Suppose the other site is i steps farther along the chain, and time is −u for u positive. The scaled cell separation is i times the later lane's d, plus u times the velocity difference, plus the offset difference. If a 3 × 3 window contains both cells, each coordinate of this vector has absolute value at most 16. Project onto an integer normal to the velocity difference. Time cancels. The bounded offsets give a finite upper bound on i. For equal velocities the horizontal projection works and only eight time residues are needed. For other velocities the fastest drifting coordinate now bounds u. The largest resulting site difference is **one**, and the largest look-back is 1,059 ticks. Exact cell tests exclude contact in all 26,634 remaining comparisons. The one-site bound applies to pairs of incoming free lanes, not the entire active circuit.
2. **One active site.** Directly evolve each of its eight input combinations for 471 updates. The 3,768 whole-grid transitions end at exactly the required sum and carry phases. At each tick compare the union of the eight active states with the nearby free pulses that could still reach it. The horizontal bound excludes all old sums and leaves 10,533 future pulse comparisons. None shares a neighborhood with the active site. Missing inputs only remove possible contacts.
3. **Output and induction.** Horizontal bounds also keep all old sums apart from each other and from every future input. The final sum and carry have equal horizontal speeds and separated horizontal ranges. The only pulse passed to the next stage is the exact carry, which coincides with that stage's missing third input. Thus the same one-stage calculation applies at each digit. The result assumes an unbounded grid, exact phases and the supplied clocks.

## A one-cell fault

The [48 direct tests](alignment.csv) compare all 16 two-bit operand pairs at each of three placements. With the original (142, −24) displacement, all 16 pass. Shift the upper stage one cell right or one cell down, and the **same four cases** fail in each experiment. Those are 1 + 1, 1 + 3, 3 + 1 and 3 + 3, exactly the cases needing a carry from the low digit. Output positions were adjusted with the moved stage, so the readout does not penalize a mere relocation. In both misaligned versions of 3 + 1 the grid is empty at the read time. Run `python alignment.py` beside the stand-alone verifier to repeat the comparison.

## What the calculator checked

| Width | Ordered pairs | Updates |
|---:|---:|---:|
| 1 | 4 | 1,988 |
| 2 | 16 | 15,488 |
| 3 | 64 | 92,096 |
| 4 | 256 | 488,960 |
| 5 | 1,024 | 2,438,144 |
| 6 | 4,096 | 11,681,792 |
| 7 | 16,384 | 54,444,032 |
| **Total** | **21,844** | **69,162,500** |

Run `node test-engine.js 7` to reproduce the simulation. Each ordered pair is simulated at each listed width. A small operand pair can recur with a different width, so the total is a count of test cases. At every digit the program compares the observed sum and carry with integer addition of the input prefixes. Final decoding requires every cell to be on a recognized output path.

The [saved test output](engine-validation.txt) records a SHA-256 digest for each width. In ascending operand order, each case contributes one byte per digit from low to high, encoding twice the sum bit plus its carry-out, then one byte for the decoded result. Run `python audit_engine.py` to recompute all seven expected digests by elementary long addition and verify the embedded calculator engine matches the tested file. This quick comparison checks the record. The Node command reruns the grid itself.

The execution and mathematical checks share the specified rule and intended geometry. They provide no evidence of publication priority or an autonomous clock.
