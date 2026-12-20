# A fixed period cannot preserve independent additions at every width

Consider the exact arrangement in [the stream construction](STREAMS.md). Fix any positive integer period M. At every tick, predict the live grid by evolving each addition separately and taking their union. **For some finite input batch, this prediction must fail.** The obstruction reaches the rule update itself, beyond merely sharing a 3×3 window.

The proof concerns the entire trajectory. A collision could in principle repair itself by readout. No impossibility of correct final answers for every M, or of other layouts, is inferred.

## A reproducible failure

Load 1+0 followed by 0+16, both five bits wide, with six clocks per bit per word. At M = 485, the first discrepancy occurs after 867 updates from the file origin. At update 2,866, four extra cells and 23 missing cells remain. With the same operands and M = 1,063, the entire grid correctly gives 1 and 16. Run `python stream_limit.py` here with assertions enabled to repeat both cases and the following certificate.

## From the collision to a general obstruction

Index digits from zero. Time t is measured from activation of the oldest word, 29 updates after the file starts. Its only nonzero bit is the low input 1. Thus at t ≥ 471 its low sum is a free P pulse. Let a later word start d ticks later. At its digit k use either the B input (set that operand to 2^k) or the mandatory G clock (use zero operands). Set the width to k+1. All unspecified inputs are zero.

Write d = 97(k+1)+r. The value 97 comes from the horizontal digit stride of 194 scaled units divided by the common horizontal speed of two. For **every k ≥ 3** the following bands have an incoming pulse whose joint update with P differs from the union of the two separate updates.

| Later pulse | Inclusive r | Times searched |
|---|---:|---|
| B | −26 through 20 | 188k + 85 through 188k + 134 |
| G | 24 through 70 | 188k + 400 through 188k + 459 |

The program verifies both base cases k = 3, 4, all 188 combinations of parity and offset, and confirms discrepancies at all eight temporal phases on the exact B resonance r = 0. At every selected witness the later digit is still approaching, while P is already outgoing. Increase k by two and d by 194, and move the comparison forward by 376 ticks. P advances 47 periods. The other pulse moves two sites and its local time changes by −760 ticks, or −95 periods. Both displacements are (94,47). This translates the same differing update to every larger k of that parity. No other cells within either isolated word can affect that window, by the single-word separation proof.

### Every M ≥ 681

Divide M by 97. For remainder 0–20 or 24–70, take d = M and k one below the quotient. For 71–96 increase the quotient by one and use the equivalent negative remainder. This covers every remainder except 21–23. For those three use d = 2M and insert a zero addition in the middle. The new remainder is 42, 44 or 46, in the G band.

The middle word cannot affect the chosen window. By the [projection test](STREAMS.md), comparing the oldest P at digit zero with free lanes at any middle digit i ≥ 0 leaves only B and G. They require M−97i in [71,117] or [121,167]. Neither interval permits remainders 21–23. For active cells of the zero word the perpendicular projection (663,194) rules out contact at M ≥ 681. The verifier recomputes that bound directly. Since the chosen update sees only the two pulses, exact independent evolution cannot hold at both the witness time and the next tick.

At most **three additions** are needed in this range. The width used is at most 2M/97. Padding with higher zero digits preserves this witness, since the younger digit is still approaching and the low sum has finished. Thus for M ≥ 681, exact independence at width n for every batch requires M > 97n/2. The earlier sufficient spacing grows linearly too. Its coefficient is about 156.33 ticks per digit. The [later transition proof](UPDATES.md) tightens the leading coefficient for exact independent evolution to 469/3. The fastest period for correct final answers remains open.

### The 680 smaller periods

For each M choose the first multiple at least 388. Double that multiple only for residue 21–23. Use the same construction and fill every intervening word with zero additions. Because all additions have zero carry throughout, the predicted grids at t and t+1 can be assembled exactly from the isolated zero-digit evolution and the selected P and B pulses. The G clock is included by default.

For all 680 periods the raw rule applied to the predicted grid at t disagrees with the predicted grid at t+1. This handles any overlaps among intervening clocks. It proves a mismatch at some point without assuming the first departure occurs at the selected witness. These checks are separate from the direct end-to-end five-bit replay.
