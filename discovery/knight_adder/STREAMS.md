# Julian’s Knight can add a stream of numbers

Choose a width n ≥ 1. Choose **any finite list** of pairs of unsigned n-bit integers. Load every bit and all six clocks per digit per addition at once, each as a complete Knight. With the spacing below, one evolution of the original binary rule leaves exactly the pulses encoding every n+1-bit answer. No bits or clocks are inserted while it runs. This extends the [single addition](INDEPENDENT.md) to successive additions in the same spatial layout.

## Why the obvious timing fails

The 480-tick spacing succeeds at widths one and two for all finite lists. It also succeeds on some longer words. At five bits the pair of additions 0+0 then 31+1 gives 0 then 32. Change just the inputs to 1+0 then 0+16, and the result has **six extra and 25 missing live cells**. With six bits, 63+1 then 0+0 leaves 36 extra and 14 missing. Even three identical three-bit additions of 0+0 leave **24 cells** on what should be an empty grid. In that example the first and third sets of clocks interfere.

The table counts updates from the supplied RLE, with the first bit scheduled to activate at file tick 29. The first deviation compares the whole grid with a union of separately evolved additions. The last column compares the actual cells with every expected output pulse at readout, including empty space.

| Starting grid | Width | Gap | First deviation | Read tick | Result |
|---|---:|---:|---:|---:|---|
| [Three zeros, failure](stream-three-zero-fail.rle) | 3 | 480 | 475 | 2,399 | 24 extra cells |
| [Same zeros](stream-three-zero.rle) | 3 | 1,063 | — | 3,565 | Empty |
| [Two additions, failure](stream-two-fail.rle) | 5 | 480 | 861 | 2,861 | 6 extra, 25 missing |
| [Same inputs](stream-two.rle) | 5 | 1,063 | — | 3,444 | 1, 16 |
| [Carry, zero, mixed](stream-carry-zero-mixed.rle) | 6 | 1,063 | — | 4,978 | 64, 0, 87 |

## Choosing a sufficient period M

Write N = n−1. For n ≤ 2 use 480. Otherwise start at

    B = max(918, 95 + floor(469 N / 3))

and take the first integer M ≥ B passing both tests. All ranges include their endpoints.

- For m = 1, 2, the remainder of mM modulo 359 must be outside 180 through 329.
- For m = 1, 2, 3, the remainder of mM modulo 567 must be outside both 269 through 315 and 376 through 422.

Testing one full period of 359 × 567 = 203,553 residues gives 38,794 allowed residues and a largest cyclic gap of 322. At most 321 ticks are added to B. Widths 3–7 can use 1,063 ticks. Widths 8, 16 and 64 can use 1,242, 2,499 and 10,081. This is a **sufficient construction**. Smaller periods may work. A larger arbitrary period can hit a forbidden interval, so use the test. If an interval guaranteed safe under every further increase is preferable, max(B, 567 N) suffices for any width.

For word j starting at zero, take the input in the single-word formula at time −29−jM. The time for digit i within this word at file tick f is f−29−jM−471i. Its origin is iS with S = (142,−24). A batch of L words reads after 497+471N+(L−1)M updates. Earlier results keep travelling. Read the P lane of each digit and the G lane of the highest digit at their current phases. The independent decoder rejects partial patterns and stray cells.

## Proof of noninterference

A 3×3 update window could see two different words only if two occupied cells have Chebyshev distance ≤ 2. We exclude this for every pair of words at every time. The rule has a quiescent background. Hence evolution distributes over this union by induction on the number of updates.

The [independent proof](INDEPENDENT.md) represents each isolated addition by the following sets. At digit i with local time t < 0 there are only incoming lanes A, B, D, E, H, P, F, G, with A and B optional. At 0 ≤ t < 471, take the union of the eight possible single-digit evolutions, including either value for the incoming carry. For t ≥ 471 only a possible sum P remains at each site, with a possible G at the final site. Earlier carries are already incorporated into the active digit. The union over inputs is a bound on positions, never a grid we evolve as one case.

### Comparing two cells

For an older digit i and a younger digit j set k = j−i, so |k| ≤ N. Let d = mM, m ≥ 1. Their local times are t and t−d−471k. The four displacements per eight ticks are

| Group | Lanes | Velocity v | Scaled horizontal offset | Horizontal stride |
|---|---|---|---:|---:|
| U | A E P | (2, 1) | −194 to 24 | 194 |
| V | B G | (2, −1) | −6 to 124 | 194 |
| W | D H | (1, 2) | 114 to 242 | 665 |
| F | F | (−1, 2) | 1510 to 1549 | 1607 |

For a lane with velocity v define offsets e = 8p−vt over its eight phases, using local positions p. Its stride is R(v) = 8S−471v. In units of one eighth cell the older position minus the younger is

    (v−w)t + d w − k R(w) + e_old − e_young.

For different velocities use h = v+w as in the [fanout argument](../knight_fanout/copygate.py). Their equal squared speeds imply q = h·v = h·w > 0. For equal velocities use a vector perpendicular to R(v), choosing its sign to make q positive. This removes all site dependence in the equal-velocity case. A contact requires

    min(h·e_young) − max(h·e_old) − 16 ‖h‖₁
       ≤ q d − k h·R(w) ≤
    max(h·e_young) − min(h·e_old) + 16 ‖h‖₁.

The factor 16 is two cells in scaled coordinates. All bounds below follow by finite enumeration of these offsets in [stream_bound.py](stream_bound.py).

### When a digit is active

A transient need not move at constant velocity. Use the other cell's velocity for both offsets and include every occupied transient position at times 0 to 470. The perpendicular projection then cancels the site difference. The entries are the first integer gaps that guarantee separation by that projection.

| Chosen velocity | Older active | Younger active | Both active |
|---|---:|---:|---:|
| F | 509 | 376 | 824 |
| W | 141 | 542 | 632 |
| V | 307 | 918 | 1077 |
| U | 114 | 681 | 681 |

For two active digits we can choose W. Thus d ≥ 918 covers every comparison involving an active digit.

### When both cells travel freely

Use the older group first. For all widths d ≥ B implies d ≥ 97N+168. The first three N suffice to check the intercept since 469/3 > 97.

1. Equal velocities require d ≤ 148 for a contact. UV and VU require d ≤ 97k+167. UW and WU require d ≤ −469k/3+94. Each contradicts d ≥ B.
2. VW and WV require d < 861k/5+73 and d < 861k/5+196 respectively. Both require k > 0. An older V here must be incoming because only a terminal digit can send a free outgoing G. W is always incoming. Thus t < 0. In VW the scaled horizontal difference is at most t+d−665k+10 < −16. In WV it is at least −t+2d−194k−10 > 16.
3. VF and FV require d ≤ 473k+814, so k > 0. In VF the older V is again incoming. The horizontal difference is at most 3t−d−1607k+124−1510 < −16. In FV the older F is incoming, and the difference is at least −3t+2d−194k+1510−124 > 16.
4. FU and FW require d ≤ −359k+179 and d ≤ −567k+298 respectively, so k < 0. An incoming F at t < 0 lies to the right of the younger cell by at least 1510−242 scaled units, since the younger horizontal velocity and stride are both positive.
5. UF requires d+359k in [−179,−30]. WF requires d+567k in [−298,−252] or [−191,−145]. These give exactly the forbidden residue bands above as conservative exclusions. For m ≥ 3 in UF and m ≥ 4 in WF, d already exceeds 359N and 567N respectively. The same argument covers every d ≥ max(B,567N) with no residue test.

### Why 480 is safe at widths one and two

For nonadjacent words d ≥ 960 and N ≤ 1, so the last unconditional bound applies. For adjacent words d = 480, k ∈ {−1,0,1} and D = 480+471k > 0. Over 0 ≤ t < 471+D the verifier checks all 2,853 combinations of k and t directly using the envelopes. Outside this interval both digits are free. The projection leaves only (F,A,−1), (F,E,−1), (F,G,1) and (G,F,1). Each has horizontal separation greater than 16 scaled units at zero and increasing backwards in time. All require F, which cannot survive past activation. This completes the proof for finite lists of any length.

## Replay and scope

From this directory run `python independent.py`, `python stream_bound.py` and `python word_stream.py` with Python 3.10+ and assertions enabled. The last program reads the supplied RLEs, checks their rule and positions, evolves the grid, and verifies successful outputs through 16 extra ticks. The three-zero failure uses the separate raw MAP update. The script exports the patterns again only with `--emit`. The code exposes `compile_batch`, `decode_batch` and `spacing`.

The proof assumes exact placement, synchronous updates and the original unbounded rule. It supplies finite clock trains. It establishes neither a minimum gap nor an autonomous clock. Historical priority and external review are open.
