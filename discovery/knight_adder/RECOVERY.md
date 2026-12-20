# Julian’s Knight can recover from a collision

In the one-bit layout, add 1+0 followed by 0+0. Every data pulse and all twelve clock pulses are already on the grid. The control compares the joint evolution with the union of the two calculations evolved separately. Tick zero is the supplied file. These six cases start with separated inputs.

| Gap in ticks | Ticks with a different grid | Read tick | Final outcome |
|---|---|---|---|
| [80](recovery-80.rle) | 273–294 | 577 | Exact |
| [81](recovery-81.rle) | 274–288 | 578 | Exact |
| [82](recovery-82.rle) | 282–293 | 579 | Exact |
| [83](recovery-83.rle) | 286 through at least 596 | 580 | 16 extra and 10 missing cells |
| [84](recovery-84.rle) | None, despite six shared-window ticks | 581 | Exact |
| 480 | No shared window | 977 | Exact |

The first three runs return to the entire independent grid, including the unfinished second operation, after 22, 15 and 12 altered ticks. All clean answers remain exact through 16 more updates. This demonstrates recovery in specific interactions. It does not establish general error correction.

## The shortest universal one-bit interval

Require all launched pulses to be separated between words at tick zero, meaning no shared 3×3 update window. Use the original one-bit adder with two input bits, **zero external carry**, six clock pulses per word, and any finite number of words. Every permitted integer gap that works for every ordered list is either **120 or at least 168**. This refers to a constant gap within each list. It holds for exact trajectories and for exact final readout.

1. The [two-word census](recovery-census.csv) tries all 16 ordered input pairs at gaps 1–480. Of 7,680 trials, 6,344 pass the start condition. Among them 5,546 stay separate, 37 touch without changing a cell, ten change and recover, and 751 have incorrect final grids. Six of the ten recoveries have a nonempty answer. A blank result is counted only if no cells remain.
2. For each spacing below 168 except 120, either one pair violates the launch condition (104 spacings) or some separated pair gives the wrong final grid (62 spacings). A single bad pair suffices to exclude a period. This lower bound is conditional on the launch requirement.
3. At 120 only four ordered pairs have a shared window between ordinary launch and readout. In each case exactly one frame has such contact and its rule output agrees. At gaps 168 through 917 the union of all possible occupied positions has no cross-word window during this interval. The verifier stores possible times for each output center as integer bit sets. An old time t and a young time u at the same center give candidate gap t−u.
4. Later words in a long batch begin farther back along their approaches. For times before −29, the verifier projects the two incoming lanes to reject impossible gaps. In each remaining phase, going back eight ticks changes relative position by the velocity difference. Solving both integer coordinate bounds excludes every contact. After both words finish, the x offsets of the P and G lanes exclude contact indefinitely. For gaps ≥918 use the [general spacing proof](STREAMS.md) at one digit, where N is zero.
5. At 120 ticks, nonadjacent words are at least 240 ticks apart. Therefore a single update window can see at most two words, and those must be adjacent. The silent-pair checks imply exact joint evolution by induction. For larger permitted intervals the same argument applies without contact.

## Reproduce

Use Python 3.10+ with assertions enabled and Node.js for the tile simulations. In this directory run `python verify_recovery.py` for the direct grid comparison and `python recovery.py` for all gaps. The latter compares masks m and n in every possible shared window. If the MAP output on m OR n differs from the OR of the two outputs, the independent prediction must fail by that tick. A separate tile simulation checks the actual final state. The sixteen-tick extension is checked on every clean answer. The table treats input pairs as two-character strings.

Run `python one_bit_period.py` for the interval proof and `python stream_control.py` for a 17-word sequence containing all 16 ordered adjacencies. It reads exactly at ticks 2,417 and 3,185 for periods 120 and 168. At period 121 it misses 83 cells at tick 2,433. This result is specific to the supplied one-bit arrangement. The [many-bit result](UPDATES.md) has different timing constraints. No priority or official naming claim is made.
