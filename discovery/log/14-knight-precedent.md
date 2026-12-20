Question | Does an independent public cellular-automaton collection contain the exact Julian's Knight transition rule or an equivalent seed, transient or J orbit under any orientation? Any earlier matching trajectory weakens a novelty claim. Test the detection method on disguised positives.

Evidence | Replayed all 22,604 rows of [GlidINT](https://sim.zpsou.eu/interna242/~mamaral/gliders/GlidINT.txt), 130,352 listed phase steps. The server reported 1 September 2026 as the last modification. The [public forum](https://conwaylife.com/forums/viewtopic.php?p=232274) describes the fields as displacement, period, minimum population, lower and upper rules, pattern and identifier. SHA-256 is `f5a1ce877c5a455e9adf1b9105030f89b944fb632ad4b181e90722018c3eaab4`. This is a separate database. Its sources could overlap earlier collections.

Check | Scanned rule intervals and actually encountered transitions against all three MAP rules and the constraints shared by the 2³²-rule Knight family. Compared every replayed phase against rotations, reflections and translations of the short and long paths through their first repeat, the period-58 path and the first 60 puffer states. Recovered translated and rotated/reflected seed controls and the ordinary Life glider rule in row 1. Rejected an all-dead rule. In two records endpoint rules gave different paths, so the checker tried both. Each row had at least one verified return. The more limited [dense check](../glidint_flags.py) re-parsed the exceptional RLEs and used a second simulator.

Decision | No matching Knight rule, compatible rule family, seed, path or J speed appeared in this snapshot. Six ships travel at the axial mover's speed including ID 5578 with period 58 and displacement two. None matches the mover's phases. This rules out claiming its speed as new. The archive targets periodic spaceships and need not include precursors or puffers. The scan cannot exclude prior work elsewhere, or untested intermediate rules in inconsistent intervals.

Next | Check whether GlidINT has a newer snapshot or posted errata, then independently validate the two candidate rule corrections against another Hensel-to-MAP implementation before preparing any attribution request. No contact or submission has been made.

## Possible public catalog corrections

The six discrepancies below appeared in two simulators. They agree on the minimum across all listed ticks for the repeating path. Both simulators use the same Hensel class mapping. The candidate intervals for two records are obtained by fixing all queried classes and leaving every other class free. Their two proposed endpoints produce identical full trajectories.

| ID | Listed minimum | Replayed minimum | Result |
|---|---:|---:|---|
| 7622 | 8 | 10 | Rule B24/S0. The stored eight-step pattern repeats. |
| 8530 | 66 | 80 | The stored four-step pattern repeats. |
| 14214 | 468 | 498 | Published upper endpoint deviates at tick 16 and ends with 492 cells. Candidate range `B245-iq6-n/S` to `B23a456/S2n4w5-eijry6cn78`. |
| 15480 | 132 | 156 | The stored ten-step pattern repeats. |
| 18221 | 390 | 432 | Published lower endpoint deviates at tick 15 and ends with 440 cells. Candidate range `B245-i6-n/S` to `B24567c8/S3i4cw5acqy6n78`. |
| 19336 | 118 | 126 | The stored eighteen-step pattern repeats. |

Run `python discovery/glidint_check.py` then `python discovery/glidint_flags.py` from the project root. See the [exception list](../glidint_audit.csv). The snapshot is cached at `search/groups/GlidINT.txt`. The script checks its digest before analysis. All 19 existing discovery tests passed. No earlier oblique file was replayed.
