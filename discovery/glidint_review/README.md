# Six reproducible discrepancies in GlidINT

Prepared for Julian · 18 December 2026 UTC · AI-assisted analysis for independent review

The public [GlidINT file](https://sim.zpsou.eu/interna242/~mamaral/gliders/GlidINT.txt) lists a minimum population and a range of rules for each spaceship. In six records the starting pattern returns translated, but every phase of that orbit has more live cells than the listed minimum. Two rule endpoints also fail to reproduce the ship. These tests concern the stored patterns. A different pattern at the listed speed could be smaller.

| Entry | Period | Listed minimum | Replayed minimum | Extra finding |
|---:|---:|---:|---:|---|
| 7622 | 8 | 8 | 10 | The eight phase counts are 10, 17, 12, 25, 12, 21, 12, 24. |
| 8530 | 4 | 66 | 80 | Both published endpoints work. |
| 14214 | 17 | 468 | 498 | The upper endpoint deviates at tick 16, ending with 492 cells. |
| 15480 | 10 | 132 | 156 | Both published endpoints work. |
| 18221 | 19 | 390 | 432 | The lower endpoint deviates at tick 15, ending with 440 cells. |
| 19336 | 18 | 118 | 126 | Both published endpoints work. |

For 14214 remove S5i from the upper endpoint. For 18221 the exact range supporting the returning trajectory is `B245-i6-n/S` to `B24567c8/S3i4cw5acqy6n78`. Both proposed endpoint pairs reproduce every phase. The fixed outputs are exactly those consulted along the trajectory, including the empty neighborhood. Every rule between the endpoints therefore reproduces the same steps by induction.

## Reproduce

Use Python 3.10 or newer from this directory. The first command downloads two public inputs to a local data directory. The scripts check SHA-256 hashes before using them. They require no package installations. For an offline repeat, omit the download flag and reuse the inputs.

```text
python verify.py --download
python intervals.py
```

Compare the first command's output with [results.csv](results.csv). The checker reads the 512 neighborhood labels from [python-lifelib 2.5.6](https://pypi.org/project/python-lifelib/2.5.6/) without executing the package. It decodes the RLE into a finite set on an unbounded grid, counts all phases, checks the least return and compares the full translated sets. A standard Life glider and an all-dead rule serve as controls. The stored patterns here travel vertically, so the measured displacement components may be swapped relative to the catalog's speed convention.

[intervals.csv](intervals.csv) lists 29 inputs flagged in the 22,604-row scan. Toggle each named transition on the respective published endpoint. The second command tests those changes independently. In 23 additional entries the published intervals work but constrain transitions the trajectory never uses. A deliberately restricted range is valid. Those 23 are excluded from the discrepancy count.

## Scope and credit

The server reported a last modification date of 1 September 2026. On 18 December UTC a conditional request returned HTTP 304. The database [discussion](https://conwaylife.com/forums/viewtopic.php?t=7319) describes its intended format. The checks do not establish priority or confirm maintainer acceptance. The checker rejects changed snapshots and makes no submissions. Credit for the original ships belongs to their contributors.
