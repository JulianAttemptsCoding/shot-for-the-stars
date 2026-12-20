# Julian’s Knight · sharp timing for independent evolution

**20 December 2026 · local, AI-assisted calculation for review**

Consider the [adder](README.md) on the infinite square grid with all input and clock pulses supplied at launch. Call a spacing exact if, for every finite list of unsigned n-bit additions, the simultaneous live grid at **every tick** is exactly the union of the grids obtained by evolving the additions separately. The result concerns this particular arrangement. No general impossibility for other adders follows.

## Result

Write N = n−1. For n ≥ 14, the least positive integer spacing M with that property satisfies

    (469N−212)/3 < M ≤ max(918, 95+floor(469N/3)) + 321.

Thus the leading coefficient is **469/3 ticks per added digit**. The earlier [geometric bound](SLOPE.md) concerned whether two signals ever enter one update window. Here the rule actually produces at least one different cell. The [safe construction](STREAMS.md) supplies the upper bound. This does not settle how fast one can run if only the final answer matters.

## Finite test of actual readout

The [first table](batch-readouts.csv) records five additions at each integer gap from 469 through 937, selected by the earlier [geometric witnesses](separation-witnesses.csv). The fourth word is 2^i + 0 when the selected older lane is A. Every other operand is zero. The width is i+1. All six clock pulses per bit per addition are present. The tests compare every final cell with the expected grid. A missing cell or any leftover cell fails the test.

- Of the 469 original examples, 466 had a wrong final grid. Two of those, 936 and 937, already shared an update window at launch. The other 464 failures began with fully separate inputs. None had duplicate cells at launch.
- Three four-bit all-zero examples at 556, 557 and 558 finished cleanly. Separate step-by-step checks found no discrepancy through readout. Sharing a window alone does not establish a bad update.
- In a follow-up chosen after inspecting those results, use four bits and 8+0 in the fourth word, leaving all other operands zero. All five exceptions then give failures from separated starts. This establishes **at least one failed batch at each of the 469 periods**, for some width from four to seven. The interval is one finite sweep. The final grid results cannot be extrapolated by translating one local transition.

| Spacing | Extra cells | Missing cells |
|---:|---:|---:|
| 556 | 10 | 11 |
| 557 | 10 | 9 |
| 558 | 38 | 9 |
| 936 | 61 | 14 |
| 937 | 23 | 9 |

At 469 ticks, the same four-bit example first departs from the independent grids after 88 file updates. After 3,786 updates there are 101 extra and nine missing cells. Using 1,063 instead gives the exact output 0, 0, 0, 8, 0 after 6,162 updates. The later local witness at file tick 542 certifies an inconsistency in the independent prediction. It need not be the first discrepancy of the simultaneous evolution.

As a sensitivity check, fixing six bits and the fourth input at 32+0 throughout the scan gives 465 failures and four clean answers at 897, 898, 899 and 903. Fifty starts share windows in this secondary experiment. These are designed cases, so no population frequency can be inferred.

## From a geometric witness to a changed transition

On the original 469 selected frames, 139 had a changed update at the specified center. Another 210 changed elsewhere in the selected interaction. Eight changed only elsewhere in the grid. In 112 cases the entire predicted next grid matched. This falsifies the shortcut of treating every geometric witness as an altered update.

[The verifier](window_update.py) searches the possible times and lane choices again. Each row of the [new table](update-witnesses.csv) describes a specific differing output. Let d be the spacing, i the fourth word's selected digit and t its local time. The younger clock in word five has local time z = t+471i−d at digit zero. Both are still incoming. A, E or P has displacement (2,1) per eight ticks and D or H has (1,2). If A is selected, add its data pulse. Otherwise all five words are zero. The file tick is 29+3d+471i+t.

At each selected time the verifier assembles the five full isolated grids with their preceding clocks. It applies the rule to the union once and compares with the predicted union one tick later. At the recorded center they differ. Therefore exact evolution fails by the next tick, even if it had already diverged earlier. The minimum selected file tick is 486. At the same file tick with a certified safe spacing every full-grid comparison succeeds.

## Extending the discrepancy

The 469 base cases have d from 469 through 937, i ≤ 6 and 469i−3d ≤ 212. Increase d by 469 and i by three. Decrease t by 2464 and z by 1520. Both pulses translate by (−190,−380), the local phases repeat, and the file tick increases by 356. The two selected pulses therefore produce the same discrepancy in the translated window.

The other cells of words four and five cannot affect that window by the [single-word separation proof](INDEPENDENT.md). To check the three preceding zero words, let l = 1, 2 or 3 count spacings before word four. Their elapsed times are T = t+471i+l d. At any unactivated digit j ≥ 0, the scaled horizontal position of a free clock with velocity v is at least

    v_x T + j(1136−471v_x) + min(e_x),

where e is the eight-phase offset in the [stream proof](STREAMS.md). The site coefficient is positive. Taking j = 0, the lower bound exceeds eight times the witness center's x coordinate by at least 112 in all base cases. Only eight units are needed for exclusion. At each extension this difference increases by v_x(−1051+469l)+1520, positive for every clock. Active zero digits have local x ≥ −24, also strictly to the right, and completed zero digits emit nothing. Padding with higher zero digits preserves the discrepancy. This proves the obstruction whenever d ≥ 469 and 3d ≤ 469N−212.

For periods 1 through 468 the verifier starts from the [earlier full-grid counterexamples](LIMIT.md). They use at most 14 digits. Every extra higher digit is still incoming at the selected time. For a changed center x the positive site stride bounds the last extra digit that can reach x+1. The verifier checks every such digit in every word directly and finds a changed center untouched by any extension. Thus all these periods fail at every width at least 14. This completes the lower bound.

## Reproduce

Run `python window_update.py` with Python 3.10+ and assertions enabled. The full proof uses two independently implemented rule updates. It reads the original witness table and checks the improved one. No network access is required.

The readout sweep is separate. Run `python batch_readout.py --fixed` with Node.js installed. The [tile engine](batch_tiles.js) evaluates every possible 4×4 binary block to obtain the four middle outputs, then alternates the alignment on successive ticks. It halts with an error on any capacity or coordinate overflow. It uses no wrapping. The test first compares 33 seeded whole-grid evolutions with the direct rule implementation. Seven safe-spacing controls cover all initial width and data choices in the first table. The verifier compares the original CSV byte for byte after normalizing line endings. Use `--quick` for the controls only or `--emit` explicitly to regenerate a table.

The search is reproducible. Priority, independent human verification and any community use of the name remain open.
