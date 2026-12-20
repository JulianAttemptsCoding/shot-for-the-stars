# One three-cell shape, four different outcomes

Research for Julian · 19 December 2026 · independent review invited

Start with live cells at (0,0), (0,2), (1,3). Assume binary synchronous 3×3 updates invariant under square rotations and reflections. Require the original moving J to keep its eight exact steps, and require isolated cells to die (S0 off). These constraints leave 43 of the 102 symmetry classes free. All 43 are off in the base MAP. Each change turns on one class. The rule stays constant during a run.

**Only one three-cell shape can ever enter this J orbit in this family**, up to grid symmetry and translation. The fastest possible entry is 16 ticks. The fewest class changes is nine, attained by a single rule, which takes 33 ticks. Keeping an isolated cell alive instead permits a [six-tick route](../knight_three/README.md). These results refer to the specified J trajectory. In the original unmodified rule the minimum is [five cells](../knight_review/README.md).

| Class changes allowed | First entry, any J phase | First J silhouette for example | Witness |
|---|---:|---:|---|
| 0–8 | Impossible | — | All branches resolved |
| 9 | 33 | 37 | [minimum9.rle](minimum9.rle) |
| 10–11 | 16 | 20 | [fast10.rle](fast10.rle) |
| 12–43 | 16 | 20 | [fast12.rle](fast12.rle) also works |

There are exactly two histories through the first entry at tick 16. Each reads 19 of the 43 free classes, leaving 24 arbitrary. The two histories conflict, for example on class 123. Together they account for **33,554,432 rules**, one in 262,144 of this family. The nine-change example uses 41, 78, 99, 115, 119, 124, 171, 255 and 511. Number neighborhoods by the minimum row-major binary integer over the eight grid symmetries.

## Why the search ends

An isolated singleton dies without producing births. A pair retains at least half-turn symmetry, which none of the J phases has. Thus each viable triple is connected by links of Chebyshev distance at most two. Such a triple fits a 5 by 5 box. There are 88 box shapes and 31 connected shapes, including symmetric ones. For 30 of the 31, every possible rule produces either a symmetric state or fewer than three cells. These are permanent exclusions even if population later grows. The remaining shape is shown above.

For that shape, assign a class only when some cell queries it. Each assignment on a branch is fixed forever. Count all permitted assignments of the untouched classes at a terminal branch. Verify that these counts sum to the complete rule budget for each search. Exact repeat up to translation excludes future entry on a path with no previous entry. For the fastest bound it suffices to reach tick 16. For the minimum-change bound the search covers all 748,350,372 rules with at most nine changes **without a time cutoff**. The one unbounded branch has the finite proof below. Guards must fail the test on any other unfinished case.

## Two alternative outcomes at nine changes

* [loop308.rle](loop308.rle) reaches an oscillator at tick 2. At tick 310 it occupies the identical coordinates. All 310 states through tick 309 are distinct even up to translation. Peak population is 20. Eight unread classes leave 256 rules preserving that history, of which one uses nine changes.
* [trail82.rle](trail82.rle) grows indefinitely. At every tick 42 + 82n, population is exactly **14 + 12n**. Each cycle adds two stationary 2 by 3 rectangles. Six unread classes leave 64 rules preserving this history with S0 off.

Write S(t) for the live cells, D for translation by (−7,+7), and T for the two rectangles. Direct computation gives S(124) = T ∪ D S(42). T is stationary. Across ticks 42 through 123, T stays more than two grid units in Chebyshev distance from every D S(t). T and D T are four units apart. Further copies are separated in x alone. No 3×3 window can see two parts simultaneously, so translation invariance and induction give S(t+82) = T ∪ D S(t) for all t ≥ 42. The same identity from tick 4 through 41 is tested directly. The separation argument would fail at ticks 34 and 41, where a shared window is possible. The computed prefix never equals J, and after that even the smallest phase plus one tile exceeds the J orbit's maximum population.

## Reproduce

From the project or packet root, run the following with Python 3.10 or later. No network or third-party packages are required. Leave assertions enabled.

~~~text
python knight_isolation/census.py
python knight_isolation/check.py --full
~~~

In the project first change into `discovery`. The first program scatters bits from live cells, branches over sets of classes and handles the trail by induction. The other uses the neighboring `knight_three/verify.py` decoder to gather rectangular windows, tries one unknown class at a time, includes all 88 shapes and checks the optimum through 16 and 33, plus all time at eight changes. It verifies both unusual witnesses independently. The all-time uniqueness at nine changes comes from the first enumeration with the separately verified growth certificate. The programs share the supplied base MAP and problem definition.

**Priority is open.** Three-cell puffers already appear in a [2022 discussion of small isotropic patterns](https://conwaylife.com/forums/viewtopic.php?t=5830). The specific contribution under review is the conditional classification, exact counts and finite certificates for this J-preserving family. No assertion is made about a record across all rules.
