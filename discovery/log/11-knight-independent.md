Question | Can an independent raw-MAP simulator find a smaller moving start, a third five-cell shape or a disconnected counterexample missed by the 2+3 contact search? Derive a spatial cutoff from full component envelopes and simulate without pruning on first contact. Check isolated-cell removal and the three raw RLE files.

Evidence | The [box enumeration](../knight_box.py) reads only the [J](../../julian/julian.rle), [short](../short.rle) and [long](../long.rle) patterns. It decodes their matching 512-bit MAP tables and runs an integer-row simulator. It recovered the period-eight knight displacement, the short and long orbit entries at ticks 2 and 9, J phases at ticks 6 and 13, and a short-seed symmetry at tick 7 of the long path.

Check | The 7×7 four-cell box has 46,921 translation classes before isolate removal and 7,344 after it. No mover occurs. The 9×9 five-cell box has 5,263,020 classes before removal and 305,922 after it. Full simulation of every retained start gives exactly the 16 orientations of the two seeds. The 51,870 connected and 7,480 later-contact outcomes match the original census. The remaining 246,572 never interact. Enlarging the boxes to 9×9 and 10×10 adds 7,200 and 124,560 retained starts respectively. Every added case stays separate and none moves.

Decision | The independent spatial bound supports both minimality and uniqueness for this exact rule and finite initial population. No counterexample survived. The result does not transfer to modified rules. It gives no historical priority for either shape.

Next | Seek independent review of the MAP convention, enumeration and proof statement. A useful local preparation would be to package the three raw patterns, script and expected counts with checksums for a reviewer. External sharing requires separate authorization.

## Why the smaller spatial bound works

Every zero- or one-live-cell neighborhood outputs zero, including a lone center. Removing all vertices with no neighbor at Chebyshev distance ≤2 therefore leaves the first update unchanged. A connected n-cell start has span at most 2(n−1) on either axis by a spanning tree. With no isolates the only remaining splits up to five cells are 2+2 and 2+3.

Evolve all connected pairs and triples in 3×3 and 5×5 boxes through extinction or the first exact repeat. All repeats have zero displacement. On each axis measure the distance toward the opposite side from either original extreme to any later occupied coordinate. The maxima are 2 for pairs and 4 for triples. These bounds include tick zero and persist through all cycles.

If both global extremes on an axis belong to one component, that span is at most four. Otherwise, at the first shared neighborhood the initial span cannot exceed the two reaches plus two. Before that tick each component evolves exactly as it would in isolation. Hence 2+2 requires span ≤6 and 2+3 requires span ≤8 on both axes. Outside these boxes no contact is possible. Two independent eventually stationary or extinct components cannot make a translating orbit.

The program orders points by x then y, fixes both minima at zero and checks the number of candidates against inclusion-exclusion on the two empty borders. It tests full trajectories before assessing contact. A separate paired-state check follows components until a shared neighborhood or a repeated pair of states, without imposing a last contact tick. The first-contact counts for 2+3 at ticks 1 through 7 are 6,028, 864, 208, 108, 168, 88 and 16. A cutoff at six would fail. The [test](../test_knight_box.py) includes an explicit tick-seven example and a distance-two counterexample to a narrower adjacency rule. It also compares isolate removal and the row update to a direct simulator on all 6,884 nonempty starts of size at most five in a 4×4 square.

## Reproduction

Run `python discovery/knight_box.py`, `python discovery/knight_box.py --stress` and `python -m unittest discover -s discovery -v`. All 19 tests passed. Both searches completed without triggering the 256-step guard. The implementation is independent of earlier simulator modules, but uses the same supplied rule, mathematical notion of a shared neighborhood and local computing environment. Human review remains outstanding.
