Question | Can any of the 133 open branches at the five-enabled-output search limit produce additional moving or J routes, and if so do they cover any rules missing from the old union? Require a repeat up to nonzero translation, replay it independently, and check coverage against the old cubes.

Evidence | The [continuation table](../knight_leaves.csv) has 134 leaves from 133 original branches. One parent split. There are 44 extinctions, 88 eventual repeats with zero translation, one period-58 spaceship and one unbounded puffer. Neither exceptional leaf reaches J. The puffer has a finite growth proof below. Both examples use modifications of the original rule that preserve the two five-cell trajectories.

Check | Recomputed all 39 old movers, recovered the original 133 cutoff states and checked the number of rule assignments at each split with at most five enabled free outputs. Replayed both exceptional paths by scanning the full padded rectangle, requiring every queried class to be fixed and comparing with a separate simulator with all unqueried outputs flipped. Checked the exported RLE shapes and every MAP bit. The 58-step repeat has no earlier repeat even up to translation. Counting by recursive bit splits and inclusion-exclusion agrees with direct enumeration of the 256 rules on the new path, of which 112 have no previous moving witness.

Decision | The lower bound on rules with a four-cell moving witness increases from 1,380,843,062 to 1,380,843,174. The bound of 1,279,985,856 reaching J stays unchanged. The puffer is a separate result. The size-three and smaller checks in [test_light.py](../test_light.py) establish four as the minimum population for unbounded growth in the family. Larger enabled-output searches could add more witnesses. This was a local run without a historical priority search. No first-discovery claim.

Next | Compare both MAP rules and the period-58 orbit and period-four oscillator shapes against public isotropic-rule spaceship and puffer records, allowing rotations, reflections, phase shifts and different rules producing the same trajectory. Preserve any earlier record separately from the family-wide proof.

## Finite growth certificate

Use coordinates increasing right and down. For the [puffer](../puffer36.rle), enable B3r, B5c, S4q, S4w and S7e. The sequence consults 19 of the 32 free outputs, including all five enabled ones. The other 13 can vary arbitrarily, giving 2¹³ = 8,192 compatible rules. The free-output mask and enabled mask in the table are 1307265631 and 1086325252. The [rule construction](../family_search.py) fixes the ordering.

Write S(t) for the pattern at tick t starting from {(0,0),(0,4),(1,1),(1,3)}. Write D for translation 12 cells right. Set H(j) = S(24+j). Let T(0) = {(0,0),(0,2),(0,4),(2,−2),(2,6),(4,0),(4,2),(4,4)} and let T(j) evolve alone.

The checks give H(36) = T(0) ∪ D H(0). The isolated tile T has least period four. For each 0 ≤ j < 36 the leftmost x-coordinate of D H(j) exceeds the rightmost x-coordinate of T(j) by at least four. Adjacent copies of T(j) spaced 12 cells apart also have a gap of at least three in x-coordinates. No radius-one neighborhood can touch two of these components. Empty space stays empty.

Consequently, at tick 24 + 36n + j the pattern consists of n tiles T(j) at offsets 0, 12, …, 12(n−1) and one H(j) at offset 12n. This holds initially for n = 0. The separation checks give each step within a block, and at its end the old tiles return to phase zero while H(36) supplies one new tile and the translated head. This proves the formula by induction. In particular the population at tick 24 + 36n is 12 + 8n, ruling out any eventual whole-pattern repeat up to translation.

## Moving witness and reproduction

The [other seed](../mover58.rle) has cells {(0,0),(1,1),(1,4),(2,3)}. Enable B3r, B4k, B4w, B6n and S4k. With mask 4009277431 and enabled mask 1052836 the trajectory fixes 24 free outputs. S(59) equals S(1) shifted by (0,−2). Its first 59 shapes are distinct after translation normalization.

From the repository root run `python discovery/knight_resume.py` using the existing `discovery/more_paths.csv`, then `python -m unittest discover -s discovery -v`. The continuation caps each trace at 512 ticks or a population above 512. The finite certificate handles the only trace still open at that cap. This check shares the encoded rule and symmetry classes with the original enumeration.
