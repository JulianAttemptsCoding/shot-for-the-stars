# Julian’s Knight · an offline mathematical check

This packet checks a claim about a particular binary cellular automaton on the infinite square grid. Each tick updates all sites simultaneously from the center and its eight neighbors. Rotations and reflections of a neighborhood have the same output. All five input patterns are here. No network, packages, or files outside this folder are required.

## Result and limits

For the exact rule in `julian.rle`, five initially live cells are necessary and sufficient for eventual motion. Up to translation, rotation and reflection, exactly two five-cell seeds work. “Motion” means a nonempty finite state repeats after a positive number of ticks with a nonzero translation. The result allows arbitrarily distant starting cells. It excludes gliders accompanied by permanent unrelated debris unless the entire pattern repeats under the same shift.

The two four-cell examples use **different modified rules**. Each rule also admits both original five-cell paths. One leaves an infinite trail of bounded oscillators and the other produces a moving pattern. Their exact histories cannot occur under the same isotropic rule.

The name is a working label. These are AI-assisted calculations for independent review. No historical priority or catalog acceptance is claimed. A short-seed geometry and the axial speed already have precedents. A search of the 1 September 2026 snapshot of [GlidINT](https://sim.zpsou.eu/interna242/~mamaral/gliders/GlidINT.txt) did not match the J orbit. That survey need not include earlier precursors or growing patterns.

## Reproduce

Use standard Python 3.10 or newer in this folder. Assertions must be enabled. Run `python verify.py` for the short certificates and `python census.py` for all of them plus the finite census. The latter ends with `PASS`. Compare against `expected.txt` and check file hashes using `SHA256SUMS`. For a first check by hand, start with the two diagrams below. Each # is live.

~~~text
short    long
##       #..
#.       ...
.#       #..
..       ...
.#       ..#
         .#.
         ...
         .#.
~~~

The two inputs have the same 512-bit MAP table as `julian.rle`. Read bits in increasing neighborhood index. The neighborhood is a 9-bit integer in row order, with the top left worth 256, center 16 and bottom right 1. The last four Base64 padding bits are zero. Coordinates increase right and down. The short and long seeds join the orbit at ticks 2 and 9 and show the J at 6 and 13. The long seed reaches a symmetry of the short one at tick 7. The displayed J shifts (2,1) every eight ticks.

## Why a finite search suffices

1. Join two cells if both coordinate differences are at most two in magnitude. Exactly then can a 3×3 window see both. Here all zero- and one-live-cell inputs die. Removing an isolated cell leaves the next state unchanged.
2. Growing from one point by every allowed edge generates all connected sets by spanning-tree order. Normalize translations after each addition. The code checks the 1, 5 and 31 symmetry classes through population three. It branches at each unknown output of the family preserving both seed histories. All branches die or repeat at fixed coordinates, including under the original rule.
3. Without an isolated point, the only disconnected starts still needed are 2+2 and 2+3. Evolve the components individually until a death or an exact repeated pair of states. At each tick collect all relative offsets letting one window see a cell from each component. Remove offsets already joined initially. Every possible first interaction is on that list, since both components evolve independently until then. Any omitted pair stays separate and cannot translate indefinitely.
4. Under the original rule this gives 2,974 connected and 158 later-contact four-cell starts, then 51,870 and 7,480 five-cell starts before symmetry reduction. Simulate one representative of each symmetry class through extinction or a translated repeat. No four-cell mover survives. The only moving five-cell starts are the eight orientations of each supplied seed, all connected. Every limit in the code aborts on failure. No unresolved start is counted as stationary.

## A four-cell growth proof

Let S(t) start from `puffer36.rle`. Write H(j) = S(24+j), D for a shift of (12,0), and T(j) for the evolution from the eight cells (0,0), (0,2), (0,4), (2,−2), (2,6), (4,0), (4,2), (4,4).

Direct updates give H(36) = T(0) ∪ D H(0). The tile T has least period four. At each phase 0 through 35, the horizontal distance between the rightmost site of T and the leftmost of D H is at least four. The corresponding minimum for adjacent copies of T is also four. No update can see two components. The rule keeps empty space empty.

By induction at tick 24 + 36n + j, for 0 ≤ j < 36, the state is n tiles T(j) at offsets 0, 12, …, 12(n−1) plus H(j) shifted by 12n. Each new block returns the old tiles to phase zero and adds one tile. At tick 24 + 36n population is exactly **12 + 8n**. Thus a bounded periodic whole-pattern description is impossible. In contrast, `mover58.rle` shifts by (0,−2) from tick 1 to 59, with all first 59 translation classes distinct.

## Exact history counts

There are 102 neighborhood classes under the eight square symmetries. Preserving the J alone fixes 58. Preserving both original paths fixes 70. Each observed input fixes exactly one output. Changing it breaks the specified history at its first use. Conversely all unused classes are independent. The tile proof and the repeated mover states ensure no new constraints appear later. Each tile neighborhood actually occurs once a tile is separated from the head.

| Required exact history | Alone | Also J | Also both original seed paths |
|---|---:|---:|---:|
| Four-cell growth | 2²⁷ | 2¹⁴ | 2¹³ |
| Four-cell mover | 2¹⁷ | 2¹¹ | 2⁸ |

Take the smallest integer representative of each neighborhood under square symmetries. Representatives **94, 118, 171 and 383** must all output one for the growth path and zero for the moving path. This excludes coexistence of those exact histories. Other trajectories or other seeds could coexist. Neither the counts nor this incompatibility establishes a first discovery.
