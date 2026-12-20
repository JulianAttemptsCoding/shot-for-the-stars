# What two Knights can build

In the original binary rule in [julian.rle](julian.rle), two approaching Knights can merge cleanly into a different moving object. A pair of fixed 2×2 blocks turns this reaction into a reusable AND gate. One additional clock Knight per input pair turns that gate into NAND. The constructions accept **any finite sequence of bit pairs**, one pair every 80 ticks. The input pattern supplies every clock pulse in advance.

This is a mathematical construction for review. It establishes neither historical priority nor a catalog entry. NAND by itself does not supply fan-out, routing, an autonomous clock or a proof of universal computation.

## Watch it

Load an RLE in a simulator supporting binary MAP rules, such as Golly. Use an unbounded square grid with simultaneous updates. Coordinates increase right and down. All witnesses use exactly the same 512-bit table. Translations in the files put the bounding box at the origin.

| Pattern | What to look for |
|---|---|
| [Two Knights](coast.rle) | They coast separately for 32 ticks. Their first altered state is tick 33. The entire pattern becomes the new axial ship at tick 45 and shifts two columns by tick 50. |
| [Contact](contact.rle) | The same collision, starting at the first shared 3×3 window. Axial entry at tick 13. |
| [Axial ship](axial.rle) | The five phases have 14, 9, 16, 18 and 7 cells. It moves two columns right per five ticks. |
| [Six cells](six.rle) | After one tick the pattern equals the axial ship shifted one column right. |
| [AND train](and-stream.rle) | Inputs 11, 10, 01, 00, 11 produce 1, 0, 0, 0, 1. Each 1 is an axial ship. |
| [NAND train](nand-stream.rle) | The same inputs produce 0, 1, 1, 1, 0. Each 1 is a Knight traveling one column right and two rows down per eight ticks. |

The files with a two-bit suffix contain individual tests. Each starts 16 ticks before the first data contact. Read the first stable output at tick **78**, then at 158, 238, 318 and 398 for the trains. Count the newly departing pulse in that slot. Earlier outputs remain visible farther away.

| Inputs | AND | NAND |
|---|---|---|
| 00 | [0](and-00.rle) | [1](nand-00.rle) |
| 01 | [0](and-01.rle) | [1](nand-01.rle) |
| 10 | [0](and-10.rle) | [1](nand-10.rle) |
| 11 | [1](and-11.rle) | [0](nand-11.rle) |

## Verify offline

Use standard Python 3.10 or newer, with assertions enabled, from this folder. No network or packages are needed.

1. `python check.py` independently reads the MAP table and checks the two trajectories, first interference, least periods and six-cell trigger.
2. `python prove.py` checks all eight truth-table entries, the separation proof below and every tick of both five-slot RLEs. It uses its own direct row-major simulation, independent of the search. As controls, omitting the absorbers leaves unwanted motion from a lone data signal, and omitting the reference pulse makes the 00 NAND case fail.
3. `python scatter.py` regenerates [scattering.csv](scattering.csv) and asserts that every free two-ship approach resolves.
4. `python six_census.py` regenerates [six_movers.csv](six_movers.csv). This is the longest check.

To regenerate the RLE examples, run `python witness.py` and `python gates.py`. The original `julian.rle` is an input. The optional `python design.py` searches for suitable absorbers and reference paths.

## Geometry and the repeated gate

Let A(t) be the upright J evolved for t ticks. Extend backwards by A(t+8) = A(t) + (2,1). The second data lane B(t) reflects A(t) by (x,y) ↦ (x,10−y). Either lane is absent when its input is 0. Their first shared neighborhood is at local time 0. The vertical gap for the preceding eight ticks is at least four rows and increases by two for every earlier block of eight. Thus the coasting phase can be as long as desired.

Put one 2×2 square at each of the top-left corners (15,11) and (15,−2). A lone data Knight disappears and both squares are fully restored at local tick 56. With both data Knights, tick 13 leaves the squares and the axial pattern shifted by (3,2). The isolated cell in the axial phase at tick 17 is four columns away from the other six. Its removal has no effect on the next state.

For NAND add R(t), obtained by swapping the coordinates in A(t+3) then shifting by (17,−10). It is identical to its unperturbed trajectory through every tick when an input is 0. When both inputs are 1 its first interference with the axial ship occurs at tick 52. Both are gone at tick 62. Every slot leaves exactly the two original squares and its prescribed output, with no other debris.

**Why the next slot works.** For each local tick 0 to 79, include the complete isolated gate state for the current word, the incoming pulses of all later words and the surviving outputs of earlier words. In each lane all noncurrent pulses are translates of the nearest one by nonnegative multiples of a known displacement.

| Lane | Shift to the next more distant pulse |
|---|---|
| Future A, B, reference | (−20,−10), (−20,10), (−10,−20) |
| Past AND or NAND output | (32,0) or (10,20) |

For any two of these families, the verifier finds a projection (x,y) ↦ ax+by with a,b in {−1,0,1}. The projected gap exceeds 2(|a|+|b|), and the two displacement vectors cannot decrease that gap. Within a lane the same check suffices for one pulse against all its successors by translation. The active gate has zero displacement in this test. Thus no 3×3 update ever observes two separate families. At local tick 80 the active state equals the original squares plus its outgoing pulse, and the next inputs reach local tick 0. Induction covers every finite word sequence. An 80-tick interval is sufficient. No minimum interval is claimed.

## Free encounters

Fix the first ship's direction by grid symmetry. A phase offset is needed modulo the greatest common divisor of the periods. In particular a Knight and an axial ship can both be in phase zero at some integer time since 8 and 5 are coprime. For each offset, consider every tick of one common period L. Enumerate all translations of the second ship that let a 3×3 window contain a cell from each ship at that tick.

Let d be the second displacement minus the first over L ticks. Distinct velocities give nonzero d. Two translation offsets r are equivalent under full-period time shifts exactly when their cross products with d agree and their dot products with d agree modulo d·d. Within each class the smallest dot product, then the earliest phase, gives the first possible contact. Parallel ships with identical velocity have no first approach from infinite separation. Permanently separated paths are excluded. The case key normalizes translation, all eight grid symmetries and interchange of inputs while preserving which cells belong to each ship.

| Outcome | Two Knights | Knight + axial | Two axial |
|---|---:|---:|---:|
| Empty | 433 | 383 | 79 |
| Fixed or oscillating only | 710 | 628 | 140 |
| One Knight alone | 49 | 39 | 0 |
| One axial ship alone | **1** | 2 | 5 |
| Freely passing pair | 95 | 85 | 7 |
| One ship and stationary or oscillating residue | 59 | 42 | 4 |
| **Total** | **1,347** | **1,179** | **235** |

The 95, 85 and 7 passing pairs match their free trajectories throughout. Every other approach resolves into the listed outcomes. No first encounter of two of these free ships produces more than two escaping ships. The count includes shared neighborhoods that leave both trajectories unchanged. It does not count artificially overlapping starts, preassembled parallel formations, stationary targets or three-body encounters.

In the table file J denotes a Knight, C the axial ship and S a finite stationary or oscillating residue. The first trajectory is A for JJ and JC, and the axial pattern for CC. The second is its designated type at phase offset q, transformed by g and shifted by (rx,ry). For g, bit 1 swaps coordinates, bit 2 negates x and bit 4 negates y, in that order. The phase coordinate t is first contact in the chosen common period. Result tick is measured from first contact. For separated components it is a certificate time, which need not be the first possible separation. The classifier accepts exact extinction, a translated repeat, or a decomposition into exact periodic components whose future paths are proved disjoint by relative drift. A cutoff or unfamiliar translation raises an error.


## The unique minimum axial trigger

**Exactly one shape of six cells ever evolves into the pure axial ship**, up to translation, rotation and reflection. Its coordinates are (0,0), (0,6), (2,1), (2,5), (3,2), (3,4). No bound on the initial spacing is assumed. The six-cell theorem concerns the original rule only.

1. Join cells at Chebyshev distance at most two. A disconnected singleton has no effect on the next state since all zero- and one-live-cell neighborhoods produce zero. Removing it reduces the question to a smaller population. Starting from one cell, adding one neighbor at a time generates every connected shape by spanning-tree order. Reduce by translation and square symmetry after each addition.
2. For two separate components simulate each independently. Collect the offsets at which a 3×3 window could see both at any subsequent tick. Stop at extinction of a component or repetition of the **absolute** pair of states. Subtract initial contacts. Outside the resulting list the components never interact, and all relevant smaller components have already been shown incapable of producing a moving ship by themselves. The smaller checks at populations 1 through 5 examine 1, 5, 31, 456 and 7,582 representatives respectively. Only two five-cell cases move, both on the Knight orbit.
3. For a 2+2+2 start at least one pair of the three components must be the first to interact. Combine those four **initial** cells using the pair procedure. Place the last pair by applying that same procedure to the four-cell trajectory and the final pair. This covers simultaneous first contacts and later secondary interactions. A third component that never reaches the other two cannot help create the axial ship.
4. Simulate each retained start as one state, including all its component interactions. The classifier uses the same recurrence and future-separation checks as the scattering table. Every retained case is resolved.

| Initial components | Tested | Empty | Stationary or oscillating | Pure Knight | Knight + residue | Axial |
|---|---:|---:|---:|---:|---:|---:|
| Connected | 118,157 | 64,631 | 53,478 | 46 | 1 | 1 |
| 4+2 | 19,820 | 7,740 | 12,073 | 7 | 0 | 0 |
| 3+3 | 10,275 | 4,332 | 5,943 | 0 | 0 | 0 |
| 2+2+2 | 1,105 | 313 | 792 | 0 | 0 | 0 |
| **Total** | **149,357** | **77,016** | **72,286** | **53** | **1** | **1** |

This table counts starts retained after excluding isolated cells and noninteracting groups. The pure Knight column therefore omits arbitrarily distant isolated additions to a five-cell Knight seed. Neither exclusion can hide an axial trigger.
