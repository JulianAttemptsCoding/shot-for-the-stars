# Julian's Knight

16 December 2026 | AI-assisted mathematical construction for Julian | Working name

[Open the interactive demonstration](knight.html) or import [the pattern and exact rule](julian.rle) in [Golly](https://golly.sourceforge.io/Help/Algorithms/QuickLife.html).

A nine-cell letter J reforms two cells to the right and one cell down after eight synchronous updates. It repeats forever because the update rule has no dependence on absolute position or time. The population by phase is 9, 10, 11, 9, 9, 10, 14, 9. No earlier phase is a translation of the initial J.

~~~text
JJJJ
..J.
..J.
J.J.
.J..
~~~

## A constrained uniqueness result

Use the infinite square grid with two states. The next state of a cell depends only on the 3 by 3 block centered on it. Require invariance under all eight square symmetries, including reflections. Every block with fewer than two live cells, counting the center, must map to dead. All other neighborhood classes are free. The 512 blocks form 102 symmetry classes.

Fix the seed above, top left at (0,0), with coordinates increasing right and down. For a proposed period p, confine generation t to the 4 by 5 rectangle whose top left is (floor(2t/p), floor(t/p)). At t=p require exactly the seed translated by (2,1).

* The shortest feasible period is 8. A one-step displacement of two columns is impossible by locality. The SAT searches exclude periods 2 through 7.
* At period 8, at least 25 symmetry classes must produce a live cell. Exactly one rule achieves that minimum in this search. This is a computer-checked result with explicit constraints. It does not assert a record for unrestricted motion, other windows, seeds or rules.
* Only 58 classes occur during this cycle including the empty background. With the special low-population restriction, 59 classes are fixed and 43 are free. Thus exactly 2^43 admissible rules reproduce these same eight frames. Enabling an unused class changes the rule without changing this particular trajectory. The 25-class minimum is what singles out one rule.

## Reproduction

Run from this directory. The simulator needs only Python. The searches need python-sat with CaDiCaL 1.9.5 and Glucose 4.2.

~~~sh
python verify.py
python hensel.py
python search.py
python bounds.py
python certificates.py
~~~

The first program independently expands rotations and reflections, checks the nine-cell orbit without any box restriction, checks every single-class deletion, and exports the Golly MAP rule. The search uses a moving window and sequential cardinality encoding. The second SAT implementation uses a fixed 6 by 6 grid, an explicit halo of dead cells, and a totalizer. It excludes a bound of 24, finds the same solution at 25, then blocks that rule and checks for a second solution. The [proof archive](proofs/) contains seven compressed reverse unit propagation (RUP) certificates. Run `python certificates.py` with python-sat 1.9.dev27 to replay them without a SAT search. Glucose generated the proofs. The checker asks MiniSat 2.2 to propagate the negation of each proposed clause and accepts it only if propagation encounters a conflict. The last clause must be empty. Period 2 already conflicts by unit propagation on the input alone.

For period 8, the input allows **up to** 25 live classes and excludes the exact 102-class assignment already verified by direct simulation. Any smaller solution or different equally small solution would satisfy that input. The checked contradiction therefore rules out both. This certifies the encoded finite problems. Correct translation of the mathematical question into clauses remains a separate assumption, tested with the alternate search implementation. The proof depends on the variable numbering and totalizer encoding in `bounds.py`. Use `python certificates.py --generate` only to replace the local proofs.

## Prior work and credit

[Knightships](https://conwaylife.com/wiki/Oblique_spaceship) and the speed (2,1)c/8 already exist in cellular automata. This pattern uses a custom rule. It does not run under standard Conway Life. A web search for the complete MAP string, the seed RLE and the proposed name did not locate a matching construction. Search engines do not reliably index pattern files or punctuation. Worldwide priority and exclusive naming remain unverified.

[Pattern naming](https://conwaylife.com/wiki/Pattern_naming) is a community convention. Julian's Knight is a proposed name for this construction. Julian requested the project and the namesake. Codex designed the search, found the rule and ran the tests. Keep this attribution clear if sharing the work.

## Rule and symmetry checks, 16 December 2026

The [Hensel RLE](hensel.rle) uses `B2cek3e4aijy5any/S1c2-ei3ae4jr5aikr6c`. The converter follows [Golly's canonical notation](https://golly.sourceforge.io/Help/Algorithms/QuickLife.html) and the neighborhood ordering in [Golly's implementation](https://github.com/AlephAlpha/golly/blob/master/gollybase/liferules.cpp). It reproduces all 512 bits of the original rule after decoding, matches Golly's example normalizations and verifies the MAP encoding. [Search keys](equivalents.txt) cover all eight phases in all eight orientations, normalized for translation. All 64 are distinct.

Exact web searches for the canonical rule and its birth and survival halves yielded no indexed match. Catagolue requests timed out. The 64 keys are prepared for comparison, not yet checked against an exhaustive corpus. Other rules can produce the same moving shape, so rule searches alone cannot establish novelty.

### 5S prior report check

The [May 2024 oblique archive](https://github.com/AforAmpere/sssss/tree/dd9a9be1efc54395d57124d6945f4cb9503c18c6/data) already lists a three-cell minimum for the same displacement and period on line 33, with seed `3bo2$o2bo!`. Julian's Knight has no speed or minimum population claim. The [5S project](https://conwaylife.com/wiki/5S) focuses on small representatives per speed, so an absent pattern carries little weight for priority.

Run `python julian/check5s.py "Oblique ships.sss.txt"` on the raw pinned file. Of 658,913 records, 108,001 had a listed population matching one of the J's phases. No stored shape matched any of the 64 phase and orientation variants after translation. This compares listed seeds only, without evolving the catalog or searching unpublished work.

### How well does it recover from damage?

The original rule recovers from 10 of 279 single-cell flips within four ticks. Turning on five additional neighborhood classes (40, 69, 113, 118, 175 in the search encoding) raises this to **15 of 279**, the maximum among all 2^43 rules preserving the eight frames under the stated restrictions. This is limited tolerance. Of 81 ways to remove a live cell across eight phases, only removing (0,3) at phase 3 can recover within four ticks under any compatible rule. The other 198 tests add a cell immediately adjacent to the pattern, including diagonals. Recovery means rejoining the undamaged trajectory exactly, at the same place and time.

Run `python repairs.py` from this folder. The search branches on each newly encountered free class and keeps its value fixed thereafter. If an intended target cell is too far from every current live cell to be reached by the deadline, that branch fails by locality. At the last step the target specifies every required output. Rejoining early suffices because all rules preserve the trajectory. Of 279 flips, 17 are individually recoverable. To maximize simultaneous successes, the program tests unions of the required live classes from successful paths. Any winning rule can have all extras outside such a union switched off while retaining those paths. A separate bounding-box simulation checks every flip on the original, optimized and all-free-bits-on rules. No conclusion follows about longer recovery times.
