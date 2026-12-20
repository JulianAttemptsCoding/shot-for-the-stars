# Three cells to Julian’s Knight

**Research note for independent review · 18 December 2026**

A particular J-shaped pattern translates two cells right and one down every eight ticks. What is the smallest seed that can reach this *same sequence of shapes* if we may change the rule elsewhere? How much of the rule must change, and how fast can three cells get there?

The answer depends on what must stay fixed. In the original rule the known minimum is five cells. Keeping the two original five-cell histories allows four. Here only the eight transitions of the moving J are required. The minimum drops to **three cells**. This is an AI-assisted calculation for Julian. The name is informal. Priority and independent human review are open.

## Try the example

Open `replay.html` locally, or use the supplied MAP RLE files. Coordinates increase right and down. For the fastest case start at (0,0), (2,0), (4,2). The first 11 populations are 3, 7, 7, 8, 11, 7, 9, 10, 14, 9, 9. Tick 6 is already a phase of the orbit. At tick 10 the J is upright. Tick 18 reproduces that shape two columns right and one row down.

~~~text
tick 0      tick 10, cropped
#.#..       ####
.....       ..#.
....#       ..#.
            #.#.
            .#..
~~~

Each tick updates the infinite square grid synchronously. Outputs depend on a binary 3×3 window and are invariant under the eight rotations and reflections of the square. Empty space stays empty. An **entry** is the first time the *whole* pattern equals one of the eight orbit phases, allowing translations, rotations and reflections. There is no allowance for extra debris. The search minimizes entry time, not the first time the letter is upright.

## Exact trade-off for three starting cells

A change means flipping the output of one symmetry class of neighborhoods relative to `julian.rle`. Several raw MAP bits can change together. Only rules preserving every transition of the original eight-phase J are counted.

| Maximum class changes | Earliest entry | Example | Upright J in example |
|---|---:|---|---:|
| 0 through 4 | Impossible | — | — |
| 5 | 11 | tick11.rle | 15 |
| 6 | 7 | tick7.rle | 11 |
| 7 through 44 | 6 | tick6.rle | 10 |

All three files use the same starting shape in different orientations. At the six-tick optimum **only this shape** works, up to symmetry and translation. Exactly **2³⁴ = 17,179,869,184** rules realize that optimum. The total number of J-preserving rules is 2⁴⁴. The optimum therefore occupies exactly 1/1,024 of the family. The examples need not preserve the original precursors.

Number each neighborhood by its nine bits read across rows, with the upper left worth 256 and the center 16. Use the smallest integer among its eight square symmetries. Of 102 classes, the eight J transitions fix 58. The other 44 are all off in the original rule. The unique six-tick trajectory requires the following additional outputs.

* **On** at 16, 40, 61, 68, 118, 123 and 186.
* **Off** at 41, 69 and 87.

All 34 others are arbitrary. Changing any required output changes the trajectory on its first use. Conversely no other output is read during entry or the subsequent orbit. The enumeration below excludes a second six-tick trajectory with different constraints.

## Why the lower bounds cover arbitrary starting positions

1. Every one- or two-cell starting pattern has half-turn symmetry around a point or a midpoint. A half-turn about that center maps the lattice to itself and commutes with the isotropic update. The symmetry therefore persists. All eight J phases are asymmetric, checked by recovering 64 distinct orientations after removing translation. Thus fewer than three cells cannot reach the orbit.
2. Connect cells at Chebyshev distance at most two. A connected triple spans at most four grid intervals along either axis. Fully isolated singles either persist or die. The J fixes both types of birth from a single neighbor to zero. An isolated single cannot migrate.
3. A disconnected pair and singleton cannot interact before one 3×3 neighborhood sees both. Check the five pair shapes with initial Chebyshev separation at most two. Branch on every free output they actually query until exact recurrence in absolute coordinates or extinction. Across every branch, each live cell remains within two units on each axis of **each** original pair cell. If the singleton can ever interact, it was initially within four grid units on each axis of both original points. Otherwise the pair stays a half-turn symmetric component, and any remote surviving singleton stays isolated. No J phase has an isolated component. Hence a 5×5 box covers all relevant triples.
4. Within that box the independent verifier examines all 88 three-cell shapes after translation and square symmetry. It assigns one unread output at a time. It prunes a branch only on success, symmetry, loss of population below three, a repeated state up to translation, or the declared time horizon. Every unread completion on a leaf is counted by binomial coefficients. The program checks the sum against the number of rules at each change budget for each start. Guards abort on unresolved work.
5. With up to four changes there is **no time cutoff**. Every branch resolves. With five and six changes, testing through ticks 11 and 7 establishes the lower bounds because matching examples exist. The unrestricted search through tick 6 has a single successful leaf. Longer transients cannot improve those minima. No claim of complete enumeration of slower histories is made.

## Reproduction and falsification

Use standard Python 3.10+ in this directory. `python verify.py` checks the example files. `python verify.py --full` repeats the independent census and should match `expected.txt`. No network or packages are required. `SHA256SUMS` documents the delivered files. The browser replay uses another implementation of the MAP update.

The discovery search separately generated connected triples by adding neighbors, handled later interactions by offset enumeration, and scattered live bits to potential output cells. The verifier gathers bits from a padded rectangle and searches a whole box. Both share the supplied base pattern and the definitions above. A smaller asymmetric precursor, a missing pair trajectory, or a matching five-tick entry would overturn the corresponding conclusion. The fastest entry is relative to this exact J orbit and rule class. It is not a speed record for cellular automata.
