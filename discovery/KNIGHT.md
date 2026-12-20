# Two minimal seeds for Julian's Knight

## Three cells when only the orbit must be preserved, 18 December UTC

The [new proof](knight_three/README.md) relaxes what a modified rule must preserve. It fixes the eight J phases, leaving 44 outputs free. The minimum under this condition is **three cells**. The original rule still needs five. The 32-free-output family below preserves both five-cell paths as well and needs at least four.

For three starting cells, allowing up to four class changes from the original never works. Five changes enable entry in 11 ticks, six in 7 ticks, and seven in 6 ticks. No additional changes can beat six ticks. Exactly 2³⁴ rules reach that optimum, all from one starting shape up to symmetry. [Step through the examples](knight_three/replay.html) or [download the offline proof and replay](knight_three.zip).

The [search](knight_three/search.py) found witnesses. Its longer runs have unresolved branches. The [separate census](knight_three/verify.py) checks the bounds by counting all completions across 88 shapes. Run `python discovery/knight_three/verify.py --full`. [Run 28](log/28-knight-orbit.md) records the tests and limitations. Historical priority remains open.

## Extension to other rules, 17 December UTC

**Follow-up on the 133 open branches.** The [continuation](knight_resume.py) and [independent checks](test_knight_resume.py) resolve every original branch. One split produces 134 final cases. Of these, 44 die out and 88 repeat without translation. The other two are below. Neither adds a J path. These results concern modified rules preserving both original trajectories. Historical priority is open.

* The [period-58 mover](mover58.rle) starts with four cells. From tick 1 to tick 59 it shifts two rows upward. Its 256 compatible rules add 112 to the old union, giving **1,380,843,174 rules with at least one four-cell start that reaches a translating orbit**. The J bound stays at **1,279,985,856**.
* The [four-cell puffer](puffer36.rle) moves right, leaving a stationary oscillator every 36 ticks. The resulting pattern grows without bound and does not enter the translating-orbit count. This construction works for **8,192 rules**. The smaller-seed check below rules out unbounded growth from fewer cells in this family.

The [proof and reproduction commands](log/8-knight-family.md) explain why the puffer keeps growing beyond the simulation cutoff. The [branch table](knight_leaves.csv) retains the raw label `open` for its 512-tick trace. The search still omits branches requiring more than five enabled outputs.

**Expanded search.** Testing connected four-cell starts with up to five enabled free outputs raised the lower bound to **1,279,985,856 rules reaching the J**. At least 1,380,843,062 rules admit some moving orbit from four cells. For example, start at (0,0), (1,2), (1,4), (2,1) and add B4e, B4z and B5c to the original rule. It reaches a J phase at tick 16 outside both families below.

Run `python discovery/more_paths.py` to regenerate the [39 moving paths](more_paths.csv). Fifteen reach a J phase. Each recorded path fixes only outputs encountered before its translated repeat. Two simulators agree with unqueried outputs set to opposite extremes. Splitting the rule space by bits and independently applying inclusion-exclusion agree on the union counts. The search left 133 branches unresolved and skipped starts requiring more than five enabled free outputs. The following two examples give a simpler, weaker bound.

**Four cells suffice for at least 1,275,068,416 of the 2³² rules preserving both original paths.** The original rule still needs five. Each example changes a single symmetry class in the original rule. Coordinates increase right and down.

| Change | Four-cell start | First tick on the J orbit | Conditions on the 32 free outputs |
|---|---|---:|---|
| Enable birth 3c | (0,0) (0,2) (0,4) (1,5) | 7 | B3c on, B3r, B4c and B4k off |
| Enable survival 3y | (0,0) (0,4) (1,1) (2,3) | 5 | S3y on, S5c off |

The [branch search](family_search.py) assigns a free output only when the trajectory encounters that neighborhood. The two paths constrain disjoint sets of four and two outputs. Counting the union gives 2²⁸ + 2³⁰ − 2²⁶, or 19/64 of the family. Other paths could increase this fraction.

Fewer than four cells cannot sustain translating motion in this family. All neighborhoods with at most two cells have fixed outputs. The five connected two-cell shapes and 31 connected three-cell shapes, modulo symmetry, end in extinction or stationary cycles across all branches. Isolated cells disappear without influence, as in the original proof below. The [tests](test_light.py) check full branch coverage, replay both examples with another simulator and verify the original two paths. Run `python -m unittest discover -s discovery -p test_light.py`. Independent review and historical priority remain open.

17 December 2026 UTC · AI-assisted computational result for independent review

**Claim.** In the exact [Julian's Knight rule](../julian/julian.rle), five live cells are necessary and sufficient for an initially finite population to settle into a nonempty pattern that repeats with a nonzero translation. Up to translation, rotation and reflection, exactly **two** five-cell starting shapes do so. Both enter the same eight-step orbit. The result concerns one fixed rule on the infinite square grid. It has no restriction on the starting diameter.

The [offline packet](knight_review.zip) includes all five patterns, the census and an [independent check](knight_review/README.md) using standard Python. It also identifies four conflicting local outputs between the two modified four-cell examples. Each example can coexist with the J. Their exact histories cannot coexist with one another.

Here are the two shapes. A hash is a live cell. All other cells are dead.

~~~text
Short seed    Long seed
##            #..
#.            ...
.#            #..
..            ...
.#            ..#
              .#.
              ...
              .#.
~~~

The [long seed](long.rle) becomes a symmetry of the [short seed](short.rle) after seven ticks. The short seed enters the moving orbit after two ticks and displays the J after six. The long one enters after nine ticks and displays the J after thirteen. Thereafter the pattern moves a knight's step every eight ticks. The short seed itself never needs to reappear.

## Why a finite check covers arbitrary distances

Connect two starting cells if they differ by at most two grid units along **both** axes. This is exactly when one 3×3 neighborhood can see them together. The rule sends every neighborhood containing zero or one live cell to dead. An isolated cell therefore has no effect after the first update. Remove it and reduce to a smaller case.

1. A connected set of n cells fits a square of side 2n−1 because a path has at most n−1 edges. The [small-population check](verify_seed.py) tests all one-, two- and three-cell cases needed in boxes of sides 1, 3 and 5. Every such seed dies or becomes periodic at a fixed location. The two-cell cases never extend more than one cell beyond their original coordinate bounds.
2. With four cells and no isolated point, the only disconnected case is two pairs. Each pair spans at most two along either axis. If the whole set spans more than eight on some axis, the gap between the two intervals exceeds four. Even after both extend one unit toward each other, no neighborhood can see both. They evolve separately forever. All remaining cases fit in a 9×9 square. The check exhausts 14,544 four-cell placements in that box after removing translations and isolated points. None moves indefinitely.
3. For five connected cells, grow from one point by adding one neighbor at a time in every possible way. Every connected shape admits such an ordering along a spanning tree. Keeping rotations and reflections distinct gives **51,870** placements after translation.
4. For five disconnected cells with no isolate the only split is 2+3. Until the first shared neighborhood, the components follow their separate trajectories. By tick seven each has died or reached a cycle of period one or two. Testing their relative placements for a first shared neighborhood at ticks 1 through 8 therefore suffices. For each cross-component cell pair subtract their coordinates and add every offset in the 5×5 square centered at zero. Exclude offsets that already interact at tick zero. This leaves **7,480** possible placements after translation. Every other offset leaves two independent nonmoving components forever.
5. Simulate each retained start to extinction or an exact repeat after subtracting its lower coordinate bounds. The displacement of those bounds gives the motion. Determinism and translation invariance prove that a repeat persists. All simulations resolved before the safety cutoff. The 59,350 placements yielded 16 moving starts, exactly eight symmetries of each illustrated seed. No disconnected case produced a moving pattern.

## Reproduction

Run these commands at the repository root with standard Python. No downloads or nonpublic data are required. The numerical rule and starting cells are embedded in the code.

~~~powershell
python discovery/seeds.py
python discovery/verify_seed.py
python discovery/five.py
python discovery/audit_five.py
~~~

An [independent finite-box check](log/11-knight-independent.md) reads the raw RLEs and uses NumPy for enumeration. Run `python discovery/knight_box.py --stress`. A spatial bound of 7×7 for four cells and 9×9 for five cells suffices after removing isolates. The check simulates every retained start before testing for interaction and recovers exactly the same two moving shapes. Enlarging the boxes adds no moving starts.

The [initial search](seeds.csv) stopped at 16 ticks. Its 17 unresolved classes are resolved by the [longer check](seed_check.csv). The [global census](five_counts.csv) records exact counts and [moving seeds](five_movers.csv). The [second implementation](audit_five.py) checks the rule's symmetries on all 512 input masks, grows shapes with a different origin convention, retains every orientation, uses a separate update implementation and compares all outcome counts. Both implementations share the encoded rule and mathematical decomposition. Independent human review is outstanding.

## Scope and credit

**Prior-art update, 17 December UTC.** The short seed shape was already stored in [apaap's 2021 oblique archive](https://github.com/apaap/sssss/blob/76c493e17115089709414b38774409324c318adf/data/Oblique%20ships.sss.txt) at lines 90,422 and 220,674 under different rules. The [2024 fork](https://github.com/AforAmpere/sssss/blob/dd9a9be1efc54395d57124d6945f4cb9503c18c6/data/Oblique%20ships.sss.txt) includes the exact short RLE at line 36,313. Do not claim first discovery of the five-cell geometry.

The [shape audit](shape_audit.csv) finds six records representing four distinct earlier rules. Replaying each gives a different motion. Neither archive lists the long seed or a J phase as a stored shape, or the literal canonical rule. Across both snapshots, 63 records have the same speed including multiples of the period, with 49 distinct records. All 9,056 listed phase steps were replayed and all displacements checked. None matched either seed or the J orbit. See the [archives](archive_audit.csv), [full speed comparisons](speed_audit.csv) and `python discovery/precedent.py`. The archives overlap and optimize for small representatives. The literal rule search can miss alternate spellings. Searches for the exact Hensel rule and the working name yielded no specific prior report. These checks cannot rule out an unpublished or differently indexed construction.

**New rule-family result.** Under the same low-population convention, requiring the exact eight phases fixes 59 of 102 symmetry classes. Adding the short seed's exact route fixes one more. Adding the long route fixes ten more, leaving 32 independent choices. Consequently **4,294,967,296 distinct rules preserve both exact paths and the orbit**. Each observed neighborhood forces its output, while a class never encountered cannot affect the next state. The [checker](rule_family.py) flips every class separately and verifies these constraints. The five-cell minimality proof applies to the original rule only. Whether any of these other rules permit a smaller moving seed is a separate question.

The older [5S archive check](../julian/README.md) already found the same speed with fewer cells under another rule. The contribution to evaluate here is the **fixed-rule minimum and exhaustive classification of its two generators**. A useful next check is whether another rule preserving the J orbit admits a smaller generator. Search public pattern archives for both generator shapes, including transient evolution and equivalent rules, before claiming novelty.

After author verification and explicit permission, a reproducible software or research note could carry a citation with creator names through [Zenodo's creator metadata](https://help.zenodo.org/docs/deposit/describe-records/creators/). That would document authorship. External priority and adoption of the working name remain open.
