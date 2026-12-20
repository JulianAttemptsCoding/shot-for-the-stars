# What can two Knights build?

**Research packet for Julian · 20 December 2026 · AI-assisted · unpublished**

Open [Knight-Lab.html](Knight-Lab.html) in a recent browser. It works offline. Click Play, jump to tick 45 or change the input switches. The browser calculates the cells from the exported rules. Each starting pattern can be saved as RLE for a separate simulator.

## The result in the original rule

1. A nine-cell J travels two columns right and one row down every eight ticks. Two mirrored copies on a collision course produce a different, faster ship that moves two columns right every five ticks. The calculation found exactly one such conversion in 1,347 two-Knight encounter classes. The [collision census](knight_collisions/README.md) defines those classes and gives the six-cell minimum for the new ship.
2. With two 2×2 blocks, a straight-moving ship leaves only when **both** Knights arrive. A third clock Knight reverses the answer. That supplies reusable AND and NAND gates at 80-tick spacing. The clock and data pulses are present in the input.
3. The [three-gate circuit](knight_circuit/README.md) routes two of those NAND outputs into a third. It reads four input bits every 192 ticks and returns (A AND B) OR (C AND D). The 16-word test takes 3,075 updates. All 24 absorber cells and exactly seven outgoing pulses remain. A smaller layout that passed one-shot tests failed on a longer approach.

These are specific constructions. They do not provide an autonomous clock or general signal copying. No claim of universal computation follows.

## Copying signals and adding numbers

Open [the calculator](Knight-Calculator.html) and try 15 + 1. Four consecutive carries send a single pulse to the overflow lane. The result is decoded from the final grid. The viewer supports numbers 0 to 127. [The arbitrary-width proof](knight_adder/README.md) explains why the same construction scales to every fixed finite number of digits. It needs six supplied clock Knights per digit. The seven-bit example adds 37 and 86 in 3,323 updates.

A separate [signal copier](knight_fanout/README.md) uses two supplied clock pulses for each additional output. The cheapest two-output on case starts with 27 live cells among the specified complete, separated J inputs. The finite proof gives any requested finite number of outputs and a sufficient interval for successive input words. Choose **Splitter** in the pattern lab to see either input.

**Verified calculator range.** Every ordered pair at each width from one through seven passed. That is 21,844 width-specific cases, including all 16,384 pairs of seven-bit numbers, with 69,162,500 simulated updates. [An independent verification note](knight_adder/INDEPENDENT.md) gives a separate all-width argument, an exact comparison with ordinary addition and a one-cell misalignment that breaks precisely the carry cases.

**Repeated additions.** With all inputs present at launch, three successive three-bit additions of zero leave 24 stray cells at the old 480-tick interval. The [stream proof](knight_adder/STREAMS.md) gives a safe spacing for any fixed width and every finite batch. Try [three six-bit additions](knight_adder/stream-carry-zero-mixed.rle) in a MAP simulator. After 4,978 updates the three answers are 64, 0 and 87.

## How close can successive additions be?

The timing result depends on what counts as success. The strongest geometric conclusion for this particular arrangement is that the smallest spacing for **completely separate update windows** grows by 469/3 ticks per added bit, up to a bounded adjustment. This is about 156.33 ticks per bit. The [proof and worked example](knight_adder/SLOPE.md) include an [independent table of 469 witnesses](knight_adder/separation-witnesses.csv).

| Test | What the evidence establishes |
|---|---|
| Can two calculations enter the same 3×3 update window? | Yes. For periods of at least 469 below the proved separation bound, five additions suffice to exhibit this. |
| Does a shared window always change the computation? | The geometric proof does not decide that. A [separate argument](knight_adder/LIMIT.md) proves that every fixed period eventually fails to reproduce the full independent trajectories at some width. |
| Can the final answer be wrong? | Yes. With five bits and spacing 485, 1+0 followed by 0+16 leaves four extra cells and 23 missing cells. Spacing 1,063 works for those inputs and every finite five-bit batch. The fastest spacing that always gives clean final answers remains open. |

For a short offline check, run `python knight_adder/audit_slope.py`. It rebuilds the relevant moving pulses from the rule in a supplied grid, solves the timing inequalities and checks the witness table. No other project module is imported.

**New result for the actual update.** The [transition proof](knight_adder/UPDATES.md) shows the same leading coefficient, 469/3, for exact independent evolution of the entire grid. A separate simulation found a five-addition batch with a wrong final grid at each of 469 consecutive spacings, from 469 through 937. All counterexamples can start with separated inputs. There are also clean batches at some of those same spacings. Run `python knight_adder/batch_readout.py --fixed` with Node.js to check the finite scan.

## A different question about three cells

Permit changes to neighborhoods the original J never uses. With isolated cells required to die, [one three-cell shape](knight_isolation/README.md) can reach the same J. Its cheapest route uses nine changes and 33 ticks, and its fastest uses at least ten changes and 16 ticks. Other choices turn that seed into a period-308 oscillator or a growing diagonal trail. Permitting survival of an isolated cell yields the earlier [six-tick solution](knight_three/README.md).

## Reproduction

In an extracted copy, run `python replay_lab.py` with standard Python 3.10+ and assertions enabled. This checks file hashes, individual trajectories, both gates, the wired circuit and all input sequences in its release examples. Run `python replay_lab.py --full` to add the enumerations and alternative lower-bound programs. The browser QA is separate and optional. It requires local Playwright and Chromium, then `python knight_circuit/browser_qa.py`. The scientific checks have no third-party dependencies. Root paths in older notes refer to this project’s discovery folder.

Run `python knight_adder/audit_engine.py` to check the recorded result signatures against ordinary arithmetic and compare the tested engine with the embedded copy. To rerun the actual grid simulation, use `node knight_adder/test-engine.js 4` to verify all operand pairs for widths 1–4. Width 7 adds the larger widths and can take hours. The output number is checked against ordinary integer addition only after the simulation has decoded every output lane and checked for stray cells.

## What Julian can claim today

The trajectories, counterexamples and bounded or exhaustive statements are reproducible calculations for review. No external novelty decision or assignment of credit has occurred. A [previous oblique ship](https://conwaylife.com/wiki/User%3AUltimium/LeapWiki/Lepa) already has the Knight’s speed. [Other tiny patterns](https://conwaylife.com/forums/viewtopic.php?t=5830) include three-cell puffers. The five-cell seed shape also appears in [an earlier pattern archive](https://github.com/apaap/sssss/blob/76c493e17115089709414b38774409324c318adf/data/Oblique%20ships.sss.txt) under other rules. Reviewers can check the [fixed-rule minimum](knight_review/README.md), the exact adder layout and its timing bounds. The earlier archive comparisons do not establish priority for any of those results. A public record would need an accurate description of Julian’s role, AI assistance, independent verification and an explicit publishing decision. Nothing in the packet has been submitted.
