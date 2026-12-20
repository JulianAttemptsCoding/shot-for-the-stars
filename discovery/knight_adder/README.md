# Addition using only Julian’s Knights

**A construction for independent review · 19 December 2026 · AI-assisted research for Julian**

Two finite unsigned binary integers of any given width can be added in the unmodified J rule. Initially the grid contains complete, separated Knights. There are **six fixed clock Knights per digit**, plus one data Knight for each input bit equal to one. No stationary parts are needed. All inputs are loaded before launch. No cells are added, removed or read back into the simulation.

An n-bit addition has n sum lanes and one overflow lane. A Knight on a lane means 1. All other cells are gone at the read time. This uses a finite layout sized for each width. It gives no autonomous clock or general proof of universal computation.

[Independent verification](INDEPENDENT.md) includes a stand-alone finite proof, every supported calculator operand pair and a shifted-site control. It also explains how to challenge the carry geometry without importing any of the original search code.

## Successive additions

The [stream construction](STREAMS.md) handles any finite list at a chosen width. The [separation theorem](SLOPE.md) gives the sharp leading coefficient for keeping all words in separate update windows. The [trajectory obstruction](LIMIT.md) answers a different question about whether the simultaneous calculation agrees at every step with a union of separate calculations. The [changed-transition proof and direct readouts](UPDATES.md) show that exact independent evolution has the same leading coefficient. Every period from 469 through 937 has a wrong final grid on at least one tested input. The fastest general schedule for correct final readout remains an open question.

## Direct tests

| Start | Binary output, high bit first | File tick |
|---|---|---:|
| [0 + 0](word-2-0-0.rle) | 000 | 968 |
| [1 + 2](word-2-1-2.rle) | 011 | 968 |
| [13 + 7](word-4-13-7.rle) | 10100 | 1,910 |
| [15 + 1](word-4-15-1.rle) | 10000 | 1,910 |
| [37 + 86](word-7-37-86.rle) | 01111011 | 3,323 |

The fourth example stresses propagation through every carry. It was replayed with a separate neighborhood gather algorithm. The decoder looks for the complete expected phase at each output location, decodes the occupied lanes, rejects extra cells anywhere and only then compares the decoded value with integer addition.

## One bit

The [half adder](add-stream.rle) takes two data Knights and two clock Knights. For one input it sends a Knight on the sum lane. For both it sends the straight-moving ship on the carry lane. For neither, nothing remains. Read at tick 208 of each exported case. The arbitrary-stream check uses 200 ticks between words.

The [full adder](full-stream.rle) takes three independent data bits, including carry-in. It emits at most one Knight on each of two fixed paths. Each supplied clock is a complete moving J, not an instruction to the simulator.

| Number of ones | Sum | Carry | Examples |
|---:|---:|---:|---|
| 0 | 0 | 0 | [000](full-000.rle) |
| 1 | 1 | 0 | [001](full-001.rle), [010](full-010.rle), [100](full-100.rle) |
| 2 | 0 | 1 | [011](full-011.rle), [101](full-101.rle), [110](full-110.rle) |
| 3 | 1 | 1 | [111](full-111.rle) |

The export begins at local time −29. The answer is settled by local tick 468, file tick 497. The full eight-word stream is checked at 480-tick spacing through file tick 3,857, including every old output. This repeating **one-bit** experiment is distinct from the spatial chain used to add wider numbers.

## Coordinates and construction

Let J(t) be the original J with x right, y down and J(t+8) = J(t)+(2,1). This also defines negative times. Define four paths from points (x,y) of the indicated phase.

| Path | Phase | Coordinates | Role |
|---|---|---|---|
| A | J(t) | (x,y) | First data bit |
| B | J(t) | (x,10−y) | Second data bit |
| D | J(t+1) | (y+15,x−24) | First clock |
| E | J(t+1) | (x−12,y−4) | Second clock and half-adder sum |

The two data paths alone merge into an axial ship for 11. Clock D cancels either lone path. If neither or both arrive, D survives and cancels E. The half-adder carry for 11 is the axial phase from [the collision packet](../knight_collisions/axial.rle) at local tick 13 with offset (3,2).

Translate the second half adder by (34,19) and delay it 183 ticks. Its path A is exactly E of the first half adder. Do not preload a duplicate. The translated B path is the optional carry-in. The translated E path is the final sum P(t). At most one half adder can generate an axial carry.

Two more clock Knights merge the possible carry paths. F(t) is (193−y,x−93), and G(t) is (x+12,87−y), both taken from J(t+2). F cancels whichever axial ship exists. Without a carry ship, F cancels G. With a carry ship, G emerges along the one required carry-out path. The direct verifier uses the entire grid, so the explanation can be tested without assuming isolated pair reactions.

## Propagation through n bits

Number bits i = 0 through n−1, least significant first. Put a copy of the full adder at each translation iS with S = (142,−24), delayed by iT with T = 471. Omit all initial carry inputs. If Z is the third data path, then

~~~text
Z(t−471) + (142,−24) = G(t).
~~~

This follows from J(t+8) = J(t)+(2,1) and is checked on all eight residues. A carry leaving site i arrives at exactly the phase and position required for site i+1. No carry pulse is created between sites. The truth table therefore implements ordinary binary addition provided no other parts interfere.

At local time t ≥ 468 + 471(n−1), sum lane i is P(t−471i) + iS. The overflow lane is G(t−471(n−1)) + (n−1)S. A complete set of cells on a lane represents a one. The file read time is **497 + 471(n−1)**.

## Checking every possible width

The [finite certificate](width.py) partitions the configuration into an active site, approaching pulses of later sites and departed sums of earlier sites. At any one site all eight local input combinations are explicitly evaluated for 471 ticks.

1. Before a site activates, write its local time as r−8N with r from −8 to −1. Later sites have index differences l+8M with l from 1 through 8. Here M and N are independent nonnegative integers. Each free Knight has integer displacement v per eight ticks. At fixed r and l the relative displacement varies linearly with M and N. The [integer separation test](../knight_circuit/network.py) rules out a distance of two or less along both coordinates simultaneously. The same-site approach is checked separately. A missing pulse only removes a possible interaction.
2. For each active tick, group future sites by index modulo eight. A pulse of velocity v/8 advances in position by 8S−471v across eight more sites. The x component is strictly positive for all incoming lanes. For past outputs the sign is reversed. Compare the active cells with each ray until the ray clears their bounding box permanently. Check the two-cell neighborhood margin directly on that finite prefix.
3. Past sums and future inputs are separated in x. Past sums are ordered with a strict margin. After the last bit, the sum and overflow Knights have equal mean horizontal speed. Their eight phases stay separated. Thus even an all-ones carry cannot create a delayed collision.

By induction each site's only communication with the next is its intended carry. These checks include the complete pulse trajectories and the infinite tails. The larger independent organization of the same separation test in [chain.py](chain.py) compares every pair of rays throughout the slot.

## Reproduction and limitations

Run in this folder with Python 3.10+ and assertions enabled. No network or third-party dependencies are needed.

~~~text
python half.py
python full.py
python width.py
python arithmetic.py
~~~

Optional cross-check `python chain.py` is slower. Earlier search scripts identify the clock geometries. The claims rely on the explicit construction and the independent checks rather than search completeness. Shifting the second half-adder clock by one tick breaks all four expected results on the intended lanes. Removing a full-adder clock corrupts the 000 case. Timing, nonoverlap, the number of input copies and the finite input width all matter.

Logic with colliding cellular-automaton patterns has extensive [prior work](https://nicholas.carlini.com/writing/2021/improved-logic-gates-game-of-life.html). The contribution to check is the specific all-Knight geometry, cost and arbitrary-width certificate in this rule. There is no claim of the first cellular-automaton adder or priority for this construction.
