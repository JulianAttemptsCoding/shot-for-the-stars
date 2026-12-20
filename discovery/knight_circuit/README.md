# Three NAND gates in Julian's original rule

The output of each of two [NAND gates](../knight_collisions/README.md) travels across empty cells into the inputs of a third gate. No cells are edited after launch. With data bits A, B, C, D, an outbound Knight represents **(A AND B) OR (C AND D)**. The same fixed 512-bit rule drives all three gates, all signals and all six 2×2 absorbers.

- [Single test 1100](in-1100.rle) sends one output Knight. [Single test 1010](in-1010.rle) leaves only the six blocks. Each file begins 16 ticks before the first gate contacts. Read the result at tick 195.
- [All 16 words](all.rle) supplies 0000 through 1111 in order and returns **0001000100011111**. Read one fresh output at tick 195 + 192n for n = 0 through 15. The last read is tick 3,075. The only remaining cells are six blocks and the seven expected output Knights in their exact phases and locations.
- [XOR example](xor.rle) supplies (x, 1−y, 1−x, y) for xy = 00, 01, 10, 11. The outputs are **0110**. The sender supplies both polarities of each input. The circuit does not generate those extra copies.

Every slot uses three externally prepared clock Knights even when no data are present. All pulses are part of the starting pattern. No autonomous clock, splitter, logical universality or historical priority is claimed.

## Why the gates connect

Use the [single-gate coordinate convention](../knight_collisions/prove.py), with y increasing downwards. J(t) denotes the original Knight. J(t+8) = J(t) + (2,1). R(t) is the transposed J(t+3) shifted by (17,−10), acting as the clock and any surviving NAND output. Reflect the lower input across the line y = 5.

Transform the entire first gate by T(x,y) = (y−20,x−32). Then T R(t) equals J(t−117) exactly, since 117+3 = 15×8. Reflect the transformed gate across y = 5 for the second input. The two signals therefore arrive with the correct offsets and phases at time 117. After another 62 ticks the output is settled and every absorber is restored. The export adds a 16-tick approach, giving the readout time 195.

## Why another word can follow

The certificate in [network.py](network.py) checks the entire 192-tick slot for all 16 active states and every input and output lane. Earlier outputs and future inputs are translated copies because 192 is a multiple of eight. At any phase each such lane is a sequence of finite sets S + id, i ≥ 0. Copies in a lane are separated by more than two cells on at least one axis.

For two lanes it first tries to separate the sets along a coordinate or diagonal. If that fails, it checks the integer equations for every potentially shared neighborhood. For s ∈ S and v ∈ V a shared 3×3 window requires i d − j e = v − s + δ for some δ in the square [−2,2]². The check uses exact determinants for nonparallel lanes and integer divisibility with the correct direction constraint for parallel ones. The active circuit is a set with zero velocity for this test. No equation has a nonnegative integer solution in the working layout. Consequently all the distant pulses evolve unchanged, the active slot can be replaced by its settled result and the same argument applies to the next word. This covers arbitrary **finite** input streams at the stated spacing.

## How to falsify it

Run `python knight_circuit/check.py` from the extracted packet root or from `discovery`. Standard Python 3.10+ suffices. The script verifies every RLE against its construction, checks the separation argument, simulates the entire streams directly without any slot decomposition and compares the actual final cells against the expected union. Run `python knight_circuit/network.py` for just the separation and truth tests. Use `--emit` with check.py only to regenerate the RLE files.

The near miss is part of the check. A shorter connection with delay 85 (k = 11) works for word 1100 on a 16-tick approach but fails on a 100-tick approach. Clock and data can meet before the intended computation. The accepted k = 15 layout passes the long approach for every word.

AI-assisted research for Julian, 19 December 2026. The contribution under review is this particular reaction, wiring geometry and verifiable spacing, not the general idea of logic using colliding patterns.
