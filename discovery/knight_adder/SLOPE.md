# Sharp timing slope for separate words

Let N = width minus one. Require that no 3×3 window ever sees cells from two different independently evolved words, for any finite batch in this layout. For N ≥ 6 the least integer period M meeting that requirement satisfies

    (469N−199)/3 < M ≤ max(918,95+floor(469N/3))+321.

The [upper bound](STREAMS.md) already holds. Run `python stream_slope.py` to check the lower bound. For each gap d from 469 through 937 it finds two incoming cells within Chebyshev distance two. The older word uses A, E or P at digit i between 1 and 6, and the younger uses D or H at digit zero. Supply the A bit when needed. Both local times t and z = t−d+471i are negative. All 469 gaps have witnesses with 469i−3d ≤ 199.

Increase d by 469 and i by three. Decrease t by 2464 and z by 1520. These changes preserve both eight-tick phases. The older pulse moves by 3(142,−24)−308(2,1) and the younger by −190(1,2), both (−190,−380). This extends every witness indefinitely, preserving the inequality. Prepend sufficiently many zero words so that 29+471i+t plus their total duration is nonnegative. The contact then occurs after launch.

For M < 469 take the first multiple d ≥ 469, which is at most 937 and needs at most six extra digits. Otherwise take d = M. Whenever 3M ≤ 469N−199 the witness fits. Thus the leading coefficient 469/3 is sharp for this separation requirement. A shared window alone establishes neither a changed update nor an incorrect answer.

## Five additions suffice to witness the geometric bound

The base search in [audit_slope.py](audit_slope.py) independently checks that **three preceding zero additions suffice** whenever the period M is at least 469. Thus even for streams of just five additions the leading coefficient for complete separation is 469/3, considering periods M ≥ 469. The proof for all finite lists also covers smaller periods. It can require additional words when the selected gap is a multiple of M.

The [469-row witness table](separation-witnesses.csv) gives one counterexample per base gap d. To read a row, use width i+1 or larger. The first three additions are zero. The fourth has input 2^i + 0 if the older pulse is A. Otherwise it is zero, since E and P are clock pulses here. The fifth is zero as well. Every zero addition still includes the six clocks per bit. The time and center refer to the common unshifted integer grid with digit zero at (0,0) and the first activation at file tick 29.

For example, take d = 469 and four-bit operands. The five additions are 0+0, 0+0, 0+0, 8+0 and 0+0. At file tick **545**, the predicted A pulse in digit 3 of the fourth addition occupies (−150,−360). The D clock in digit zero of the fifth occupies (−152,−362) and (−151,−362). All three cells lie in the window centered at (−151,−361). These are the positions under separate evolution. Other cells may already have interacted in a joint simulation.

The first three additions serve a purpose. Removing them would move the selected example to file tick −862. All 469 table entries would fall before launch without any preceding words. Even with two such words, 161 selected entries would be too early. This checks the selected examples only. It does not assert that five is the smallest possible batch.

### Reproduce without the original search

Run `python audit_slope.py` alongside `word-2-0-0.rle` and `separation-witnesses.csv`. The script derives eight phases from the MAP using the nine-cell seed and checks each required orientation. It imports no other project code. The optional `--emit` flag regenerates the CSV.

For each phase p write t = p + 8r and p−d+471i = q + 8b, with p and q from 0 through 7. For a pair of phase cells separated by (x,y) before the site shift, define X = x+142i−b and Y = y−24i−2b. Their position difference is (X+r,Y−r). The integer r must lie in both [−2−X,2−X] and [Y−2,Y+2], with r ≤ −1 and r+b ≤ −1. The verifier finds a solution, reconstructs both pulses, then directly intersects the sets of possible window centers. Only one witness per gap is needed.

With three preceding additions, the file tick is 29+3d+471i+t = 29+4d+z. In the 469 base cases it ranges from 478 to 1,161. Each extension by 469 ticks and three digits **increases** this tick by 356, so the contact remains reachable for every extension. For d = mM with m > 1, use 3m preceding additions and m−1 intervening additions to realize the same two launch times.
