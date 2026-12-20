# Copying one signal to any finite number of outputs

A single Knight can control two clock Knights so that either **two signals leave or everything disappears**. There is no permanent structure. The original rule is unchanged. Every clock is prepared at the start.

[Zero input](off.rle) · [One input](copy.rle) · [Four outputs](four.rle) · [Eight](eight.rle) · [Sixteen](sixteen.rle) · [Five-bit stream](stream.rle)

## Local reaction

Let J(t) be the original J, with J(t+8) = J(t)+(2,1), also defining negative times. Use x to the right, y downwards. The input A(t) is J(t+5). The two clock pulses are B(t) = {(1−y,x−5)} and C(t) = {(x−9,1−y)} for (x,y) in J(t).

At local tick 0 the input encounters B. With input present, by tick 4 only A and C remain on their unchanged trajectories. Without input, B and C cancel completely by tick 13. Each RLE starts 21 ticks before local zero. Read the first pair at file tick 34. The on case starts with 27 live cells.

**A restricted minimum.** Consider a clean one-to-two copier using only initially separated, complete Knights, with a single optional input and a fixed set of clock Knights. With no clock the isolated input always stays one Knight. With one clock the no-input case never goes empty. Thus at least two clocks are necessary. A Knight contains at least nine cells at every phase, so the on case needs at least 27 cells. This construction attains both bounds. The argument does not cover catalysts, other ships, fragments or detectors that ignore waste.

## More copies

For k ≥ 1 put k copies of the two clock lanes along the path of a single input, indexed i = 0 through k−1. Translate each by (8i,4i) and delay it by 32i ticks. No additional data are supplied. At local time t ≥ 32(k−1)+13 an input of 1 leaves exactly

* A(t), and
* C(t)+(0,8i) for each site i.

An input of 0 leaves nothing. This gives **k+1 outputs**. Packing three sites at 24-tick spacing instead fails on both inputs.

## Why the induction works

For t = 0 through 31 consider one active site. In its moving reference frame each future B is a copy of B(t) displaced by a positive multiple of (12,−4). Each future C is displaced by a positive multiple of (0,8), and each past surviving C by a positive multiple of (0,−8). The data pulse stays on its original path. Check the union of both possible active states and the no-site state. For each ray of copies and the others, the program proves that no 3×3 neighborhood sees both. It uses a separating projection or checks the finite prefix of a ray until further distance is monotone. Within a single ray it suffices to fix one index at the origin and test positive index differences. Empty sites before and after the finite array are covered. At the next site the state has the same description, proving the claim by induction with no cutoff on k.

## A whole stream

One may send any finite bit sequence at spacing **64(k+1)** ticks through the k sites. Each bit gets its own clock pairs. Scale spatial coordinates by eight. Every cell belongs to a set v·t + e where v is (2,1), (−1,2) or (2,−1). The eight free phases and 13 transient ticks determine bounded offsets e. Moving a site by i changes an offset by 32i times ((2,1)−v).

For velocities v and w project onto h = v+w. Their squared lengths agree, so h·v = h·w > 0. The time coordinate cancels in the projected difference of two words. The offset extremes occur at the first or last site. Allow 16 times the sum of the absolute components of h for the two-cell safety margin in scaled coordinates. The nine ordered pairs all fit strictly inside the projected spacing at k = 1. Their required spacing grows by at most 64 per extra site. These inequalities are checked as integers, giving the guarantee at every k. The stated spacing is sufficient, with no optimality claim.

## Check it

Run `python copygate.py` and `python check.py` in this directory. The second uses another rule decoder and a neighborhood gather implementation. It checks every cell of every frame of the seven examples, including 10110 on four rails, and both failed 24-tick controls. The large-width claim follows from the finite inequalities, not an extrapolation from sixteen outputs. The optional search script `design.py` recovers the clock geometry from the two-ship table.

[Glider duplication](https://conwaylife.com/wiki/Glider_duplicator) has a long history in other rules. This packet concerns a particular J trajectory and copying law. No claim of external priority, a clock source or computational universality is made.
