# Julian's Knight: side check (read-only use of Codex's rule file)

Codex owns this line of work on `main` (discovery/KNIGHT.md and knight_*). This folder adds one independent check.

**Question:** does the J's 8-tick orbit, a (2,1)c/8 knightship, also run in an outer-totalistic (Life-like
B/S) rule? Codex's log 30 notes that the speed is not new: Lepa, in B2n3/S23-q, already has it.

**Method (`totalistic_check.py`):**
1. Decode the MAP rule from `julian.rle` (copied from origin/main).
2. Simulate the 9-cell J. It repeats shifted by (2,1) after 8 ticks, which validates the decoder.
3. Record all 123 3×3 neighbourhoods queried over one period and group them by (centre, live-neighbour count).

**Result:** 10 of the 12 (centre, count) groups the orbit uses need both outputs. No Life-like rule supports
the J: it needs non-totalistic (isotropic) transitions throughout. This is unsurprising for a rule
constructed around the pattern, but it rules out the J appearing in Life-like rule space.
