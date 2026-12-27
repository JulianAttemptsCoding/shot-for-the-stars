# Refining Heilbronn configurations

The question is whether a subset, an extra point or a change of region
followed by local optimization improves an entry at https://math.tejstead.com/heilbronn/.
The input is the public tejstead/heilbronn-site archive at commit
498c58b436342e2b525a49d6d7a167fc75a9aa61, saved as W/sources.zip.
Read only its canonical JSON. The published points retain their original credit.

Run `python -I moonshot/heilbronn/refine.py W` through the job queue.
Each trial solves linearized signed triangle constraints with a bounded step,
then recomputes every triangle and the actual region area. For convex regions
the denominator is twice the hull area. The output in W/trials is resumable.
A file W/STOP interrupts the batch. The small triangle controls passed.

Run `python -I moonshot/heilbronn/exact.py W DEST W/fresh.zip` on a fresh
archive and an empty staging directory. This independently checks integer
determinants, integer hull area, region constraints and the current record.
For the disk compare exact areas before division by pi. The coordinates
use 30 decimal places for interchange. Optimization uses double precision.
Known answers passed and five malformed or infeasible cases failed.

On 26 December the first trial, starting with the circle n=96 data of
Marc-Emmanuel Coupvent des Graviers, beat the archived convex n=96 value
by 3.27731%. Refinement contributed 0.02209% relative to merely changing
the region.

All 173 trials completed. On 26 December 2026 a second download of main
matched the input commit. The live coordinates agreed in each of the six
improved cells. The sole open PR 974 did not change coordinates.
Run `python -I moonshot/heilbronn/audit.py DEST W/fresh.zip` for an independent
decimal shoelace and gift-wrapping check. Both methods agree exactly. Gains
over the table range from 0.7191% to 3.2774% (upper bound rounded up).
The gains beyond deletion or conversion alone range from 0.0220% to 0.9957%.
The required PR is on hold. No official CI code executed and nothing sent.
