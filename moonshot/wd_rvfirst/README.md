# RV-first search for occulted white dwarfs outside the TOI list

- **Sample:** Gaia DR4 SB1, P 1-8 d, e < 0.05, G < 13, significance > 20, FGK dwarfs, minimum companion mass
  0.45-1.4 Msun: 2,001 stars (`targets_sel.csv`), at most 2 TESS sectors each.
- **Test (`search.py`):** per-event dip depth, largest event left out, within +-0.06 in phase of the companion-behind
  conjunction, with no comparable dip at companion-in-front.
- **Timing control:** of 341 stars whose deepest dip exceeds 1%, 95% have it at companion-in-front and 3 at behind.
- **Result (22 Dec): null.** 1,841 searched, 1,771 usable; 5 hits at behind, against 7 and 7 false alarms at the empty
  phases 0.25 and 0.75. Best hit, Gaia DR4 814930500653673344 (TIC 67958270): 985 ppm against 790 ppm phase scatter,
  only sectors 21 and 48 exist, so there is no independent test. Rejected.
- **Sensitivity (first 250 stars, dips injected after detrending, so optimistic):** about 12%, 32% and 71% recovered at
  500, 1,000 and 3,000 ppm. Occultations by cool white dwarfs (~150 ppm) would be missed.
- **No occurrence limit is claimed:** many companions here are ordinary M or K dwarfs.

## Periods 8-30 d (`targets_long.csv`, up to 8 sectors)
- 684 targets, 618 searched, 498 usable; 72% of injected 1,000 ppm dips recovered (after detrending, optimistic).
- 7 hits at behind, against 4 and 2 false alarms at the empty phases.
- **Positive control:** TOI-5761 is recovered blind as the top hit (z 12.5).
- **New: TIC 238067278**, see `CANDIDATE.md`. The other five hits did not hold up in `followup.py` (few events, or a dip no
  deeper than elsewhere in the orbit); 6400914353937220608 has only 3 events and stays unresolved.
