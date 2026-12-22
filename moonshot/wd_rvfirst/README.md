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

## Deeper and UV-targeted follow-up (22 Dec)
- **All sectors for 273 stars with weak hits or too little data (`search_results_deep.csv`):** 57 usable, nothing convincing.
  6400914353937220608 has 3 uneven events 0.014 +- 0.002 in phase from the RV conjunction and no FUV data: not claimed.
- **GALEX (`galex_all.py`, `galex.csv`):** 1,913 of 2,685 stars matched, 464 with a usable FUV magnitude. `uv_bright.csv`: 45 stars
  with M_FUV < 13.5 and FUV-NUV < 4.5. TIC 238067278 ranks 5th.
- **Targeted test (`uv_targeted.py`, `uv_targeted.csv`):** dip searched only at the RV-predicted conjunction, all sectors. TIC 238067278 is the only
  star with a dip behind, none in front and z above every off-phase scan: 1,528 ppm observed, 1,641 ppm predicted from FUV.
  The large dips in other rows are ordinary eclipsing binaries (dips at both conjunctions; depths there are clipped at 3%).
- 6307363571022853248 (FUV 16.5, very UV-bright): one noisy TESS sector, untestable.

## Wide sample: UV-bright stars (22 Dec)
- `targets_wide.csv`: 9,248 more SB1 stars (bp_rp to 3, G < 14.5, P 0.8-60 d, e < 0.08, m2min 0.3-1.4). 1,225 have a usable FUV magnitude, 61 are UV-bright.
- `uv_targeted_wide.csv`: no new white-dwarf eclipse among the 61 (about 5 expected if every companion were a white dwarf).
- Two near-misses settled with `local_dip.py` (raw flux, local quadratic baseline): 3654954878986052224 is starspot modulation (99 +- 458 ppm at the
  conjunction; reconfirms the earlier rejection); 4555173255366404224 is an ordinary EB (2.4% behind, 14% in front).
- `tools/tic_by_cone.py` replaces the slow Gaia-to-TIC lookup (25/25 agreement).
- **Rest of the wide sample (`targets_rest.csv`, `search_results_rest.csv`): null.** 8,362 stars, 8,207 searched, 6,650 usable (2 sectors each). 49 hits against 34 and 42
  false alarms. The 13 hits whose deepest dip lay near the predicted time, or that looked odd, were re-measured on raw all-sector data (`auto_vet.sh`): none survives.
  Control: CTOI 290048573 is recovered by the same script. 2012927893204445440 is an ordinary EB with a constant ~15% eclipse.
- **Overall tally:** about 12,000 SB1 stars, giving TOI-5761.01, TIC 238067278, TOI-5307.01, CTOI 290048573.01 and the published TOI-6936.
- **Deep dips near companion-behind (`deep_behind.py`, 95 stars with >3,000 ppm): null.** 81 measured (15 of 96 rows, incl. the added TOI-5307 control, had too little data). Both known systems recovered (TOI-5307, CTOI 290048573).
  5413777831047062016, 2166153699041263360, 4820137033458952960 eclipse on both sides; 1418326710857091840 vanishes with all sectors; 6720708616566593920 has equal dips on both sides (from the 2-sector data).
  4702867967963393664 is an EB with P = 7.1977 d and two unequal eclipses per orbit; Gaia's SB1 period, 3.6215 d, is close to but not exactly half of that.
- Predicted net phase-0.5 dimming (transit minus self-lensing): TOI-6493 +200 to +370 ppm, TOI-5307 -73 to +11 ppm. Neither is testable with the present TESS data.
