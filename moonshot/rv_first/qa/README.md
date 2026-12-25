# Referee check of the short-period SB1 note

Read `VERDICT.md` first. `NOTE_proposed.md` is the proposed replacement for `../NOTE.md`.

`$SQ` is the cache folder (light curves, Gaia tables, epoch velocities). It is outside the repository, in the session scratchpad under `rv_first_qa/`.
A clean-up can delete it; the scripts rebuild it from public data.

| Step | Script | Result |
|---|---|---|
| Gaia sample, un-rescaled significance | `gaia_sample.sh`, `gaia_query.sql`, `sample.py` | `$SQ/sample.csv` |
| TESS-SPOC light curves | `tspoc_lists.py`, `lc_fetch.py` | `$SQ/lc/` |
| Tidal phase test | `fetch_dark.py`, `ellip.py`, `phase_result.py` | `$SQ/res_targets_PDC.csv`, `$SQ/res_controls_PDC.csv` |
| Low-inclination simulation | `lowinc_sim.py` | printed |
| Left-out velocities | `erv_fetch.py`, `holdout_controls.py`, `holdout_rv.py` | `holdout_rv.csv` |
| Daniel's stars | `daniel_match.py`, `daniel_sig0.py` | `daniel_match.csv`, `daniel_sig0.csv` |
| Noise and eccentricity simulation | `noise_sim.py` | `noise_sim.csv` |
| Counts and tables | `summary_qa.py`, `checks.py`, `null_h3.py`, `star_table.py` | `star_table.csv` |
| Prior art | `novelty.py`, `novelty2.py`, `novelty3.py`, `novelty_arxiv.py` | printed |

`noise_sim.csv` is from `noise_sim.py $SQ/sample.csv $SQ/erv 45 --b` (circular orbits). The constant-star trials are from `noise_sim.py $SQ/sample.csv $SQ/erv 12`.

`novelty.py` stops with an error in its arXiv part; `novelty_arxiv.py` replaces that part.

## Still to run: wrong-period null test

Needs about 300 MB, so the queue wants about 2.5 GB free. Run from the worktree:

```
python .moonshot-local/slot.py --mem 300 -- python moonshot/rv_first/qa/ellip.py "$SQ/sample.csv" "$SQ/lc" "$SQ/ellip_null1.csv" "$SQ/ids_targets.csv" --pfac 1.0371
python -W ignore moonshot/rv_first/qa/phase_result.py "$SQ/sample.csv" "$SQ/ellip_null1.csv" "$SQ/res_null1_PDC.csv" PDC
```

Expected if the test is sound: about 1 signal among 141 stars, against 12 at the true periods.
