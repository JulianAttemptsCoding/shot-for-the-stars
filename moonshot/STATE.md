# Moonshot state (claude/moonshot branch)

Separate from the main-checkout discovery loop. Only files under `moonshot/` are written here.
Local-only helpers live in `.moonshot-local/` (git-excluded): `usage.py` (usage meter), `venv/` (numba, wotan, TLS, lightkurve), caches.

## Stop rule
Stop when five-hour usage is 85% or higher, or weekly usage is 75% or higher (`python .moonshot-local/usage.py`).

## Current main track: Gaia DR4 planetary-transit candidates tested in TESS → CTOI packets
Why: Gaia DR4 (Dec 2026) published 1,007 transit candidates (`gaiadr4.vari_planetary_transit`). 482 have no TOI or CTOI within 21". A TESS-confirmed one that was never vetted is a candidate for Julian to submit as a CTOI. See [PUBLISHING.md](PUBLISHING.md).
Pipeline (`moonshot/gaia_transits/`, run from that dir with `../../.moonshot-local/venv/Scripts/python`):
1. `crossmatch.py`: Gaia × TOI/CTOI, plus a Kepler/K2 planet-host cross-match column `pl_name`.
2. `fetch.py`: HLSP light curves into `lc/` (SPOC 2-min > TESS-SPOC > QLP). Progress log: `fetch_progress.log`.
3. `analyze.py [--plots]`: BLS at Gaia alias ratios and stacked-block blind BLS (SDE). Writes `data/results.csv` and `plots/`.
4. `ephem_test.py`: fixed Gaia ephemeris with an empirical null over 200 random phases, giving p-values. Writes `data/ephem.csv`.
5. `tesscut_phot.py ID --merge`: FFI cutout photometry for sectors without HLSP (`lc_cut/`, `lc_merged/`).
QA so far: 21 of 23 known-TOI controls recovered blind at the Gaia period with SDE ≥ 8. In the fixed-ephemeris test controls reach p = 0.005, the floor.

### Candidates
| Gaia DR4 | TIC | Status |
|---|---|---|
| 4716738242723971840 | 369988687 | **Demoted.** SPOC produced TCEs in five DV runs (S28, S29, S68, S69, S1–S69) but it never became a TOI. The DV fit gives Rp = 24.7 Re, b = 0.90 and depth 1.65%, so it is probably a grazing EB. SPOC P = 1.2031024 d |
| 2008099972007162368 | 388560514 | **Lead.** K dwarf, Tmag 13.39. P ≈ 2.7554 d, depth ≈ 9–18 ppt, p = 0.005, no secondary, odd/even 1.6σ. QLP data are S16, S17 and S24 only. Cutout photometry of S57 and S77 is running as an independent test |
| 5618946769512988800 | 415090456 | Weak. F star, one QLP sector (S7). P = 4.63 d, p = 0.005. A VSX δ Sct (Gaia DR3 5618946769512992768) lies within 36" and needs a check. Sectors 34 and 108–111 can be tested with cutouts |

Lessons: (1) if SPOC already produced a TCE but no TOI exists, assume the TOI team rejected the signal. Prefer stars never searched, i.e. fainter stars or FFI-only stars. (2) Gaia periods can be aliases or slightly off; SPOC found 1.2031 d where Gaia's fit gave about 1.1993 d.

## Credit routes checked (21 Dec)
OEIS: AI submissions forbidden. LJCR covering designs: frozen. Gordon AI Results: open but crowded (GSI, kzwrx, FRONTIER). VSX: Gaia DR4 classifies about 315 million variables, so few stars still qualify as new. CTOI: open, with a TFOP co-authorship norm. Details in [PUBLISHING.md](PUBLISHING.md).

## Queue
1. [ ] Finish the fetch (512 stars), run `analyze.py` and `ephem_test.py` on all, and list p ≤ 0.01 targets with planet-like depth and radius.
2. [ ] For each lead: check for SPOC DV or TCE (MAST), cutout photometry of extra sectors, prediction at the Gaia/TESS ephemeris, odd/even, secondary, a transit-model fit giving Rp and b, Gaia RUWE and neighbours (dilution, nearby EBs), and VSX/SIMBAD.
3. [ ] Write a CTOI packet (`moonshot/ctoi/<TIC>.md`) per surviving candidate, with the ExoFOP fields.
4. [ ] Re-fetch stars with no LC (`none`) using TGLC, T16 or cutouts. The fainter stars are less searched.

## Log
- 21 Dec 00:40 UTC: worktree set up and credit routes checked.
- 21 Dec 01:20 UTC: Gaia DR4 transit pipeline built and validated on controls. Candidate 1 demoted (SPOC DV says grazing and 2.2 RJ); candidate 2 is the lead.
