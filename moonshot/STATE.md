# Moonshot state (claude/moonshot branch)

Separate from the main-checkout discovery loop. Only files under `moonshot/` are written here.
Local-only helpers live in `.moonshot-local/` (git-excluded): `usage.py` (usage meter), `venv/` (numba, wotan, TLS, lightkurve), caches.

## Stop rule
Stop when five-hour usage is 85% or higher, or weekly usage is 75% or higher (`python .moonshot-local/usage.py`).

## Headline results (21 Dec)
1. **Gaia DR4 spectroscopic orbits weigh 394 TOIs** ([toi_orbits/README.md](toi_orbits/README.md), draft RNAAS note [toi_orbits/NOTE.md](toi_orbits/NOTE.md)).
   - Validated on published masses: HIP 65 A b, WASP-18 b, TOI-5882 b, KELT-1 b and TOI-2119 b.
   - 15 unconfirmed TOIs have brown-dwarf masses of 37–79 M_J. 231 unconfirmed TOIs have stellar-mass companions, i.e. they are probably eclipsing binaries.
   - Prior art checked: the Gaia DR4 transit paper covers only 12 of the 394, including TOI-2836. The exoplanet catalogue covers none of the brown-dwarf TOIs.
   - Publishing route: RNAAS (free, not peer reviewed, 1,500 words, AI disclosure required). This is Julian's call.
2. **CTOI packet: TIC 190943559** ([ctoi/TIC190943559.md](ctoi/TIC190943559.md)).
   - A Gaia DR4 transit candidate on an A star, P = 6.326552 d, 10.7 ppt, Rp ≈ 1.6 R_J.
   - Clean: centroid on target, ρ★ consistent with Gaia, no Gaia orbit.
   - Not yet submitted; Julian needs an ExoFOP account.

## Gaia DR4 transit track: findings
- The Gaia team already checked TESS for its candidates (arXiv:2612.03385: 155 of 362 new candidates show repeated dips). Only a CTOI route remains, for candidates that have none.
- `gaia_transits/nss_check.py`: 26 of the 1,007 candidates have a Gaia SB1 orbit at the transit period.
  - Two are known: WASP-18 and KELT-1.
  - TOI-2836 comes out at about 74–78 M_J.
  - The other 21 are EBLMs. One is TIC 344947332, at 0.16 M⊙.
- Leads killed:
  - TIC 344947332: SB1 orbit, K = 11.7 km/s.
  - TIC 241010085: true period 2.82590 d, not Gaia's 2.8636 d. Transits last only 1.4 h, so it is grazing, and its Gaia RV goodness-of-fit is 23, so it is probably an EB.
  - TIC 110107016 and TIC 263104481: the Gaia paper excludes them via Gaia RVs.
- Still open:
  - TIC 388560514 (K dwarf, depth discrepancy).
  - TIC 415090456 (weak, one sector).

## Current main track (older notes): Gaia DR4 planetary-transit candidates tested in TESS → CTOI packets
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
0. [ ] **Running:** `toi_orbits/fetch_epoch_rv.py` in the background, about 3 h for unconfirmed TOIs and 5 h for all; log in `.moonshot-local/fetch_epoch_rv.log`, resumable. When it finishes: `python fetch_epoch_rv.py --concat`, then `python fit_epoch_rv.py`. QA on known planets (WASP-18 K = 1.78 vs 1.82) and on the SB1 matches (same K?). List PC/APC with K_sig > 5, |quad_sig| < 3 and m2 > 13 M_J. Add the result to README and NOTE.
1. [ ] TOI orbits: check the literature for each of the 15 brown-dwarf TOIs (arXiv and ADS by TOI/TIC). Extend the matching to CTOIs and to Gaia DR4 `EclipsingBinary` photometric orbits vs TOI periods; P_EB = 2·P_TOI or P_TOI flags EBs. Also extend to astrometric `Orbital` solutions.
2. [ ] TOI orbits: build a validation table against the published brown-dwarf catalogue (Grieves/Carmichael/Vowell lists), comparing K and mass.
3. [ ] CTOI packet for TIC 388560514 if the S57/S77 problem resolves (try TGLC). Otherwise drop it.
4. [ ] New-species / Julian's Knight side tracks, if the astro tracks stall. The user suggested both on 21 Dec. Never touch the main checkout; work in moonshot/ only.
5. [ ] Update PUBLISHING.md with the RNAAS route.

## Log
- 21 Dec 00:40 UTC: worktree set up and credit routes checked.
- 21 Dec 01:20 UTC: Gaia DR4 transit pipeline built and validated on controls. Candidate 1 demoted (SPOC DV says grazing and 2.2 RJ); candidate 2 is the lead.
- 21 Dec ~09:40 UTC: NOTE.md trimmed to 1,483 words counting the table (TIC/TFOP columns dropped); bd_rv_phase.png figure added; PUBLISHING.md updated (optional courtesy contact with the TRES team). TIC 190943559 is still unclaimed on ExoFOP. Kepler/K2 extension started (moonshot/kepler_rv): 1,683 KOIs (Kp < 14, CANDIDATE or CONFIRMED) and 975 K2 candidates. The Gaia DR4 positional match (async TAP upload, 6", magnitude check) gives 2,631 matched and 2,570 with >= 6 RVS transits. Lesson: sync TAP-upload jobs truncate at 2,000 rows. Epoch-RV download running alongside the CTOI one (33/188 batches).
- 21 Dec ~09:00 UTC: Gaia DR4 FLAME host masses (data/bd_host_flame.csv). m2 changes by −8% to +29%. 5946 → 86 M_J (boundary), 6218 → 75, 3232 (subgiant) → 46. Controls with FLAME: 852 → 53 (pub 53.7), 2533 → 73 (74.9), 2521 → 81 (77.5). Added as a table column and a sentence in NOTE.md (1,081 words plus table).
- 21 Dec ~08:50 UTC: started the CTOI extension (moonshot/ctoi_rv/ctoi_rv.py ids|fetch|fit). Of 4,315 unpromoted CTOIs, 4,145 have a Gaia id and 3,812 have >= 6 RVS transits; about 3,764 new sources are downloading in the background (~3 h). Next: fit, then the same vetting (lc_vet, arXiv, ExoFOP).
- 21 Dec ~08:40 UTC: download complete (6,850 hosts, 260,709 epochs, 6,672 TOIs fitted). K_lock/K1 = 0.98 ± 0.04 (241). 88 in-phase stellar-mass and 9 antiphase EB flags. NOTE.md rewritten around the 15 new BD candidates (about 1,016 words plus table, abstract 143); references checked with the arXiv API (Carmichael et al. 2020; Lin et al. 2022). exofop_notes_epoch.csv written (121 notes).
- 21 Dec ~08:00 UTC: QA. (1) shuffle_control.py refits 4,919 hosts at random other TOI ephemerides: 0.2 false clean BD-mass detections per trial vs 41 real. (2) lc_vet.py: per-event robust (median/MAD) depths, catalogue-vs-BLS ephemeris choice; measured depths match the TOI depths; controls 852/2521/2533/6285 have no odd-even or secondary. Secondaries: 2473 (692 ± 57 ppm, 12σ), 7697 (407 ± 86, A-star host, plausibly irradiated BD), 6244 (398 ± 91), 2836 (293, 3.3σ). (3) ExoFOP census: TRES has 11–14 spectra each of 2597, 4775, 1818, 6974, 6218, 5613, 5946, 6117 (team probably has orbits); 0–1 spectra for 3232, 2817, 7728, 7584, 6852, 305, 3529, 299, 7891. select_bd.py gives 15 new, phase-pass, unflagged candidates. Outer-orbit cross-match parked (toi_outer/README.md: DR4 exoplanet paper already selects m2 < 30 M_J TBOs).
- 21 Dec ~07:00 UTC: the 5-hour window reset. Epoch RVs: 5,238 sources, 5,182 TOIs fitted. fit_epoch_rv.py now writes ephem_phase_err (the TOI ephemeris projected to Gaia epochs; median 0.002). Noise false alarms among 2,814 clean fits: quadrature-only >5σ in 1 fit. The 4 clean negative-K cases have |K| of 21–36 km/s, so they are real antiphase EBs, not noise. New clean BD-mass PC detections: 7728, 7584, 5613, 305 (R_p 2.2 R_J, suspect), 5946, 7891, 4820, 3529 (80 M_J). arXiv returns 0 hits for all of them (TOI-852/2521 positive controls hit). New lc_vet.py measures per-event odd/even and secondary depths with local baselines after BLS ephemeris refinement. Two bugs fixed along the way: the wotan flatten return value was divided by mistake, and the global fold failed controls. Controls TOI-852 and 2521 now pass (|oe| ≤ 1σ, secondary ≤ 1σ). The full BD list is running.
- 21 Dec ~06:00 UTC: the epoch-RV download was killed by low system memory (host had 1.9 GB free). It was resumed with 3 workers; 132 of 343 batches were already done. The interim fit on 2,765 TOIs gives a false-alarm proxy, quadrature-only >5σ at |K| < 3σ, of 1 in 1,949 clean fits (χ²_red < 2, n ≥ 20). That means about 1 false detection expected among 37 clean K > 5σ substellar-or-near detections. New possible brown dwarfs to vet after the full run: TOI-7728 (35 M_J), 7584 (44), 5613 (45), 6852 (60), 305 (60, R_p 2.2 R_J, so suspect), 5946 (68), 7891 (71), 4820 (79). Rule for the final list: K > 5σ, |quad| < 3σ, χ²_red < 2, n ≥ 20 (TOI-7697 has n = 18 and is flagged), plus an arXiv check.
- 21 Dec ~05:30 UTC: phase test run on every brown-dwarf TOI with epoch RVs. Validation recovers TOI-2119 (e = 0.36) to −1.3 h. Final: 10 new phase-consistent brown-dwarf TOIs (4775, 1818, 299, 6974, 6218, 2817 via SB1; 2597, 3232, 7697, 6244 via epoch-RV fits). Open: 2473 (no RVs), 6887 and 6117 (TOI ephemeris too imprecise). Withdrawn: 1139. NOTE.md table rebuilt.
- 21 Dec ~05:00 UTC: phase check withdraws TOI-1139. TOI-1818 and 6285 pass. TOI-2597 and 7697 are new phase-locked brown-dwarf candidates. The brown-dwarf RV fetch is running (`fetch_bd_rv.py`). NOTE.md still lists TOI-1139 and must be updated once all brown-dwarf TOIs are checked.
- 21 Dec ~04:00 UTC: 219 CTOIs with Gaia orbits (1 SB1 brown dwarf, CTOI 397510904.01). exofop_notes.csv (248 notes ready to paste). Epoch-RV pipeline validated on WASP-18; download running.
- 21 Dec ~03:00 UTC: fetch complete (512). Ran ephem/analyze/rank. Gaia DR4 SB1 check. TOI × Gaia orbit catalogue (394). Draft note. CTOI packet for TIC 190943559. Commits e41c9a5, 0ed70a3.
