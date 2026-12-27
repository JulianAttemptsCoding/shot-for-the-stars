# Moonshot state (claude/moonshot branch)

Separate from the main-checkout discovery loop. Only files under `moonshot/` are written here.
Local-only helpers live in `.moonshot-local/` (git-excluded): `usage.py` (usage meter), `venv/` (numba, wotan, TLS, lightkurve), caches.

## Stop rule
Stop when five-hour usage is 85% or higher, or weekly usage is 75% or higher (`python .moonshot-local/usage.py`).

## Headline results (21 Dec)
0. **New-species route opened** ([new_species/README.md](new_species/README.md)): 35 genome-complete unnamed archaea, draft protologues for two jellyfish *Nitrosopumilus*.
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
- **NEW (21 Dec ~18:15 UTC):** `wd_candidates/`. Antiphase-RV TOIs with no eclipse at phase 0.5 point to hidden white dwarfs. **TOI-5761.01** (K1V at 193 pc; Gaia SB1 K1 = 35.98 ± 0.39, significance 92) has a 0.59 Msun companion, a flat-bottomed 3.7 ppt dip with ingress ≤ 10 min and no phase-0.5 eclipse, so T_wd ≈ 15,000 K. No prior art. Test: UV/blue spectrum. TOI-5269.01 (A star, 0.3 Msun) is weaker. Next: run the same antiphase + phase-0.5 screen on the CTOI and Kepler/K2 fits.
- **NEW HEADLINE (21 Dec ~17:45 UTC):** `kepler1541/`. Kepler-1541 b (a validated "planet") is the occultation of a cool white dwarf. The Gaia DR4 RVs give M2 = 0.55 [0.49, 0.64] Msun and put the star in front of its companion at the Kepler event (97% of bootstraps; the SB1 catalogue elements agree independently). The Kepler light curve is flat at phase 0.5 (−23 ± 16 ppm), as self-lensing cancellation predicts; T_wd ≈ 4,700 K. The Gaia DR4 BD paper (2612.06171 §6.2) used astrometry only and called it a transit. Draft RNAAS note at kepler1541/NOTE.md (~800 words).
0. [x] CTOI and Kepler/K2 fetches done. Fits and screens recorded (`ctoi_rv/`, `kepler_rv/README.md`): Kepler/K2 has 22 clean flags, 6 of them beyond the Gaia SB catalogue. EPIC 212535959.01 is an eccentric EB, not a WD. ExoFOP notes in `kepler_rv/exofop_notes_kepler.csv`.
1. [x] Kepler/K2 validation: EPIC 212036875 recovered (45 vs 51 MJ). EPIC 220397060.01 is 93 ± 14 MJ (boundary), no prior art found.
2. [x] Stellar-mass detections listed as EB false positives (TOI, CTOI and Kepler ExoFOP note CSVs).
3. [x] CTOI packet for TIC 388560514 written (`ctoi/TIC388560514.md`), second tier. S57/S77 cutouts are zero-filled (target off the science pixels), not a non-detection. The dip is on the target (Gaia photometry plus difference image), Gaia RVs give M₂ sin i < 73 M_J, and the host is a dwarf by transit density. Caveat: 3.6σ phase-0.5 dip in S17 only.
4. [x] Julian's Knight side check (`knight/`): the J orbit is impossible in any Life-like rule (10/12 neighbourhood groups inconsistent). Codex owns the rest.
5. [ ] **New species (`new_species/`):** 35 unnamed archaea with complete genomes from Sanger ASG hosts, all clear of Pallen r202/r214, the SeqCode Registry and the literature; ANI < 95% to every named relative. Draft protologues: *Nitrosopumilus cotylorhizae* and *N. medusicola* (jellyfish). Next: phylogenomic tree, AAI, 16S identity, read coverage, then a packet for Julian (ASG courtesy email, journal, registry).
6. [ ] **Dark companions (`hidden_wd/`):** 17 circular Gaia SB1s with M2,min > M1. Top: Gaia DR4 5996887295822366976 (K dwarf, P 2.75 d, DPAC M2 1.27 [1.22, 1.32], astrometric i = 92 ± 3°). Star is 3% spotted-variable, so TESS tests are inconclusive. Next: SIMBAD/literature when CDS is back (cdsxmatch/tapvizier timed out 21 Dec ~19:20 UTC); vet the 3 M-dwarf + massive-WD combined solutions; GALEX UV screen of the 10,153 via the CfA VizieR mirror (single positions, background).
7. [ ] Optional: protologues for the peanut-worm (HKST03), sea-mouse and ciliate-methanogen candidates.
Done: published-K validation (toi_orbits/validate_published_K.py, 21 Dec ~16:30 UTC); NOTE.md (RNAAS draft); PUBLISHING.md.

## Log
- 21 Dec ~18:50 UTC: CTOI fit complete. 3,041 fitted; 46 clean in-phase detections, all stellar except CTOI 63940954.01 (a RAVEN "high-probability planet", K ≈ 6 km/s at the transit period, ≳ 75 MJ; it is the global RV periodogram peak among 20,000 trial periods). ctoi_rv/exofop_notes_ctoi.csv has 46 notes. No antiphase CTOIs. TOI-5761 Keplerian: e = 0.03, occultation at +0.002 in all bootstraps, M2 = 0.58 Msun. The Kepler-1541 note is now a two-system note (Kepler-1541 b + TOI-5761.01), with a 2x3 figure. Gaia DR4 DataLink has no XP_SAMPLED (only MEAN_SPECTRUM_XP coefficients), so the XP blue-excess test was skipped.
- 21 Dec ~17:45 UTC: Kepler/K2 x Gaia DR4 SB1 period match (kepler_rv/match_orbits.py): 50 matches vs 0.1 ± 0.3 in a shuffle control. 43 stellar-mass and 5 SB2 among CANDIDATEs (likely EBs), 1 BD (EPIC 212036875, published 51 MJ; Gaia 52 MJ). The one CONFIRMED hit, Kepler-1541 b, became the kepler1541/ result (RV phase 0.488 ± 0.006 antiphase; Keplerian bootstrap; 17-quarter Kepler LC; self-lensing model; WD Teff; refs checked on arXiv; Kawahara+2026 SLB paper 2612.16695 does not mention it). The downloads were killed for low memory at 140/188 (CTOI) and 64/106 (Kepler); restarted sequentially (task bnv3jfugm).
- 21 Dec ~16:30 UTC: published-K validation. 95 TOIs with an archive pl_rvamp > 300 m/s, 69 clean fits: pull median −0.07, robust σ 0.89; 11 with K_pub > 3σ_Gaia give K ratio 1.04 ± 0.14. Both >3σ outliers are eccentric (HAT-P-2 b, TOI-2005 b), where the circular phase-locked model fails. Sentence added to NOTE.md (~1,468 alphanumeric tokens incl. draft header). Interim fits: CTOI 1,641 fitted, 40 clean stellar-mass detections, 0 BD-mass; Kepler/K2 945 fitted, EPIC 212036875 b (published BD) recovered at 45 MJ, the other 28 clean detections are stellar (>93 MJ).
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
- 21 Dec ~20:30 UTC: Knight side check committed. Kepler/K2 final fit (2,304) done: EPIC 212535959 is an eccentric EB. New-species funnel built: GTDB R232 → 63 → 35, Pallen r214 check (GW2011-AR10 already *Ca.* Lagufarcha urafana), SeqCode Registry, Sci Adv 2026, genome notes and DToL policy checked; skani ANI QA passed; protologue draft written.
- 21 Dec ~21:00 UTC: jellyfish protologue got GTDB tree placement and 16S. New track `hidden_wd/`: async Gaia TAP gives 29,159 circular SB1s, narrowed to 17 dark-heavy. Top K dwarf + 1.27 Msun dark companion (edge-on), but the star is spotted (Gaia epoch phot rms 3%). PUBLISHING.md: SeqCode route added.
- 21 Dec ~22:00 UTC: XP blue-excess test for TOI-5761 is inconclusive (control spread 3.8% at 400–450 nm vs predicted 2.0%). CDS (SIMBAD, XMatch, TAPVizieR) still serves a maintenance page; retry literature checks later, testing one query first. START_HERE.md written for Julian.
- 21 Dec ~22:45 UTC: `kepler_eb/` done. 243 Kepler EBs with Gaia SB1 orbits; antiphase systems are explained by evolved primaries (22/33) or deep stellar eclipses (4 dwarf-like ones, depths 1.8–14.7%). No hidden WD. This supports the rarity of the Kepler-1541/TOI-5761 configuration.
- 21 Dec ~23:20 UTC: TIC 388560514 resolved into a second-tier CTOI packet (hot-Jupiter size, P 2.75550 d). Caveat: 3.6σ phase-0.5 dip in one sector. The WD note sign conventions were also tightened.
- 21 Dec ~23:45 UTC: second-pass species prior-art check. GTDB singleton clusters, LPSN, literature and registry are clean, except a private draft 'Nitrosopumilus chromitolerans' (registry 49894) whose type genome can't be seen. Flagged in new_species/README.md.
- 21 Dec ~23:55 UTC: antiphase test on Gaia DR4 transit candidates with SB1 orbits: 2 of 22 antiphase, both mundane (Gaia caught an EB secondary eclipse; eccentric/evolved). Recorded in wd_candidates/README.md.
- QA: all 30 rows of the BD note table match data/bd_candidates.csv (P, K, m2). The 15-candidate list equals new ∧ phase pass ∧ no hard flag.
- 22 Dec ~00:20 UTC: self-lensing search for Gaia DR4 5996887295822366976: no detection, red-noise-limited, not robust to the detrending window. Recorded in hidden_wd/README.md. The dark-companion track stays parked (needs spectra).
- 22 Dec ~00:50 UTC: `gaia_eb/` done. 10,175 Gaia DR4 EBs with SB1 orbits; 97% of near-MS circular single-eclipse systems are in phase, which validates the convention. Antiphase cases are deep (Algol/evolved), and the route can't see WD occultations (< 0.1% in G). Validation sentence added to the WD note. RNAAS limit checked: 1,500 words including references; both notes are < 900.
- 22 Dec ~01:40 UTC: TOI-5269.01 rejected (V-shaped dip, 3.6σ phase-0.5 dip, irradiation peak at the dip: a grazing A+M EB). Positive control TOI-5761 is box-shaped (ingress 1 ± 6.5 min). TOI-5761 phase 0.5 is systematics-limited (±500 ppm), and a caveat was added to the WD note.
- 22 Dec ~02:00 UTC: prior-art refresh for the 15 BD candidates. Šubjak et al. 2026 (A&A 709, A130; source TICs checked), Zhang et al. 2026 (TOI-4776/5422), Vowell et al. 2025 (11 BDs) and TOI-6884b contain none of them. CTOIs: only 2 BD-boundary companions (63940954.01 at 72 M_J, 199735531.01 at 90 M_J), both already covered.
- Gaia transit leads exhausted: TIC 288238925 (TESS SNR 4.2, noise) and TIC 14277809 (SNR 6.3, two transits, odd/even 2.5σ, Gaia's 11 ppt signal absent in TESS) dismissed.
- 22 Dec ~02:30 UTC: Kepler-1541 beaming test consistent but not significant (701 ppm at 175° vs predicted 650 ppm at 180°, red-noise-limited). OUTREACH.md drafted (3 courtesy emails, unsent). OEIS route checked and rejected (frontier prime searches; easy ones are being edited by others).

- 22 Dec: rv_first/ RV-first BD search -> transit-rate test: DR4 SB1 BD-mass orbits at P<2 d are mostly spurious (0 TOIs vs 32-115 expected; e control 3% vs 41% circular). Draft RNAAS #3 in rv_first/NOTE.md. TESS check of 256 clean P>=3 d targets running.
- 22 Dec: dark companion 5996887295822366976: astrometric and SB1 orbits consistent (a1 0.149 vs 0.145 mas), inner binary ruled out, but probably in the Shahaf+2026 triage living catalog (AMRF ~0.8); low priority. LaTeX manuscripts for the 3 notes committed.

## FINAL STATUS (22 Dec, stopped at Julian's request)
- Ready for Julian, see START_HERE.md and PUBLISHING.md:
  - 3 RNAAS drafts, each as NOTE.md + note.tex + note.pdf (AASTeX v7): kepler1541/ (white dwarfs posing as planets),
    toi_orbits/ (15 brown-dwarf candidates), rv_first/ (short-period Gaia DR4 brown-dwarf orbits are mostly spurious).
  - ExoFOP notes CSVs, CTOI packets (TIC 190943559, TIC 388560514), species protologue (new_species/), OUTREACH.md
    drafts (unsent).
- Unfinished: TESS check of the 256 clean P >= 3 d brown-dwarf orbits.
  - Light curves are now all cached in .moonshot-local/rvfirst_tess, fetched by moonshot/tools/tess_direct.py: direct
    HLSP URLs, about 100x faster than the portal.
  - The analysis was stopped before it finished. 29 stars analysed earlier showed no dip at the predicted conjunction.
  - To finish, run in moonshot/rv_first: `../../.moonshot-local/venv/Scripts/python tess_confirm.py $(cat ../../.moonshot-local/rvfirst_list.txt)`
- Waiting on others: SIMBAD/CDS (down all session) and the Shahaf+2026 living-catalog DOI.

## RESUMED 22 Dec 00:31 PST (Julian): budget = stop at 65% weekly (35% left), paced linearly to 12:30 PST; 5-h window cap 85%. Gate: `python .moonshot-local/pace.py` (GO / SLOW s / PAUSE5H s / STOP).
- Queue: (1) finish TESS check of 256 clean BD orbits from cache (rvf_chunk*.txt); (2) next search TBD.
- 22 Dec 01h: TESS check of 256 clean BD orbits DONE, null (99.5% recovery of 1% dips in 216 stars). Queue: (1) wd_rvfirst: 2,001 targets, fetch running (.moonshot-local/wdrv_fetch.log; relaunch tools/tess_direct.py if killed, it resumes), then `python search.py`; first 250 stars: 1 hit = false-alarm level; recovery ~12/32/71% at 500/1000/3000 ppm. (2) improve recovery if cheap.
- 22 Dec 01h: wd_rvfirst P 1-8 d DONE, null (5 hits vs 7/7 false alarms). Queue: same search at P 8-30 d (targets_long.csv; cache .moonshot-local/wdlong_tess; positive control TOI-5761).
- 22 Dec 02h: P 8-30 d search DONE. NEW strong WD candidate TIC 238067278 (wd_rvfirst/CANDIDATE.md). Queue: (1) add it to kepler1541/NOTE.md (3 objects, <=1500 words, one figure), rebuild PDF; (2) re-search 1-8 d stars and 6400914353937220608 with all sectors (only 2 used before); (3) SIMBAD check when up.
- 22 Dec 02h30: kepler1541/NOTE.md now covers three white dwarfs (3-row figure, 143-word abstract, ~1,270 words). EB catalogue check redone with working controls (tools/eb_catalogs.py). When rebuilding this note pass `--figure kepler1541.png`. Queue: (1) all-sector re-search of the 1-8 d sample (only 2 sectors used) and of 6400914353937220608; (2) SIMBAD when up.
- 22 Dec 02h: deep re-search null; UV-targeted test of 45 UV-bright stars: only TIC 238067278 passes. Queue: (1) WIDE sample (wide.csv: bp_rp to 3, G<14.5, P 0.8-60 d, m2min 0.3-1.4) -> GALEX -> TESS for UV-bright; plus TESS search of red dwarfs regardless of UV.
- 22 Dec 02h30: BREAKTHROUGH in wide search, red part: CTOI 290048573.01 and TOI-5307.01 are eclipsed white dwarfs (wd_rvfirst/PLANET_CANDIDATES_ARE_WDS.md); TOI-6936 blind recovery of a published one. Queue: (1) after GALEX: TESS for the remaining ~8,360 wide stars, UV-bright and largest ptr first; (2) rewrite the WD note around 5 systems (Kepler-1541, TOI-5761, TOI-5307, CTOI 290048573, TIC 238067278; cite Motherway); consider a full paper; (3) re-screen TOIs/CTOIs at the Gaia ephemeris instead of the listed one; (4) SIMBAD.
- 22 Dec 03h: note now covers FIVE white dwarfs (5-row figure). Fixed a model-table column bug (da_models.py): TIC 238067278 FUV temperature is 19,100 K, not 20,700 K. TOI-5307: MuSCAT2 observers suspected a WD in 2022 (credit them). NEXT: GALEX for wide sample -> TESS for the remaining ~8,360 stars (UV-bright + largest ptr first).
- 22 Dec 03h: UV-bright wide stars (61): null. Running: TESS for the remaining 8,362 wide stars (.moonshot-local/rest_fetch.log, targets_rest.csv, cache rest_tess). NEXT: search.py in 4 shards on targets_rest.csv, then followup/rv_check/vet_wd/local_dip on hits.
- 22 Dec 03h40: rest search batch 1 (1,205 usable stars): null (auto_vet.sh vets hits; control recovered). NEXT: when rest_fetch*.log finish, run search on new stars (OUT=restpN_k.csv), rest_combine.py, auto_vet.sh on hits.
- 22 Dec 04h30: WIDE SEARCH COMPLETE, rest null. NEXT: (1) TOI/CTOI re-screen with period and phase free (imprecise ephemerides); (2) joint light-curve + RV + lensing model of CTOI 290048573 (double eclipse gives masses/radii).
- 22 Dec 04h30: TOI/CTOI re-screen at free period: NEW TOI-6493.01 = M dwarf + ~6,300 K WD (added to note, PDF rebuilt). Figure row, OUTREACH item 4 and ExoFOP row done; arXiv:2607.23781 checked (only says strongly chromatic). Joint model of CTOI 290048573 done: phase-0.5 dip downgraded to TENTATIVE, R2 0.012-0.018 Rsun. NEXT: (1) apply the same robustness test (phase5_robust.py) to the phase-0.5 limits quoted for TOI-5307, TOI-6493, TIC 238067278; (2) final consistency read of kepler1541/NOTE.md; (3) SIMBAD check if up.
- 22 Dec 05h: robustness tests done on all TESS systems: main dips all hold; TIC 238067278 'brightening' withdrawn; note trimmed. NEXT: (1) TOI-6493/5307 predicted WD transit + lensing vs data; (2) other re-screen systems showing both eclipses with M2>=M1 (CTOI list); (3) SIMBAD (still 404).
- 22 Dec 05h45: deep-behind list null. NEXT: SELF-LENSING SEARCH (selflens/): Gaia SB1/AstroSpectroSB1 orbits P 15-1000 d with dark 0.45-1.4 Msun companions; brightening pulse when companion is IN FRONT, time predicted by Gaia.
- 22 Dec 06h: selflens/ target list + plan done (2,143 stars), download running into .moonshot-local/sl_tess. NEXT: write selflens/search.py (matched pulse at predicted crossing, null = random phases, inverted sign and injections); check controls first.
- 22 Dec 06h30: self-lensing search null (3% sensitivity). NOW: occultation search P 30-300 d; downloading plan_BACK into sl_back/. NEXT: run search.py logic with sign flipped (dip at Tback), null + injections, vet hits against epoch RVs + GALEX.
- 22 Dec 07h: wide-orbit occultation search null for WDs. By-product: long-period EBs with Gaia orbits, some in no catalogue (selflens/eb_known.csv). NEXT: vet the 'new' ones by plot (repeat dips, right star via centroid), then full EB search at companion-in-front in all SB1 P 30-300 d; possible RNAAS note.
- 22 Dec 07h15: 28 of 30 uncatalogued long-P EBs vetted OK. NOW: downloading plan_FRONTALL into .moonshot-local/sl_fall (tic_by_cone then fetch.py, max 4 sectors). NEXT: front-eclipse search, catalogue check (eb_known.py/VSX/DR4), then M2-R2 for the double-eclipse ones; candidate RNAAS note no. 4.
- 22 Dec 08h20: front-eclipse search: 10 uncatalogued low-mass (m2min<0.3) long-P EBs pass all-sector vetting. Download ~80% done (plan_fsort.csv order = m2 ascending). NEXT: finish download, run front_search on all, known_check, allsec+verdict on new ones, then radii.
- 22 Dec 09h10: full front-eclipse search done: 72 uncatalogued long-P EBs pass vetting (selflens/lowmass_vet.csv). NEXT: prior-art search (papers, SIMBAD), then light-curve fits for M2-R2, priority m2<0.35; then draft RNAAS note no. 4.
- NOTE prior art: Zenodo 25226268 = 23 EBs by the same method (Gaia DR4 orbits x TESS); compare IDs and cite.
- 22 Dec 10h: Zenodo sweep: 48 of the 72 EBs already listed by others; 24 left (selflens/front_final.csv). NEXT: (1) rerun zenodo_sweep.py for the 174 unread files (cached, resumes); (2) run it on the IDs of ALL draft notes (Kepler-1541 b, toi_orbits, rv_first) before Julian submits anything; (3) M2-R2 fits for the unlisted ones with m2<0.35; (4) decide on note no. 4.
- 22 Dec 09h57: prior-art audit of all drafts done (priorart/README.md). WD note stands and gained TRES + g/i support for TOI-5761. TOI brown-dwarf note ON HOLD (3 of 15 unreported, 3 blended). Both CTOI packets withdrawn as new. NEXT: (1) check rv_first's transit controls and `exofop_notes*.csv` masses for blended hosts (imaging companions <1"); (2) M2-R2 fits for the 10 unlisted EBs with m2<0.35 (selflens/front_final.csv), check imaging/blends first; (3) decide note no. 4.
- 22 Dec 10h25: blend flags added to all ExoFOP drafts. M2-R2 measured: 8 clean unlisted companions, 0.24-0.48 Msun, P 30-70 d (selflens/mass_radius.csv, README table). NEXT: (1) re-measure a published long-period EB as control; (2) check Baraffe radii against the real table; (3) SIMBAD if up; (4) draft RNAAS note no. 4 (kepler-style table), prior-art via priorart/README.md.
- 22 Dec 10h45: published control passed; RNAAS note no. 4 drafted and built (longp_eb/). NEXT: (1) independent pipeline check: refit the 8 with the other light-curve product (QLP vs SPOC); (2) SIMBAD if up, for all notes; (3) literature search by TIC/HD name for the 8; (4) final read of kepler1541/NOTE.md.
- 22 Dec: note 4 finalised (SPOC vs QLP agree <4%, exposure bug fixed). NEXT: (1) final read of kepler1541/NOTE.md against its scripts; (2) SIMBAD when up, all notes; (3) M2-R2 for the listed long-P EBs is others' ground, skip.
- 22 Dec: white-dwarf note checked: all six companion masses reproduce. TOI-5761 depth was diluted; now 4,400 ppm, T_WD ~17,300-19,900 K, NUV ~17, phase 0.5 140±250 ppm. TIC 238067278 depth is already corrected. NEXT: (1) redraw the TOI-5761 figure panel from PDCSAP only; (2) check rv_first/NOTE.md numbers the same way; (3) SIMBAD when up.
- 22 Dec: white-dwarf note cut to 1503 words including references; TOI-5761 panel redrawn from PDCSAP only (`wd_candidates/toi5761_pdcsap.py`). NEXT: (1) check rv_first/NOTE.md numbers against its scripts and its length; (2) SIMBAD when up.
- 22 Dec: rv_first/NOTE.md verified: every tabulated number reproduces; three text counts changed to the TESS-observed sample (138, 168, 22). About 1,100 words, under the limit. White-dwarf note 1,497 words. NEXT: (1) SIMBAD when up, all notes; (2) bring START_HERE/PUBLISHING into line; (3) final status by 12:30 PST.
- 22 Dec 11h30: SIMBAD check DONE through mirrors, all stars in notes 1 and 4. TIC 198362901 was already known (SuperWASP EBLM, wrong period); notes corrected; 23 systems remain unlisted. NEXT: final status, stop.

## 24 Dec 2026, evening: new phase (Julian: many subagents, no usage limit, finish the papers, then more projects that carry Julian's name)
Shared rules for agents: `.moonshot-local/BRIEF.md`. Heavy jobs go through `.moonshot-local/slot.py`. Agents write only in their own folders; the lead commits.

**Open problems found by the novelty re-check on 22 Dec (`priorart/novelty_recheck.py`):**
- Paper 3 (`rv_first`): Zenodo 25245690 (N. Daniel, 15 Dec) ran a similar test and finds from tidal brightness phases that most testable orbits are REAL. Our "spurious" claim is unproven until tested on our own sample. **Do not submit.**
- Paper 1 (`kepler1541`): Zenodo 25228568 (Daniel) and 25304384 (van Dam) already list TOI-5761, 5307 and 6493 as stellar-mass companions. Credit needed.
- Paper 2 (`longp_eb`): TIC 46744354 is "EP" in a Gaia DR4 classifier according to Zenodo 24876885. Check.

**Agents, wave 1:** paper checks in `rv_first/qa`, `kepler1541/qa` (rv_, phot_, novelty_), `longp_eb/qa` (fit_, novelty_). New projects: `doubles`, `clusters`, `dwarfs`, `vsx`, `packings`, `tables`, `ca_ships`.
**Closed route:** OEIS forbids AI-assisted submissions (oeis.org/wiki/Use_of_AI_for_OEIS_Submissions_is_Forbidden).
**Wave 2 ideas:** species names (SeqCode), elliptic curves of given torsion and rank (Dujella's lists), peculiar galaxies, named graphs, chaotic flows, planetary nebulae.

**24 Dec, 17:55 PST. RNAAS is closed to papers 1 and 2.** Editorial of 29 Oct 2026 (doi 10.3847/2515-5172/aeba86), read in full: no small sets of TESS/Kepler candidates or eclipsing binaries; same practice for AI-assisted notes on a few Gaia stars. Both become full-length papers if they pass the checks; `START_HERE.md`, `PUBLISHING.md` and `OUTREACH.md` corrected. VSX accounts reported closed since 14 Dec (agent report; pages refused my requests, so unconfirmed). La Jolla covering repository froze on 1 March 2026.

**24 Dec, 18:25 PST.** All 13 agents were cut off by the 5-hour limit at 18:00; work saved, nothing left running. Julian asked for fewer agents at once. Now about 3 at a time, in this order: (1) paper 3 claim test, paper 1 novelty, paper 2 novelty; (2) paper 1 orbits and photometry, paper 2 refit; (3) projects one or two at a time.

**24 Dec, 18:56 PST. Priority check at the sources (checked by the lead, not only by the agents).**
- TOI-5761.01 as a white dwarf behind its star: W. C. W. Fung, SkyDex, posted 17 Dec 12:20 UT (https://skydex.org/gaia-dr4-548058859427458688); MV2 of Munim, GitHub commit 88e7ecb2 of 16 Dec 08:17 UT (munimtechnologies/gaia-orbit-transits), which also has TOI-6493.01. Our first commit was 21 Dec 18:03 UT.
- `gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0.white_dwarf_candidate` is true for Kepler-1541, TOI-5761 and TOI-6493, false for CTOI 290048573; no row for TOI-5307 and TIC 238067278.
- TIC 46744354: Zenodo 24874720 (Mukhanov, 5 Dec 20:44 UT, superseded version 1), P 43.06372 d, same eclipses. TIC 67669587: tagged #eclipsingbinary on Planet Hunters TESS Talk from 26 Nov 2020.
- Plan: paper 1 rewritten around Kepler-1541 (dip = occultation), TIC 238067278 and CTOI 290048573. Paper 2 keeps the measurements, credits three earlier listings. Paper 3: tidal phase test in `rv_first/qa/` replaces the transit count as the main argument.
- The Gaia DR4 x TESS field is crowded with AI-assisted searches. New projects should favour other fields.

**24 Dec, 19:28 PST. Three paper checks finished** (5-hour limit at 95%; pause until the reset at 23:20).
- **Paper 3** (`rv_first/qa/VERDICT.md`): claim right for the sample, old argument insufficient. About 6% of the 537 orbits are real, at most 16%. Lead's own check (`lead_check_rv.py`): left-out velocities follow the published orbits no better than random phases (53 stars, +0.3 sigma; 29 secure binaries +4.9 sigma); K/sigma_K from the raw epochs agrees with the un-rescaling formula within 3% and is below 10 for 98% of those faint stars, against 0% in the catalogue. Open: wrong-period null test (queued), lead's own tidal check.
- **Paper 1** (`kepler1541/qa/novelty_check.md`): four of six already called white dwarfs by others. Agent reports, not yet checked by the lead: Stinga (Zenodo, 5 Dec) marked TOI-5761 and TOI-5307 "occultation"; Canli noted the conjunction of Kepler-1541 on 23 Dec, after our commit of 21 Dec. The rewrite must explain the 180-degree ambiguity of the Gaia paper. Contact Schwarz, Barkaoui, Murgas and Latham before using their unpublished ExoFOP data.
- **Paper 2** (`longp_eb/qa/novelty_check.md`): four of eight listed earlier. Of all 72 systems: 46 listed, 6 unconfirmed candidates, 20 not found.
- **tables:** the search program failed its control (10 words where 12 are known, 144 points), so it was not started. Fix first.
- **ca_ships:** range-2 spaceship search runs unattended tonight. Its finds are unverified until a second simulator confirms them.

**24 Dec, 23:30 PST. Weekly limit nearly used up (98%); next restart 26 Dec 08:07 PST.**
- **Paper 3 rewritten** (`rv_first/NOTE.md`, 1,227 words, PDF built; old version kept as `NOTE_old_transit_version.md`). Wrong-period control at 1.0371 P: 0 of 72 sensitive stars show a signal, 5 of all 151 do (3 near the predicted phase). `qa/lead_check_phase.py` (second version of the tidal test) is written but has not run: too little free memory.
- **Confirmed at the source:** Dmitriev, Zenodo 25322567, 17 Dec, lists TIC 389013422 (P 39.542 d).
- **Priority dates are not proven yet:** `priorart/push_times.csv` shows the branch was public from 21 Dec 08:45 UT, but the first logged push that contains the Kepler-1541 and TIC 238067278 results is 25 Dec 02:56 UT. The log may be incomplete. Check before claiming priority over Canli (23 Dec).
- **Ten agents** were started or resumed at 23:21-23:25 (paper 1 orbits and photometry, paper 2 refit, ca_ships, doubles, tables, packings, polyforms, primes, new_species). Their results are not reviewed.

**24 Dec, 23:34 PST. Stopped at Julian's request: no agents, no jobs, no timers.** To continue, in this order:
1. Packings: check the values in `packings/unverified/` with a separate program in 50-digit arithmetic and against the live page.
2. Paper 3: run `rv_first/qa/lead_check_phase.py`, look at the PDF, re-check novelty on the day of submission.
3. Paper 1: finish `kepler1541/qa/` for Kepler-1541, TIC 238067278 and CTOI 290048573, then rewrite around these three. Settle the public dates first.
4. Paper 2: credit the four earlier listings, finish the refit in `longp_eb/qa/`, correct the text.
5. Moving patterns: confirm the finds with a second simulator, then choose names.

**25 Dec, 00:45 PST. Finalized at Julian's request (no agents).**
- **Paper 1** rewritten around Kepler-1541, CTOI 290048573 and TIC 238067278. Separate orbit and photometry programs agree with it. M dwarf mass of CTOI 290048573 corrected from 0.38 to 0.318 Msun, companion 0.58.
- **Paper 2** rewritten. All eight systems refitted with a second program and Gaia epoch velocities; four show secondary eclipses. Control TIC 320687387: mass right, radius 8% low.
- **Paper 3**: second program confirms the same 5 of 72 stars; two sentences corrected.
- **Novelty sweep** `priorart/sameday.py`: 490 files of 135 Zenodo records since 22 Dec, no competing claim found.
- **Patterns**: 26 confirmed by a second simulator. **Packings**: see `packings/records.csv`.
- Unfinished folders moved to `parked/`. Finished files are in `FINAL/` (`tools/build_final.py`).
- Still open: old commit 57f226f shows the Windows folder name; removing it means rewriting history, which needs Julian's yes.
- **Packings, 00:46:** 243 of 243 improved packings pass both checks (`check50.py`, `lead_check.py`). The search was stopped by the system for lack of memory after 51 of 90 minutes; results were saved.
- No jobs, agents or timers left.

**25 Dec, after 01:30 PST. Everything prepared for Julian to send. Nothing sent.**
- `READY_TO_SEND/` (private, not in git): packings zip, three papers in CAOSP format, e-mail texts, `START.html`.
- Papers now build with `tools/build_papers.py` (class caosp310, BibTeX, vector figures). References matched with Crossref, arXiv and Zenodo.
- Same-day sweep since 24 Dec: 248 files searched, none names our stars.
- Moving patterns are in the 5S database, issue 24 is open, no answer yet.
- Gmail drafts: none, because the research account is not signed in in the Chrome profile that the assistant can reach.
- VSX was down on 25 Dec, so the red dwarfs were checked against its October copy only. No other service lists the four unlisted ones.

**26 Dec 2026, 02:04 PST. Packings sent, papers corrected.**
- **Packings**: 278 entries (batch 1: 243, batch 2: 35) sent to Packomania on 26 Dec, 01:54 PST, in the name of Julian Juan. A third separate check (integer arithmetic, live tables) passed all 278. A third search runs for one last e-mail before 31 December.
- **Papers**: a second AI system (OpenAI Codex) reviewed all three and asked for changes; all were made. Not submitted yet.
  - Paper 1: credit to both Gaia papers widened; an ordinary star is now excluded by depth and length of the dip (`kepler1541/qa/grazing_star.py`), and no other eclipse exists at any phase (`front_window.py`).
  - Paper 2: three "not detected" secondary eclipses were in fact not observed; two others are called probable; fits without them or without the Gaia period agree (`longp_eb/qa/fit_sens.py`); credits to Awasthi, Liendo and Wurmser added.
  - Paper 3: title and "at most 16%" withdrawn, because 346 of the 537 orbits were not tested.
- From now on work follows the queue in the private team folder: mostly record tables that can be checked exactly.

**26 Dec 2026, 02:17 PST. Paper 1 submitted.**
- Paper 1 (white dwarfs in Kepler-1541, CTOI 290048573 and TIC 238067278) went to CAOSP by e-mail. Papers 2 and 3 wait for the answer.
- The AI statement of all three papers now says that the searches, the analysis, the code and the text were made with an agent harness run by the author. "First draft" was too little.

**27 Dec 2026, 00:35 PST. Heilbronn records accepted; Moonshot paused.**
- **Heilbronn**: pull request 998 to heilbronn-site was merged on 26 Dec (3bb7723); all 6 improvements are in the table. Code: `heilbronn/`.
- **Packings, third search**: finished, 310 raw entries above the listed radius. Not refined, not checked, not sent; some repeat entries already sent. `packings/batch3/finish.py` refines (tested on 2 entries) and checks (not run yet).
- The owner paused this project on 27 Dec. Nothing new starts until they say so.

## 27 Dec 2026, 02:45 PST. Third packing batch sent to Packomania
- Owner's yes for this one e-mail (27 Dec 00:34). Sent 02:29 PST to E. Specht: 114 .pck files, credit "Julian".
- 37 new candidates (cno 16, cdd 7, coc 5, chd 4, chp 3, cdc 2; N 50-119) and 77 improvements of packings sent on 26 Dec (cno 20, chp 14, chd 14, coc 12, cdc 11, cdd 6; N 61-120).
- Compared with the live tables of 27 Dec (re-read just before sending, unchanged). Smallest relative gain 2.47e-6 (cdd82); smallest gain over the 26 Dec file 4.3e-7.
- Checks: `packings/batch3/finish.py check` (50 digits; first tested on an overlap, a circle outside and a radius below the table: all rejected), lead's exact-integer `packcheck` (0 bad), and an independent checker written from scratch by a fresh agent (114/114 pass, slacks >= 1.1e-22 at the last printed digit).
- Pending list of 27 Dec: no request by others names these categories for N >= 50; several "polygons"/"all categories" requests give no radii and cannot be compared.
