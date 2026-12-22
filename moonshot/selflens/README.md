# Self-lensing white dwarfs in Gaia DR4 velocity orbits
A white dwarf crossing in front of its star on a wide orbit briefly BRIGHTENS it. Gaia gives the crossing times, so only those TESS sectors are needed.
- **Prior art (Dec 2026):** arXiv:2612.16695 (Kawahara et al.) searched 14,344 DR4 binaries, found TIC 272090787 (79.6 d) and TIC 382044802 (21.7 d); arXiv:2612.19298 found the first independently.
  Their normal-mass white-dwarf selection used Orbital/AstroSpectroSB1 solutions; pure SB1 orbits entered only through the massive-companion selection. (Read from the HTML text; the numeric cuts were lost in extraction: check the PDF before claiming a gap.)
- **This search:** SB1-type orbits, P 15-1000 d, G<13, R<1.8, M2min 0.45-1.4, predicted net pulse >150 ppm, conjunction error <1.5 d at the TESS epoch: 2,424 stars, 2,143 with a predicted crossing in a TESS sector.
- **Controls:** both published systems pass the cuts (M2min 0.63 and 1.03; published ~0.64 and 1.04) and are searched blind.
- Steps: `targets.py`, `visibility.py SB1`, `tools/tic_by_cone.py`, `fetch.py`, then the pulse search.
## Result: no new self-lensing binary; weak limit
- 2,128 stars searched with the first baseline model, 2,040 with the improved one (1,213 with two or more covered crossings). Both published systems recovered blind: 268 and 849 ppm (first model), 256 and 874 ppm (improved), against 276 and 940 predicted.
- Other hits rejected by eye or by single-event dominance: 567074363272944256 (next to a ~40%-deep eclipse), 4640349053909420160, 4675941379172377984, 4771055457166056320 and 4955912842451917056.
- Injection at each star's own predicted height: **3% recovered** (1% at 150-300 ppm, 6% at 300-600, 28% at 600-1,200). So this does not constrain how common such systems are.
## Next: occultations on wide orbits
Same orbits, companion BEHIND, P 30-300 d (`targets_back.csv`, `plan_BACK.csv`): a hot white dwarf gives a dip of up to ~0.1-0.5%. The earlier search (`wd_rvfirst/`) stopped at 30 d. Control for the ephemeris: ordinary EBs dip at companion-in-front.
## Result: occultations on wide orbits, 30-300 d: no white dwarf
- 5,285 stars searched, 2,534 with two or more covered crossings; 106 hits. Injected dips recovered (random third of the sample, two or more crossings): 32% at 1,000 ppm, 74% at 3,000 ppm.
- Hits are ordinary eclipsing pairs or noise. On eccentric orbits an M dwarf can show only the companion-behind eclipse, so "no front dip" alone proves nothing: use rho = r_front/r_back (`geometry.py`), GALEX and a scan of all data (`vet_hot.py`).
  Best-looking case, 4785405080341786368 (G 8.8, three ~2,300 ppm dips): a white dwarf would need 32,000 K and FUV 12.8, GALEX has 19.7. Rejected.
  5516816050681968000 has no front data; a white dwarf would need ~77,000 K, so an ordinary companion is far likelier.
- Correction made on the way: `search.py` ppm values saturate at 12 sigma per event; `classify.py` re-measures them uncapped.
- **By-product:** long-period eclipsing pairs with Gaia velocity orbits (`eb_known.csv`), checked against 5 EB catalogues, VSX, and the Gaia DR4 EB and classifier tables; column `new` = in none. SIMBAD not checked (down).
  Status 22 Dec 06h45: 78 systems, **30 in none of the lists** (P 30.3-144.7 d); 12 of the 30 are classed as having a deep front eclipse as well. The Gaia classifier check failed on the first run and was redone; `new` was added only then.
  These 30 are leads, not discoveries yet: 6070462898783268480 is weak, and no centroid test (is the eclipse on this star or a neighbour?) has been done.
## Vetting of the 30 uncatalogued eclipsing pairs (`eb_vet.py`, `eb_vet.csv`)
- 28 hold up: at least one dip type significant near a predicted conjunction, dimming within 5" of the star (window +-2.6 TESS pixels, so blends closer than ~10" are not excluded).
  Where three or more clean events exist, the TESS period matches Gaia's.
- Dropped: 3329562620430755712 and 6070462898783268480 (no significant dip).
- Next: front-eclipse search of all SB1-type orbits, P 30-300 d, m2 0.05-1.4 (`targets_front.csv`, `plan_FRONTALL.csv`).
## Front-eclipse search, low-mass part (minimum companion mass 0.05-0.3 Msun)
- `front_search.py` -> `known_check.py` -> `allsec.py` + `verdict.py` (`lowmass_vet.csv`). First pass: 54 systems, 24 in no list (5 EB catalogues, VSX, TOI/CTOI, Gaia DR4 EB/transit/classifier; SIMBAD down).
- All-sector vetting of the 24: **10 pass**, 12 fail, 2 to be re-run.
- Rejected: 2351416842767999616 (TIC 268638594, m2min 0.08): noisy sector with many similar dips, dimming ~35" off target. Do not list it as a brown-dwarf candidate.
- The repeat-dip cut alone is not enough: the same cut off-phase gives a similar number of "repeats" (73 against 79), so every system needs the all-sector check.
## Full front-eclipse search, minimum companion mass 0.05-1.4 Msun (supersedes the low-mass counts above)
- 13,036 stars searched -> 316 candidates -> 106 in no list -> **72 pass** all-sector vetting (`lowmass_vet.csv`, now all masses; catalogue flags in `front_known.csv`).
- Of the 72: 58 have two or more front eclipses, 14 rest on ONE front eclipse; 46 also have a dip near companion-behind (phase match only, not vetted separately); 11 were already in the 30 vetted earlier.
- Catalogues: `tools/eb_bulk.py` (20", positive control in every request); agrees with the one-by-one check for 54 of 54 stars. An earlier run with failed controls (0 of 131, 2 of 131) was discarded.
- "In no list" = 5 EB catalogues, VSX, TOI/CTOI, Gaia DR4 EB/transit tables and DR4 classifier. SIMBAD and recent papers are NOT covered by that.
- `m2` is the minimum mass from the orbit. No radii measured yet.
## CORRECTION: most of these pairs were already listed on Zenodo (`priorart/zenodo_sweep.py`, `priorart/zenodo_hits.csv`)
- Journal catalogues are not enough: several people deposited near-identical searches in Oct-Dec 2026 (Chopard-Vilhem 23405354, Banyal 24547891, Wallner 24677051, Mukhanov 24876885 and 24923266, Kadlec 24881307 and 25320279, Tekulapally 25226268).
- After reading 1,763 of 1,937 relevant files (174 still unread): of the 72 passing systems **24 are not listed anywhere found** (17 with two or more front eclipses, 7 resting on one); of the earlier 30, 8 (not all independent of the 24, and 2 of the 30 had failed vetting).
- "Listed" means the ID appears in a file; some entries are only flags, not claimed eclipses. Counted against us anyway.
- `front_final.csv` has the flag `listed_elsewhere`. Any note must cite the records above and claim only what is left.
- White-dwarf note: its TOI/CTOI systems appear in Zenodo files only as transit-timing entries, vetting rows, or (CTOI 290048573, Kadlec 25320279) "no eclipse"; no white-dwarf claim found in the files read. Kepler-1541 b was not in the ID list and still needs the same check.
## Masses and radii of the unlisted companions (`fit_mr.py`, `dilution.py`, `mass_radius.csv`)
Joint fit of the front eclipses with the Gaia orbit (K, e, w) and Gaia FLAME M1 (7%) and R1 (5%) as priors.
Injection controls (size ratio in -> out): 0.250 -> 0.2499±0.0003; 0.25 (b 0.85) -> 0.252±0.007; 0.20 (b 0.90) -> 0.203 +0.013 -0.010; 0.22 -> 0.220; 0.25 (b 0.80) -> 0.285 +0.061 -0.027.
8 clean systems (radius error <6%, mass error <13%, good fit, neighbour light <3%):

| Gaia DR4 | P (d) | e | eclipses fitted | M2 (Msun) | R2 (Rsun) | vs model |
|---|---|---|---|---|---|---|
| 2996021717990627328 | 43.062 | 0.10 | 2 | 0.237 ± 0.010 | 0.259 ± 0.006 | +7% |
| 5194904540995596544 | 39.543 | 0.17 | 3 | 0.267 ± 0.014 | 0.280 ± 0.011 | +5% |
| 2701727810087638016 | 32.135 | 0.22 | 1 | 0.268 ± 0.012 | 0.285 ± 0.007 | +7% |
| 3192336529831629056 | 49.317 | 0.31 | 2 | 0.276 ± 0.021 | 0.298 ± 0.009 | +9% |
| 5004789157961968640 | 30.478 | 0.55 | 3 | 0.353 ± 0.035 | 0.293 ± 0.014 | -13% |
| 5028374919329160320 | 70.095 | 0.69 | 1 | 0.364 ± 0.030 | 0.382 ± 0.009 | +10% |
| 1432286209266157696 | 36.162 | 0.61 | 4 | 0.396 ± 0.029 | 0.361 ± 0.011 | -3% |
| 5089212645744372992 | 31.547 | 0.23 | 2 | 0.478 ± 0.018 | 0.471 ± 0.011 | +8% |

Update 10h40: "vs model" above used typed radii. With the real BHAC15 5-Gyr table the weighted mean excess is 3.5 ± 1.9% (chi2 9.0 for 8); `mass_radius.csv` holds the corrected values.
Published control, TIC 320687387 (Gill et al. 2022: 0.0918 Msun, 0.1171 Rsun): I get 0.110 ± 0.019 and 0.109 ± 0.005 (1.0 and 1.5 sigma; radius 7% low), P 29.7737 d. Its sector 94 and 104 dips were artefacts and were removed by hand.
Limits: M1 and R1 are Gaia model values; one external control only; systems with one eclipse have no TESS period; systems with neighbour light >3% are left out.
Draft note: `../longp_eb/NOTE.md`.

## Final values (`final_table.py`, `final_mr.csv`) supersede `mass_radius.csv`
- Fixed: the fit assumed 10-min exposures in sectors 1-26 (30-min in reality). Effect on the eight and on the control: within the errors.
- TESS-SPOC and QLP fitted separately with all available eclipses: radii agree within 4% for all eight. 2701727810087638016 now has two fitted eclipses and a TESS period of 32.1392 d.
- Weighted mean excess over the 5-Gyr model: 2.0 ± 1.9%.
- The five injection tests were run before the exposure fix (injected and fitted with the same exposure, so the test still holds).
