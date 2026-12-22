# RV-first transit search for Gaia DR4 brown dwarfs, and a transit test of the orbits

**Idea:** Gaia DR4 SB1 orbits give a brown-dwarf minimum mass and the time of conjunction. A transit at the
Gaia-predicted conjunction proves sin i ≈ 1, so the companion's mass is a true brown-dwarf mass. A search at a fixed
period and phase is much more sensitive than a blind search, and pipeline TOIs miss single-sector or grazing cases.

**Prior art:** the Gaia DR4 brown-dwarf-desert paper (arXiv:2612.06171) never mentions TESS. Its "transit" hits are
all the word "transition". The TOI cross-match (`../toi_orbits`) covers only stars that are already TOIs.

**Sample** (`targets_dwarfs.csv`): Gaia DR4 SB1/AstroSpectroSB1 orbits with P = 0.5–10 d and significance > 10;
G < 13.5; BP−RP 0.4–1.6; dwarf (M_G > 3, R_FLAME < 1.6 R☉); m₂ sin i = 13–80 M_J. That gives 1,030 stars, of which
7 are already TOI/CTOI hosts and serve as positive controls.

**Pipeline:**
- `fetch.py`: TESS SPOC 2-min, else TESS-SPOC, else QLP; at most 6 sectors.
- `search.py`: fixed-P box search over all phases. Robust SNR against all box depths, so red noise is included. The
  best dip within ±0.05 of the predicted conjunction is compared with the best dip anywhere.

**Change of data source (22 Dec):** MAST answered too slowly for 1,030 TESS fetches (about 1 star per minute, then
"Request failed"). The primary search now uses Gaia DR4 G-band epoch photometry (`gaia_phot_fetch.py`, DataLink
DATAMODEL_STANDARD zips of 50 stars each; `gaia_search.py`), with TESS confirming each hit one star at a time.

**First lesson:** about 50 sparse Gaia epochs per star let 3 low points mimic a transit.
- Gaia DR4 6837218297462157952 (G 11.2, P 2.575 d, m₂ sin i 33 M_J, e 0.57) showed a 1.0% dip in 3 epochs at the
  predicted conjunction (SNR 15).
- TESS QLP S92 shows nothing above about 0.2 ppt at any phase, so it was a false alarm.
- Candidates now need ≥ 4 in-transit epochs and TESS confirmation.

## Result (22 Dec): most short-period brown-dwarf SB1 orbits in DR4 are spurious (draft note: `NOTE.md`)

- **Transit-rate test** (`transit_rate.py`, `summary.csv`): of 537 TESS-observed dwarfs with P < 2 d and m₂ sin i
  13–80 M_J, R⋆/a sums to 158.3, yet **0** have a TOI or CTOI (any disposition) at the Gaia period. At 3–10 d, 6 of
  30.7 transit (20%): TOI-569, 239, 7154, 6218, 2836, 2533.
- **Contamination by stars at low inclination** (`purity.py`, Richardson–Lucy deconvolution of 21,221 dwarf SB1 orbits):
  - At 3–10 d, stars can supply all of the brown-dwarf-range orbits, so the low rate there is the brown-dwarf desert.
  - At P < 2 d, stars supply only 32%, so about 115 transits would be expected from the rest; 0 are seen
    (p ~ 1e-50). Using the empirical 3–10 d rate instead gives 32 expected (p ~ 2e-14).
- **Quality cuts don't help:** with rv_n_good_obs ≥ 20, 28 transits are expected (8 with the empirical rate) and 0 are
  seen.
- **Eccentricity control:** among P < 2 d orbits, 41% of stellar-mass SB1s have e < 0.05, against 3% of the
  brown-dwarf-range ones (median e 0.06 vs 0.31).
- **TOI completeness:** the same cross-match recovers 53 of 54 (98%) known transiting giants with P < 2 d,
  G < 13.5, FGK (`known_hj.csv`). The all-mass control (`control_match.py`) shows deep stellar eclipses at P < 2 d rarely
  become TOIs, so the test applies to planet-like depths only.
- **TESS coverage:** 98% of the targets are observed (median 3 sectors; tess-point).
- **Prior art:**
  - Gaia SB1 paper (arXiv:2612.07386): notes "numerous spurious solutions … at short orbital periods and small
    velocity amplitudes" only qualitatively, and does not mention TESS.
  - Brown-dwarf desert paper (arXiv:2612.06171): astrometric orbits with P 300–3000 d only.
  - github.com/munimtechnologies/gaia-orbit-transits: DR3 astrometric orbits; mentions spurious short-period SB1
    eccentricities but has no transit-rate test.
- **Gaia-photometry search** (`gaia_search.py`, 13 of 21 batches): after the TESS check, the top hits are all false
  alarms (TESS null at the predicted phase for 5 stars). Gaia's sparse photometry catches only about 2 in-transit
  epochs, so it is too weak for this.
- **Running:** TESS check of the 256 clean targets (P ≥ 3 d, rv_n_good_obs ≥ 20, no TOI) for transits the TOI
  process missed (`tess_confirm.py`; log in `.moonshot-local/rvfirst_confirm.log`).

## TESS check of the clean P ≥ 3 d targets (22 Dec, night)

- **Fetching:** light curves come from `tools/tess_direct.py` (direct HLSP URLs, about 100× faster than the MAST portal).
  Analysis uses `tess_confirm.py` in chunks (`rvf_chunk*.txt`), parsed by `parse_check.py` into `tess_check_results.csv`.
- **Chunk 0 (62 stars):** two dips sat at the predicted conjunction. Both fail the per-event check
  (`tools/event_check.py`):
  - Gaia DR4 238895534228428800 (TIC 177993177): 404 ± 44 ppm comes entirely from one 4,848 ppm event at BTJD 3611.
    Leaving it out gives 27 ± 46 ppm.
  - Gaia DR4 5792509662116005504: 84 ± 29 ppm, or 18 ± 30 with the largest event left out.
- **Lesson:** a mean-in-box statistic is driven by single-event systematics. Every flag must pass the leave-largest-out
  test.

**Full sample (supersedes the chunked `tess_confirm.py` run, which was stopped):** `wd_rvfirst/search.py` on all 256
targets (env TARGETS/CACHE), results in `fast_search_results.csv`.
- 231 stars searched, 216-218 with at least 4 events.
- Injected dips at the predicted conjunction (after detrending, so slightly optimistic): 87% recovered at 1,000 ppm,
  98% at 3,000 ppm, 99.5% at 10,000 ppm.
- Hits (z > 5, > 150 ppm, largest event left out): 1 at the prediction, against 4 and 1 at the empty phases 0.25 and
  0.75. The one hit, Gaia DR4 1339949536300166784 (433 ppm), has a deeper dip elsewhere and is not a detection.
- **Verdict: no missed transits** within +-0.06 in phase. Systems whose Gaia ephemeris is off by more are not tested.
