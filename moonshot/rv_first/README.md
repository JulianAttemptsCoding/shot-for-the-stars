# RV-first transit search for Gaia DR4 brown dwarfs (in progress)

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
