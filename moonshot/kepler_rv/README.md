# Kepler/K2 candidates vs Gaia DR4 epoch radial velocities

**Data:** KOI table (`data/koi.csv`) and K2 planets-and-candidates (`data/k2.csv`) from the NASA Exoplanet Archive,
cross-matched to Gaia DR4 (`xmatch.py`). Gaia RVS per-transit velocities fetched with DataLink (`kepler_rv.py fetch`,
106 batches, git-ignored).

**Fit:** `kepler_rv.py fit` fits a circular orbit phase-locked to the transit ephemeris (as in `../toi_orbits`):
v = γ − K sin 2πφ + B cos 2πφ. K > 0 means a transiting companion; K < 0 means the star is in front at the dip.
2,304 planets and candidates fitted (1,401 CANDIDATE, 903 CONFIRMED).

**Clean flags** (χ²/dof < 3, n ≥ 15, |B| < 3σ, |K| > 5σ), in `data/kepler_flags.csv`:
- **19 in-phase:** all CANDIDATEs. The companion is stellar in 18. The one brown dwarf is EPIC 212036875.01
  (45 MJ here; 51 MJ published by Persson et al. 2019). No CONFIRMED planet shows a stellar-mass signal.
- **3 antiphase:** K04024.01 = Kepler-1541 b (white-dwarf occultation, see `../kepler1541`); EPIC 211897272.01 and
  EPIC 212535959.01, both eccentric single-eclipse binaries (`tools/keplerian_fixedP.py`:
  e 0.41 and e 0.18–0.30, M₂ ≈ 0.19 and ≈ 0.8 M☉).
- **6 of the 22 are not in the Gaia DR4 SB1/SB2 orbit catalogue:** EPIC 220397060.01, 211133138.01, 220631484.01,
  212535959.01, 246777408.01 and 247698108.01. The phase lock adds those beyond Gaia's own orbit search.

**Check:** `match_orbits.py` matched the Gaia SB orbits of Kepler/K2 hosts to the transit periods:
50 matches against 0.1 ± 0.3 expected for shuffled periods.
