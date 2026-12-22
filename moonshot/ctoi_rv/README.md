
## Final CTOI fit (21 Dec 2026, ~18:40 UTC)

- 3,756 new sources (148,472 epochs) were downloaded; 3,041 CTOIs were fitted.
- 74 have K > 5σ and |quad| < 3. Of these, 46 also pass χ²_red < 3 and n ≥ 15: all in phase, none antiphase, but this missed **CTOI 290048573.01**, a real one (`../wd_rvfirst/PLANET_CANDIDATES_ARE_WDS.md`): its listed period is too imprecise to phase with Gaia, so it failed the chi2 cut. The screen is incomplete, not null.
- `exofop_notes_ctoi.csv` has 46 ready-to-paste ExoFOP notes, one per in-phase detection. Each gives the implied companion mass, which is stellar for all except one.
- **CTOI 63940954.01** (TIC 63940954, G = 12.6, Teff 5,760 K, FLAME M = 1.07 M☉) is listed as a "high-probability planet with RAVEN" (Lafarga et al. 2026, MNRAS 548). Its Gaia RVS velocities scatter 9.8 km/s rms against a median epoch error of 2.9 km/s. The strongest period over 1.05–400 d is the transit period (rank 1 of 20,000 trial periods). A circular fit locked to the transit gives K = 5.6 ± 1.0 km/s; with the phase left free it gives 6.1 ± 1.0 km/s, 0.067 ± 0.025 cycles from the transit. That means a companion of ≳ 75 M_J: brown dwarf/star boundary or stellar, not a planet. A fixed-P Keplerian fit is unconstrained (e runs to the 0.95 bound), so the orbit is probably eccentric. This is the only one of 1,130 RAVEN CTOIs with Gaia epoch RVs that is flagged.
