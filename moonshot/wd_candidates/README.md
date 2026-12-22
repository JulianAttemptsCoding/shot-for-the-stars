# Hidden white dwarfs: planet candidates whose dip is a white dwarf being eclipsed

**Idea (from Kepler-1541, see ../kepler1541):** sometimes a transit-like dip happens when the RV star is in
**front** of its companion. That shows up as an antiphase Gaia DR4 RV curve, K_lock < 0 in `fit_epoch_rv.py`.
In that case the dip is the companion being hidden behind the star. A main-sequence companion has a lower
surface brightness than its host and would make a much deeper eclipse half an orbit later. So an antiphase
signal with **no eclipse at phase 0.5** points to a companion that is small and hot for its size: a white
dwarf.

Search: TOI PC/APC with K_lock < −5σ, |quad| < 3, χ²_red < 3 and ephemeris phase error < 0.1. That gives
8 TOIs (`../toi_orbits` antiphase list), each then vetted with `../toi_orbits/lc_vet.py` and `tess_shape.py`.

## TOI-5761.01 (TIC 428703516, Gaia DR4 548058859427458688): strong candidate

| | |
|---|---|
| Host | K1 V, Teff 5,221 K, log g 4.62, R 0.77–0.79 R☉, M 0.85–0.89 M☉ (TIC / FLAME), d = 193 pc, T = 11.7. TFOP: APC; TRES spectra in 2022 (no published orbit). |
| Gaia DR4 SB1 | P = 19.5426 d (TOI 19.5422), K₁ = 35.98 ± 0.39 km/s, e = 0.025, significance 92. |
| Phase | K_lock = −35.9 ± 0.4 km/s: antiphase. The dip happens when the K dwarf is in front. |
| Keplerian fit (`../tools/keplerian_fixedP.py`, 52 epochs, P fixed, 200 bootstraps) | K₁ = 35.94 [35.61, 36.31] km/s, e = 0.03 [0.02, 0.04], χ² = 42.5/47. The occultation falls at phase +0.002, with |phase| < 0.1 in 100% of bootstraps; the transit is at −0.496. In a near-circular orbit both conjunctions have the same geometry, so a main-sequence companion would show both eclipses. |
| Companion mass | 0.58 [0.576, 0.591] M☉ (0.59 from the circular phase-locked fit) (sin i ≈ 1 because it eclipses). This is a typical C/O white-dwarf mass. |
| Dip (phase 0) | 3,580 ± 280 ppm (per-event median, 10 events) and 3,786–3,847 ppm (trapezoid). T14 = 3.6 h, which is the time a point-like body takes to cross behind the 0.79 R☉ disk (3.4 h for b = 0). The edges are sharp: on the 2-min and 200-s data, ingress ≤ 10 min is preferred over 45–80 min by Δχ² = 15–24. An M-dwarf companion would need ≥ 75 min (or a V shape if grazing). |
| Phase 0.5 | depth −57 ± 135 ppm (per-event median) and a 519 ± 414 ppm dip (box with empirical σ, fast cadence). Positive values are dips.. A 0.59 M☉ main-sequence companion would give ≥ 10,000 ppm here. Excluded. |
| WD temperature | **CORRECTED 22 Dec (`toi5761_depths.py`): the 3,600–3,800 ppm depth was diluted by neighbours (CROWDSAP 0.80–0.85). Corrected depth 4,400 ± 360 ppm (PDCSAP), 4,300 ± 220 (QLP). Joint DA fit to g, i and TESS depths: 17,900 K (0.55 M☉) to 19,300 K (0.60 M☉). Phase 0.5: 137 ± 247 ppm.** Superseded: With R_WD ≈ 0.0125 R☉, a 3,600–3,800 ppm occultation needs T_WD ≈ 15,000 K (blackbody, TESS band): a young white dwarf (a few hundred Myr). |
| Predicted extras | Self-lensing at the WD transit: about −300 ppm (a brightening) for 0.59 M☉. Not yet detected; the data allow it at about 2σ. UV: the WD should be NUV ≈ 17 (corrected). GALEX AIS has a hole of about 4.5′ around the star, so there is no UV constraint yet. |
| Prior art | arXiv: no hits for "TOI-5761" or "428703516". ExoFOP: no notes. |

**Simplest test for Julian or a collaborator:** a Swift/UVOT or other UV image, or a blue spectrum showing
WD Balmer lines. Either would confirm the white dwarf.

## TOI-5269.01 (TIC 359321688): rejected (22 Dec), see the end of this file

The host is an A star (Teff 8,524 K, R 2.25 R☉). P = 2.734 d, and the Gaia SB1 orbit has K₁ = 29.7 ± 2.6 km/s
(significance 11). K_lock = −28.7 ± 2.8, so the dip is again in antiphase. The implied mass is 0.29–0.34 M☉,
which would be a He white dwarf. The dip is 1,800 ± 240 ppm and there is no eclipse at phase 0.5
(−70 ± 177 ppm). The A-star host means that the companion would have to be very hot (≳ 20,000 K) and compact
(≲ 0.04 R☉), like the companions in EL CVn-type binaries. The eclipse shape is unreliable because ellipsoidal
variation at 2.7 d distorts the detrending. Needs a dedicated light-curve model.

## Rejected among the 8 antiphase TOIs

- 701.01: the deep eclipse sits at the other phase; already FP.
- 1322.01: secondary detected; TFOP FP.
- 6936.01: TFOP FP; companion 1.07 M☉. **Correction (22 Dec):** wrongly dismissed. It is a published white dwarf (Motherway et al. 2026).
- 7556.01: secondary 3.5σ.
- 6598.01 (e = 0.23 [0.17, 0.31], M₂ ≈ 0.42 M☉) and 7310.01 (e = 0.26 [0.18, 0.40], M₂ ≈ 0.37 M☉): Keplerian fits put the occultation at the dip in 100% of bootstraps, but the orbits are eccentric. A single occultation of an M dwarf is natural there (the other conjunction is at a different separation), so these are eccentric single-eclipse EBs, not WD candidates.
- 5269.01 (re-check): the Keplerian fit needs 9.7 km/s of jitter (A-star RVS) and gives e = 0.26 [0.19, 0.34], while the catalogue SB1 gives e = 0.06. A 2.7 d binary should be circular. Ambiguous; stays a weak candidate.

**Discriminant:** an antiphase dip with no second eclipse means a white dwarf only when the orbit is circular. TOI-5761.01 (e = 0.03 [0.02, 0.04]) is the only clean case this screen found. **Correction (22 Dec):** TOI-5307.01 is a second one, missed because its TOI period is too imprecise (`../wd_rvfirst/PLANET_CANDIDATES_ARE_WDS.md`).

## Kepler/K2 antiphase screen (interim, 1,988 fitted)

- Kepler-1541 (K04024.01) is recovered independently.
- EPIC 211897272.01: P = 11.24 d, K_lock = −14.3 ± 1.2 km/s, R_p = 2.25 R⊕. The Gaia SB1 orbit has e = 0.33, and with that much eccentricity a single occultation by a main-sequence companion is possible (the other conjunction can miss). Keplerian fit at the K2 ephemeris: e = 0.41 [0.31, 0.55], ω = 288°, M₂ ≈ 0.19 M☉, occultation at the dip in 98% of bootstraps, transit at phase 0.43. The orbital separation at transit is about twice that at occultation, so the transit misses. This is an eccentric EB with an M dwarf (a K2 false positive), not a WD.

- **EPIC 212535959.01** (K2, P 17.73 d, 23 R⊕ dip): antiphase K −36 ± 4 km/s, but Keplerian e 0.18 [0.14, 0.79] and M₂ ≈ 0.8 M☉. A 3.7% dip cannot come from occulting a white dwarf, so this is an eccentric eclipsing binary. Gaia DR4 has no parallax for it (2-parameter solution), so it may be a close double.

## Gaia DR4 transit candidates with SB1 orbits (null)
- **Sample:** 22 of the 26 Gaia `vari_planetary_transit` candidates with a Gaia SB1 orbit at the same period.
  20 are in phase. 2 are antiphase, confirmed with epoch RVs (`gaia_transits/data/nss_conjunction.csv`).
- **Gaia DR4 2114337156290682752 (TIC 198614722):** circular, K = −63.3 ± 1.5 km/s, M_G 3.4.
  - TESS SPOC shows an 18% eclipse at Gaia phase 0.52, the conjunction where the companion is in front.
  - So Gaia's 1.5% "transit" is the 3.5% secondary eclipse of an ordinary EB.
- **Gaia DR4 988866230781262336:** eccentric (e = 0.17) with an evolved primary (M_G 3.3). A single occultation is
  natural there.
- **Lesson:** a Gaia DR4 transit candidate can be the secondary eclipse of an EB whose primary eclipse Gaia's sampling
  missed. Always check TESS at both conjunctions.

## TOI-5269.01 rejected: V-shaped dip (22 Dec 2026, `ingress_masked.py`)
- **Method:** per-sector orbital harmonics (k = 1–3) fitted with both conjunctions masked, then a trapezoid on the
  residuals. SPOC 2-min S81 and QLP S40, 41 and 54.
- **Dip:** depth 3,330 ± 300 ppm, T14 4.45 h, fully V-shaped. A compact occulter (ingress ≤ 10 min) is disfavoured by
  Δχ² ≥ 47; an M-dwarf-like ingress of 60 min only by 15.
- **Phase 0.5:** a 297 ± 83 ppm dip (3.6σ).
- **Modulation:** the cos 2πφ term is +240 to +1,320 ppm in all four sectors, i.e. brightest at the dip. That is an
  irradiated companion seen behind the star, which a compact white dwarf can't produce.
- **Verdict:** a grazing EB with an extended (M-dwarf) companion, not an EL CVn pre-He white dwarf.
- **Prior art:** not in the TESS EL CVn catalogue (arXiv:2412.08877; checked against its LaTeX source).
- **Positive control:** the same script on TOI-5761.01 gives a box-shaped dip, ingress 1.0 ± 6.5 min (45 min
  disfavoured by Δχ² = 20), matching the earlier analysis.

## TOI-5761.01 phase 0.5: systematics-limited (robustness check)
- The harmonic method gives a 757 ± 254 ppm dip at phase 0.5. With P = 19.5 d the harmonics are degenerate with the
  per-sector trends, so this number is not reliable.
- Per-event local baselines (`local_events.py`) give −535 to +1,884 ppm, depending on the event, the pipeline (the same
  S73 event is +357 ppm in SPOC 2-min and +1,884 in TESS-SPOC 200-s) and the baseline order.
- The transit conjunction sits at phase 0.5014 (e cos ω = −0.002), +0.6 h [−2.7, +4.1] from phase 0.5.
- **Conclusion:** phase 0.5 can't currently be measured better than about ±500 ppm. The note says so.
