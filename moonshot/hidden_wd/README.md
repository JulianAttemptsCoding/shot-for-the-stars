# Dark companions among circular Gaia DR4 SB1 orbits

Follows from `../kepler1541` and `../wd_candidates`, which found white dwarfs hiding behind planet-like dips.
This folder looks for heavy, dark companions directly in the Gaia DR4 velocity orbits.

## Pipeline
1. `gaia_async.py` (async TAP, because the sync queue is often overloaded) selects SB1 orbits with:
   - P 0.5–40 d, e < 0.1, significance > 15, G < 13.5;
   - f(M) > 0.02 M☉.
   That gives 29,159 (`data/sb1_circular.csv`).
2. `narrow.py` keeps:
   - main-sequence FGK primaries (rough M₁ from M_G), giving 14,973;
   - then M₂,min 0.45–1.3 M☉, P 1–30 d and significance > 20, giving 10,153.
   - **17** have M₂,min > M₁ (`data/dark_heavy.csv`). A main-sequence companion that heavy would outshine the visible
     star, so the companion is dark (a WD, a neutron star, or a pair of M dwarfs).
3. The DPAC `gaiadr4.nss_masses` table already gives M₂ (lower limits; full values for combined solutions) for all 17
   (`data/dark_heavy_nssmasses.csv`). The values agree with `narrow.py`.
4. A GALEX UV-excess screen of the 10,153 was blocked: CDS XMatch and VizieR were unreachable, the Gaia-archive
   `external.galex_ais` join was aborted, and the CfA VizieR mirror takes only single positions.

## Top object: Gaia DR4 5996887295822366976 (G = 12.85, d = 200 pc, K dwarf)
- **SB1:** P = 2.75127 d, K₁ = 117.4 ± 2.1 km/s, e = 0.02, significance 55.
- **Astrometric OrbitalAlternative:** P = 2.75160 d, inclination **92.2° ± 3.3°**, photocentre a = 0.145 mas.
- **DPAC combined ORBITAL_SB1_M1:** M₁ = 0.83 [0.80, 0.87] M☉ and **M₂ = 1.27 [1.22, 1.32] M☉**, flux ratio 0.02.
- **Interpretation:** a massive white dwarf or a neutron star in a 2.75-d orbit around a K dwarf. The K dwarf is detached
  (Roche lobe ≈ 3.6 R☉).
- **Predicted TESS signals (edge-on):**
  - ellipsoidal ≈ 650 ppm and Doppler beaming ≈ 1,560 ppm;
  - if compact, a self-lensing flare of ≈ +400 ppm lasting about 1.5 h at the companion-in-front conjunction;
  - if the companion were two M dwarfs, eclipses.
- **TESS check (`tess_check.py`, QLP sectors 12, 39 and 103 only): inconclusive.**
  - The point scatter is 1.8–3.6%, about 8× worse than expected for Tmag ≈ 12, which suggests crowding or blending
    (b ≈ +9°).
  - The harmonics change between sectors, consistent with starspots on a tidally locked K dwarf.
  - The flare box is +2,352 ± 2,126 ppm (null sd 1,231); the phase-0.5 eclipse box is −840 ± 2,159.
- **Own FFI photometry (`tess_cut.py`, 1–1.5 px aperture; sector 65 dropped as bad):**
  - The 1-h scatter is 1.1 ppt, so the 45″ G = 12.46 neighbour is no longer the problem.
  - The harmonics are still unstable (sin 2πφ = 5,546 ± 446 ppm; cos 2πφ changes sign between reductions), and the
    conjunction boxes are −504 / −296 ± ~2,100 ppm.
- **Gaia DR4 epoch photometry (`gaia_phot_fold.py`, 57 epochs):**
  - The residual rms is 3.1% against 0.06% errors. The K dwarf is intrinsically variable at the 3% level, a heavily
    spotted active star, as expected for a tidally locked 2.75-d rotator.
  - Spots dominate the TESS and Gaia light curves. Ellipsoidal and lensing tests need spot modelling, or
    spectroscopy (an SB2 search for an M-dwarf pair, which Gaia's flux ratio of 0.02 already disfavours).
- **Prior art:** no web hits for the source ID. It is not among the 10 objects in Zenodo 24905796. SIMBAD was not checked
  (CDS unreachable; the CfA SIMBAD mirror returned nothing).
- **Next:**
  - SIMBAD and literature once CDS is back.
  - The triage catalogue (arXiv 2612.15890) for overlap.
  - Own FFI cutout photometry with a smaller aperture (`../gaia_transits/tesscut_phot.py`).
  - eROSITA DR1 (l ≈ 338°, inside the German sky half).

## Other combined (astrometry + SB1) solutions with dark companions
| Gaia DR4 | P (d) | M₁ | M₂ (DPAC) | flux ratio |
|---|---|---|---|---|
| 430834633398558848 | 1.753 | 0.63 | 0.76 [0.71, 0.82] | 0.06 |
| 616271285206385280 | 2.581 | 0.61 | 0.83 [0.74, 0.98] | 0.08 |
| 2182678091799138688 | 8.582 | 0.71 | 0.81 [0.79, 0.84] | −0.005 |

These look like massive white dwarfs with M dwarfs (post-common-envelope binaries). The other 13 have SB1-only lower
limits of M₂ ≈ 1.0–1.27 M☉ around F/G primaries; for those, an unresolved SB2 twin must be excluded.

## GALEX (CfA VizieR mirror, 6″ cones)
- No GUVcat or AIS source within 6″ for 5996887295822366976, 430834633398558848 or 2182678091799138688.
- 616271285206385280 has NUV = 19.82 ± 0.13 with no FUV, about what its K5 photosphere predicts, so no hot white dwarf
  shows. Old, cool massive white dwarfs would be UV-invisible.
- These systems need spectroscopy. The track is parked as a candidate list.

### Self-lensing search (`lensing_test.py`, `lensing_profile.py`): no detection
- **Ephemeris** from the 32 Gaia epoch RVs (circular fit, K = 118 km/s, χ²_red 2.0): companion in front at
  BJD 2457939.2286 ± 0.0083, P = 2.7512766 ± 0.0000394 d. That gives a 1.2-h timing error at the TESS epochs.
- **Method:** short-window biweight detrending to remove starspots, then a 1.58-h box at that conjunction, compared with
  250 random phases (red noise included).
- **Expected:** for M₂ = 1.27 M☉, R★ ≈ 0.75 R☉ and b ≈ 0, the pulse is ≈ +400 ppm.
- **Own FFI cutouts (S12, S39, S103):**
  - At the predicted time the box is −480 to −940 ppm (z −1.4 to −2.6, depending on the 0.3–1.0 d detrending window).
  - The maximum within ±2σ of the timing is +435 to +800 ppm, with p = 0.004–0.37 depending on the window. So it is
    not robust.
- **QLP:** +302 ± 355 ppm at the predicted time.
- **Conclusion:** no self-lensing detection.
  - The data are limited by red noise (null sd 260–530 ppm) and only mildly disfavour a +400 ppm pulse.
  - Gaia's astrometric inclination (92 ± 3°, from the non-preferred OrbitalAlternative solution) allows i ≲ 86°, where
    b > 1 and no pulse occurs. So this does not test the compact-object hypothesis.
  - A ground-RV ephemeris (timing to ~5 min) and 2-min TESS data would.

## Prior-art and consistency check (22 Dec)

- **Self-consistency:** for M₁ = 0.83 and M₂ = 1.27 M☉ at 200 pc, the primary's orbit is a₁ = 0.0298 AU =
  0.149 mas. Gaia's astrometric OrbitalAlternative solution gives 0.145 mas. The SB1 orbit gives
  a₁ sin i = 0.0297 AU. So the spectroscopic and astrometric orbits agree with an edge-on, dark ~1.27 M☉ companion,
  and a luminous companion would shrink the photocentre orbit.
- **Hidden inner binary ruled out:** an inner pair of two ~0.64 M☉ stars at i ≈ 92° would transit the K dwarf every
  2.75 d with ~50% depth. The TESS conjunction boxes are within about 2 ppt of zero.
- **Remaining options:** a massive (O/Ne) white dwarf of 1.22–1.32 M☉, below the Chandrasekhar mass, or a neutron star.
- **Checked papers, none listing the star:**
  - Zhao et al. 2026 (arXiv:2612.09075, 33 new SB1 compact-object candidates);
  - arXiv:2612.21716, 2612.22381, 2612.25937, 2612.27051, 2612.15148 and 2610.00454.
  - The Table S1 of 2612.21716 (1,211 systems) is supplementary and was not checked.
- **Probably already catalogued:** Shahaf et al. 2026 (arXiv:2612.15890) triage every DR4 orbital solution. This star's
  AMRF ≈ 0.80 would place it in their likely-compact class, so it is probably in their living catalog. That
  catalog's DOI (10.5281/zenodo.25026068) was not yet registered on 22 Dec, so this can't be confirmed.
- **Status:** a strong candidate, probably not a new identification. What remains open is the nature of the companion
  (white dwarf or neutron star), which needs UV or X-ray data or spectra. Low priority for Julian.
