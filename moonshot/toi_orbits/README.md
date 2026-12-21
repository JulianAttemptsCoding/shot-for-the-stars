# Gaia DR4 spectroscopic orbits for TESS Objects of Interest

**Status: working result, 21 Dec 2026. AI-assisted research for Julian. Not yet peer reviewed.**

Gaia DR4 (Dec 2026) publishes 274,792 spectroscopic two-body orbits with P < 100 d (`gaiadr4.nss_two_body_orbit`; SB1, SB2, AstroSpectro, EclipsingSpectro and ScanAngle types). Each was matched to the ExoFOP TOI list (8,183 TOIs). A match needs the Gaia source within 6″ of the TOI position, propagated to J2017.5, and an orbital period within 1% of the TOI period or of 2× or 0.5× it. Because the object transits, i ≈ 90°. The companion mass then follows from the mass function, using the TOI stellar mass.

**394 TOIs have a Gaia orbit at the transit period.** Draft research note: [NOTE.md](NOTE.md); figure: [toi_orbits.png](toi_orbits.png).

| companion mass (sin i = 1) | APC | CP | FP | KP | PC |
|---|---|---|---|---|---|
| planet (< 13 M_J) | 1 | 1 | 0 | 1 | 1 |
| brown dwarf (13–80 M_J) | 1 | 7 | 1 | 3 | 14 |
| star (> 80 M_J) | 96 | 3 | 126 | 0 | 127 |
| SB2 (two-lined, stellar) | 5 | 0 | 4 | 0 | 3 |

## Validation against published masses

- HIP 65 A b (TOI-129): Gaia 3.24 ± 0.47 M_J; published 3.21 M_J.
- WASP-18 b: Gaia 9.9 ± 1.0 M_J; published 10.2 M_J.
- TOI-5882 b: Gaia 20.9 ± 2.7 M_J; published 22.0 M_J.
- KELT-1 b: Gaia 31.7 ± 3.8 M_J; published 27.2 M_J. The TOI stellar mass is used here.
- TOI-2119 b: Gaia 64.4 M_J; published ≈ 64 M_J.
- Recovered as brown dwarfs, as ExoFOP comments describe them: TOI-569, TOI-852, TOI-5081/EPIC 212036875, WASP-30 (TOI-239), TOI-2543 and TOI-2533.

## Results

- **Unconfirmed TOIs (PC/APC) whose Gaia orbit gives a brown-dwarf mass.** TOI-4775.01 (36.7 M_J), 1818.01 (51), 299.01 (54), 6974.01 (59), 1139.01 (63), 6218.01 (66), 6887.01 (68), 2473.01 (68), 6285.01 (71), 2817.01 (72), 6117.01 (75), 2836.01 (78) and 2521.01 (79). TOI-852.01 and TOI-2533.01 are already described as brown dwarfs. Each needs a literature check before it is called new.
- **Unconfirmed TOIs whose Gaia orbit gives a stellar-mass companion.** There are 231 PC/APC TOIs with stellar-mass or SB2 companions (`data/unconfirmed_stellar_companions.csv`). At the transit period, these are most likely eclipsing binaries, or EBLMs, rather than planets.
- **Tentative planet-mass orbits.** TOI-1719.01 (5.0 ± 0.8 M_J) and TOI-138.01 (9.6 M_J; the ExoFOP comment says "TFOP SB2/APC"). Both use `SB1ScanAngleK1` solutions. The Gaia DR4 SB1 paper (arXiv:2612.07386, Sec. 4.1, 6.3.1) lists the ScanAngle categories among those excluded from publication. Their period recovery is also lower, 72% against 92% for plain SB1. Treat both as unreliable.

## Community TOIs (CTOIs) never promoted to TOIs
`match_ctoi.py` runs the same test on 4,315 CTOIs that were never promoted to TOIs. 219 have a Gaia DR4 orbit at the CTOI period (`data/ctoi_orbits.csv`; masses assume M★ = 1 M⊙):

- **CTOI 397510904.01:** plain SB1, K = 9.0 ± 1.1 km/s, about 67 M_J. A brown-dwarf candidate.
- Two more brown-dwarf-mass orbits rest on unreliable ScanAngle solutions.
- 216 have stellar-mass companions, so they are most likely eclipsing binaries carried as planet candidates.

## Next: phase-locked Gaia epoch RVs for every TOI
- `fit_epoch_rv.py` fits K at each TOI's TESS ephemeris using Gaia DR4 epoch RVs, much as the Gaia transit paper did for its own sample.
- Validation on WASP-18: K = 1.78 ± 0.13 km/s (published 1.82), quadrature term −0.01 ± 0.12.
- The download (`fetch_epoch_rv.py`) takes about 10 s per source, for 6,890 hosts; unconfirmed hosts go first.

## Phase check: does the RV companion transit? (interim, 21 Dec)
Gaia epoch RVs are fitted with a circular orbit at the TESS ephemeris (`fit_epoch_rv.py`). For a transiting companion the RV must be γ − K sin 2πφ, so K_lock > 0 with no quadrature term. Eccentric Keplerian fits (`conjunction_check.py`) are unstable with 20–40 epochs, so the circular quadrature test is the primary check.

- **Controls pass.** The EBs TOI-585, 1455, 1553, 2108, 1606 and 1951 all have conjunction offsets of 1 h or less. The published companions TOI-2521 b (quadrature 0.6σ) and TOI-852 b (−2.7σ) also pass.
- **TOI-1139.01 fails.** K_lock = −4.86 ± 0.61 km/s, i.e. the RV signal is in antiphase with the transit, and the Keplerian fit puts conjunction 48 h off. The RV companion is not what transits, so this TOI is **withdrawn** as a brown-dwarf candidate.
- **TOI-1818.01 passes.** K_lock = 5.26 ± 0.61, quadrature 1.0σ.
- **TOI-6285.01 passes.** K_lock = 5.90 ± 0.42, quadrature 0.4σ.
- **TOI-1719.01** gives χ²_red = 6.6 and K = 0.58 ± 0.17. That is noise, and the tentative planet-mass claim is dropped.
- **New brown-dwarf candidates without a Gaia NSS orbit**, both phase-consistent:
  - TOI-2597.01 (PC): K = 2.95 ± 0.56 km/s, about 30 M_J, R_p = 0.82 R_J.
  - TOI-7697.01 (PC, A7 host): K = 5.13 ± 0.94 km/s, about 50 M_J.
- The other brown-dwarf TOIs are waiting on their epoch RVs (`fetch_bd_rv.py`; the server is slow).

## Prior art

The Gaia DR4 brown-dwarf-desert paper (arXiv:2612.06171) and SB1 paper (arXiv:2612.07386) do not cross-match SB1 orbits with TOIs. The Gaia DR4 transit paper (arXiv:2612.03385, Table 1) fits Gaia epoch RVs for six TOIs among its own transit detections, including TOI-2836 with K = 8.44 ± 0.66 km/s (ours 8.61 ± 0.70). Only 12 of the 394 matches here are Gaia transit candidates. The exoplanet catalogue (arXiv:2612.15775) labels 10 SB1 companions under 20 M_J as Gaia-RVOI and names WASP-18 b, HIP 65 A b, KELT-1 b and TOI-5882 b as known SB1 systems. None of our 15 unconfirmed brown-dwarf TOIs appear in it.

## Reproduce

```
python fetch_orbits.py   # 24 async TAP jobs, about 10 min, writes data/orb_XX.csv (git-ignored)
python match.py          # writes data/toi_orbits.csv
```

## Final status (21 Dec 2026, full epoch-RV download)

- Epoch RVs: 6,850 hosts, 260,709 epochs; 6,672 TOIs fitted (`data/toi_epoch_rv_fits.csv`). Phase-locked K vs SB1 K₁: median ratio 0.98, robust scatter 4% (241 TOIs).
- Controls: shuffled ephemerides give 0.2 false BD-mass detections per trial vs 41 real (`shuffle_control.py`). Only 3 of 3,709 clean fits show a quadrature-only signal above 5σ.
- Light curves: `lc_vet.py` (robust per-event odd/even and secondary depths). Published brown dwarfs TOI-852/2521/2533/6285 pass.
- `select_bd.py` → `bd_candidates.csv` / `bd_candidates.md`: **15 new phase-consistent, unflagged brown-dwarf-mass TOIs** (2597, 7728, 3232, 4775, 7584, 1818, 299, 6974, 305, 6218, 5946, 7891, 2817, 4820, 3529). Withdrawn: 1139 (antiphase). Flagged: 2473 (12σ secondary), 6244, 7697, 6852, 5613.
- Likely EBs from epoch RVs: 88 in-phase stellar-mass + 9 antiphase PC/APC TOIs without NSS orbits (`data/epoch_rv_eb_flags.csv`).
- ExoFOP follow-up census: `data/exofop_followup.csv`. Ready-to-paste notes: `exofop_notes.csv` (NSS orbits) and `exofop_notes_epoch.csv` (epoch-RV results).
- Draft note: `NOTE.md` (about 1,000 words plus table).
