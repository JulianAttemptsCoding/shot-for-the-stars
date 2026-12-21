# Kepler-1541 b: the Kepler dip is the occultation of a cool white dwarf

**Status (21 Dec 2026):** result found and checked; draft note in `NOTE.md`. Nothing submitted.

Kepler-1541 b (KOI-4024.01, KIC 10714072, Gaia DR4 2131643641112197888) was statistically validated as a
1.95 R⊕ planet with P = 8.407 d (Morton et al. 2016). The Gaia DR4 brown-dwarf-desert paper
(Gaia Collaboration 2026, arXiv:2612.06171, Sect. 6.2) used the Gaia **astrometric** orbit alone to show
that the transiting object is a ~0.5 M☉ dark companion, which they argued is a white dwarf.

That paper did not use the Gaia DR4 **RVS** data. This directory adds three things:

| Check | Result |
|---|---|
| Gaia DR4 SB1 catalogue orbit (nss_two_body_orbit) | P = 8.4060 ± 0.0027 d (Kepler 8.40699), K₁ = 39.2 ± 4.7 km/s, γ = −83 km/s, significance 8.4. Its elements predict the companion's **occultation** at phase +0.02 ± 0.10 of the Kepler event, and its transit half a period away. `t_periastron` is relative to J2017.5 (χ² = 18.7 for 20 epochs, vs 437 for J2016.0). |
| Our Keplerian fit to 20 valid Gaia epoch RVs, P fixed (`physics.py`, 300 bootstraps) | K₁ = 47 [43, 53] km/s, e = 0.04 (bootstrap 0.10 [0.04, 0.18]), χ² = 15.1/15. Occultation within 0.1 in phase of the Kepler event in 97% of bootstraps; transit there in 0%. With sin i ≈ 1: **M₂ = 0.55 [0.49, 0.64] M☉** (M₁ = 0.813) or 0.57 [0.52, 0.67] (FLAME M₁ = 0.886). |
| Circular phase-locked fit (`rv_phase_test.py`, same code as the TOI search) | K_lock = −46.8 ± 3.2 km/s (antiphase, 14.5σ). Free-phase offset 0.488 ± 0.006 cycles. |
| Orbit-size check | The RV orbit gives a₁ sin i = 0.0356 au = 85 µas at 417 pc. The astrometric posterior gives a₀ = 81 [66, 107] µas. |
| Kepler LC, 17 quarters PDCSAP (`kepler_lc.py`) | Depth at the Kepler event 153 ± 16 ppm. At phase 0.5 (the white dwarf's transit): −23 ± 16 ppm, a slight brightening. No dip in phases 0.40–0.60 (rms 19 ppm, range −44 to +36). |
| Self-lensing model (`physics.py`) | Predicted dip at the WD transit is disk occultation minus self-lensing (Agol 2003): +45 ppm for 0.50 M☉, −15 for 0.55, −72 for 0.60. The flat light curve at phase 0.5 needs M_wd ≈ 0.52–0.60 M☉, which agrees with the RV mass. |
| WD temperature from the occultation depth | Blackbodies over 430–890 nm, R_wd from Nauenberg (1972): **T_wd ≈ 4,600–4,900 K**. That is a cool, old white dwarf, which fits the old-population kinematics (γ = −83 km/s). |

**Interpretation.** The RVs show the K dwarf on the near side of its orbit at each Kepler event. The
companion is therefore **behind** the star, so the 150–170 ppm dip is the white dwarf's occultation (its
secondary eclipse), not a transit. The white dwarf's transit half an orbit later does not show, because
gravitational self-lensing almost exactly cancels the light its disk blocks. Astrometry alone cannot
tell the two conjunctions apart: the orbit is unchanged under ω → ω+π, Ω → Ω+π, and the Gaia paper folds
Ω onto [−40°, 140°). The paper's "transit-time agreement" is therefore really an agreement with the
occultation. The RVs break the degeneracy.

**Prior art.** arXiv full-text and abstract searches for "Kepler-1541", "KOI-4024" and "10714072" find
only arXiv:2612.06171. That paper reaches the white-dwarf conclusion from astrometry plus the CMD. The RV
mass, the occultation geometry, the self-lensing cancellation and the WD temperature are not in it.

**Files.**
- `data/gaia_dr4_epoch_rv.csv` and `data/gaia_dr4_nss_orbit.csv` are the public Gaia DR4 data.
- The scripts are `rv_phase_test.py`, `physics.py`, `kepler_lc.py` (needs the venv: lightkurve, wotan) and `figure.py`, which writes `kepler1541.png`.

**Caveats.**
- There are only 20 valid RVS epochs.
- The WD temperature is a blackbody estimate; real cool-WD atmospheres differ.
- The self-lensing prediction depends on R⋆ (0.81 R☉) and the WD mass–radius relation, so it is used as a consistency check, not a measurement.
- An eccentric orbit would shift the second conjunction from phase 0.5. The scan over 0.40–0.60 covers this.

## Doppler beaming test (`beaming_test.py`, 22 Dec): consistent, not significant
- **Prediction:** K₁ = 47 km/s gives A_beam ≈ 4 α K/c ≈ 650 ppm (α ≈ 1.05 for a ~5,800 K star in the Kepler band). In
  the antiphase geometry the maximum falls at phase 0.75 (−sin 2πφ, phase angle 180°).
- **Kepler PDCSAP, 17 quarters, events masked, per-quarter cubic trend:**
  - sin 2πφ = −698 ± 323 ppm, cos 2πφ = +57 ± 168. That is 701 ppm at a phase angle of 175°, matching the predicted
    amplitude and phase.
  - P/2 (ellipsoidal) terms are < 130 ppm, as expected (predicted ~100 ppm).
- **But not significant:**
  - Single quarters range from −2,656 to +2,751 ppm.
  - The same fit at 120 random periods (3–20 d) gives a median amplitude of 255 ppm and a 95th percentile of 1,583 ppm.
  - So multi-day variability or systematics dominate. Not used in the note.
