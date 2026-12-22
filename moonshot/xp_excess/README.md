# Gaia XP blue-excess test for the hot white dwarf predicted in TOI-5761

**Question:** a 15,000 K white dwarf with R = 0.0126 R☉ beside the K1V host (0.78 R☉) should add about 2.0% of the
flux at 400–450 nm and about 4–6% at 340–400 nm. Does the Gaia DR3 XP spectrum show it?

**Method (`xp_blue_excess.py`, GaiaXPy 3.0):**
- Calibrated XP spectra (336–1020 nm) for TOI-5761, for Kepler-1541 (cool 4,700 K white dwarf: null test), and for
  60 matched single K dwarfs: BP−RP 1.028–1.056, M_G 5.55–5.9, RUWE < 1.15, non_single_star = 0, |b| > 12°.
- Each spectrum is normalised at 600–700 nm and divided by the control median. The control spread comes from
  leave-one-out.

**Result:**

| band | TOI-5761 | Kepler-1541 | control median ± robust σ |
|---|---|---|---|
| 340–400 nm | +0.60% | −0.47% | −0.47 ± 10.55% |
| 400–450 nm | −1.57% | +0.63% | +0.05 ± 3.76% |
| 450–500 nm | +0.11% | −0.27% | −0.03 ± 1.45% |
| 800–1000 nm | −1.69% | +0.28% | −0.06 ± 1.80% |

**Inconclusive.** The spread among single K dwarfs (mostly metallicity) is larger than the predicted white-dwarf
excess, so XP spectra can neither confirm nor exclude the 15,000 K white dwarf. TOI-5761 sits at −1.0σ from the
prediction at 400–450 nm. A UV spectrum or photometry (Swift/UVOT, HST) remains the decisive test, and the white-dwarf
note should not cite XP as support.

**22 Dec:** the white dwarf is now put at about 18,000–19,000 K, not 15,000 K (`../wd_candidates/README.md`). The predicted excess above was not recomputed; the test stays inconclusive.
