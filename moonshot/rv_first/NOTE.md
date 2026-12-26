# Testing Short-period Gaia DR4 Spectroscopic Orbits of Dwarfs with TESS and with Velocities Left out of the Fit

*Draft note. Author: Julian Juan. Status: for Julian to check; nothing submitted.*

## Abstract

Gaia DR4 lists 537 single-lined orbits with P < 2 d and minimum companion masses of 13–80 M_J around FGK dwarfs observed by TESS. None has a transit candidate at the Gaia period, but stellar companions at low inclination could explain that. I tested the orbits in two other ways. The tidal brightness variation has the predicted phase in 5 of 72 sensitive systems, against 109 of 117 for stellar-mass companions. For 54 systems I could identify velocities that the DR4 fit probably left out. They do not follow the published orbits: the weighted mean slope is −0.01 (−0.15 to 0.13), against 0.92 (0.74 to 1.06) for secure binaries. Most of the orbits that could be tested are therefore not confirmed and are probably false. Neither test reached 346 of the 537 systems. DR4 inflates the significance of overfitted orbits. Without that rescaling, 85% of the 537 fall below 10, and none of the 95 of these tested with TESS passes. I recommend using the original significance for such orbits.

## Background

Damerdji et al. (2026) note that spurious solutions remain in DR4 at short periods and small amplitudes. Mathur (2026) showed that 9% of short-period orbits are impossible because the star is too large, a test that cannot see bad orbits around small stars. Transit counts also point to bad orbits: MV2 of Munim, Inc. (2026) found 3 of 408 expected transits for DR3 orbits in the brown-dwarf range. Daniel (2026) found a similar shortage in DR4, but showed with the tidal (ellipsoidal) variation that at least 65% of the orbits are real where that test is sensitive, most of them stellar companions at low inclination. Most of that sample is evolved stars. Here I test dwarfs.

## Sample

I selected DR4 SB1 and AstroSpectroSB1 orbits with 0.5 < P < 2 d, significance > 10 and minimum companion mass 13–80 M_J, for stars with G < 13.5, 0.4 < BP−RP < 1.6, absolute magnitude > 3, parallax > 1 mas and R < 1.6 R_☉. TESS observed 537 of them, and all 537 are of type SB1. Their R⋆/a sums to 158, and none has a TOI or CTOI at the Gaia period.

## Tidal phase test

A real close binary is faintest at both conjunctions, so its second harmonic has a phase that the Gaia orbit predicts. I fitted TESS-SPOC light curves (Caldwell et al. 2020), using the amplitude formula of Morris & Naftilan (1993) with the coefficients of Claret (2017), and kept the 141 stars whose predicted phase is known to 0.08 cycles. An orbit passes if the signal exceeds 4 times the noise and lies within 45° of the predicted phase. I call it confirmed below, but a pass shows only that the phase is consistent; chance passes are counted with the control. A star is sensitive if the largest signal its orbit allows is at least 30 times the noise. Tab. 1 gives the results, with 95% intervals in brackets. "Excluded" means that there is no signal, although even a companion as heavy as the star at its lowest possible inclination would show one.

**Table 1.** Tidal phase test for dwarfs with P < 2 d.

| Minimum mass (M_J) | Sensitive stars | Confirmed | Excluded |
|---|---|---|---|
| 13–80 | 72 | 5 [2–15%] | 19 |
| 80–150 | 59 | 27 [33–59%] | 24 |
| 150–300 | 54 | 46 [73–93%] | 5 |
| > 300 | 117 | 109 [87–97%] | 0 |

As a control I repeated the fit at a wrong period, 1.0371 P. None of the 72 stars then shows a signal. Among all 141 stars, 5 do, 3 of them near the predicted phase. All 3 belong to the 46 stars with an original significance of 10 or more (see below).

I repeated the test with a second program that has its own detrending and takes the noise from neighbouring frequencies. It confirms the same 5 of the 72 stars, and 109 of 117 with companions above 300 M_J. At three wrong periods it finds 0, 0 and 1 signals at the predicted phase among 140 stars.

Low inclination does not explain the missing signals. I simulated stellar binaries with random orientations, including Gaia's loss of velocity precision for fast rotators. If all 72 orbits were real, about 53 would be confirmed. The real fraction is 9% (3–21%). If every orbit had the lowest inclination allowed for a companion no heavier than the star, it would still be below 47%.

## Velocities probably left out of the fit

The DR4 pipeline dropped deblended transits of stars fainter than G_RVS = 12 (Damerdji et al. 2026). The epoch tables still list these velocities, marked by bit 56 of `radial_velocity_status`. I used only stars where removing them reproduces the catalogue number of epochs and at least four are left out. An equal number does not prove that exactly these epochs were dropped. I regressed them on the published orbit with a free offset and errors scaled to the residuals. A correct orbit gives a slope of 1 and a wrong one 0. The mean over stars is weighted by the inverse variance plus 0.04, and its interval comes from a bootstrap over stars. For 54 of the 537 stars (501 velocities) it is −0.01 (−0.15 to 0.13). For 29 secure binaries, with minimum masses above 150 M_J and original significance above 15, it is 0.92 (0.74 to 1.06). The unweighted means are −0.15 and 0.79.

A second check needs no error model. I compared each orbit with the same orbit shifted to random phases. The left-out velocities of the secure binaries prefer the published phase by 4.9 standard deviations, those of the sample by 0.3. Both tests work only on averages: 11 of the 29 secure binaries have individual slopes below 0.5.

## Why the catalogue significance misleads

DR4 rescales each covariance matrix to a goodness of fit of zero, which can inflate the significance of an overfitted orbit (Damerdji et al. 2026). This can be undone. With n = N − 6 for N = `rv_n_good_obs_primary`, x = 2/(9n) and F the goodness of fit, the reduced χ² is (F x^{1/2} + 1 − x)^{3}. The original significance is the catalogue value times the square root of the reduced χ². For the 65 stars where I also computed it from the epoch velocities, the two agree within a few percent.

- **Below 10:** 456 of the 537 orbits. Of the 95 tested with TESS none is confirmed, where 54–59 would be if all were real. One of them, Gaia DR4 2023701767129898624 (original significance 9.5), lies at the detection limit: it passed in one of two runs of the second program.
- **At 10 or more:** 81 orbits. Of the 46 tested, 10 are confirmed, a real fraction of 35–40% (18–66%). The second program confirms 11, of which 8 are the same. The wrong-period control suggests that up to 3 of the 10 could be chance.

I chose the limit of 10 after seeing these stars. Daniel's (2026) published phase measurements, which I did not use for that choice, show the same trend: 1 of 32 orbits is confirmed below 10, 12 of 31 at 10–15, 21 of 32 at 15–20, and 86 of 107 above 20. This accounts for most of the difference between the two samples, whose median values are 21 (Daniel) and 4.5 (this paper).

I do not give a fraction for all 537 orbits. If the untested stars behaved like the tested ones of the same significance, about 6% would be real. But the tested stars are brighter (median G = 11.9 in the phase test, 13.0 for the rest), and this assumption cannot be checked with these data. A high original significance alone does not validate an orbit either: none of the seven tested systems with a reduced χ² above 3 passes.

## Eccentricity is not evidence

The median eccentricity of these orbits is 0.29, although tides should circularize them. This does not show that they are false. Circular orbits refitted with the real DR4 epochs and errors of 45 of these stars give a median of 0.30.

## Recommendation

For dwarfs with P < 2 d, use the original significance, not the catalogue value. Below 10, treat an orbit as unconfirmed. Orbits at 80–150 M_J need the same care.

## Caveats

- Only 191 of the 537 orbits were reached by either test. The tests overlap in four stars, and the results apply to the tested stars.
- The stars with left-out velocities have the poorest fits (median original significance 3.5).
- I found no earlier use of left-out velocities or of the original significance to test DR4 SB1 orbits (Zenodo and arXiv, 25 December 2026).

Code and tables: https://github.com/JulianAttemptsCoding/shot-for-the-stars/tree/claude/moonshot/moonshot/rv_first/qa. This work uses data from ESA Gaia DR4 and NASA TESS (MAST). Under the direction of the author, AI assistants (mainly Claude, Anthropic) did the searches and the analysis and wrote the code and the text. The main numbers were recomputed with separately written programs, also by AI assistants, in part by a second system (OpenAI Codex). The author is responsible for the content.

## References

- Caldwell, D. A., et al. 2020, RNAAS, 4, 201
- Claret, A. 2017, A&A, 600, A30
- Damerdji, Y., Gosset, E., et al. 2026, A&A, arXiv:2612.07386
- Daniel, N. 2026, Zenodo, doi:10.5281/zenodo.25245690
- Mathur, V. 2026, Zenodo, doi:10.5281/zenodo.25125989
- Morris, S. L., & Naftilan, S. A. 1993, ApJ, 419, 344
- MV2 of Munim, Inc. 2026, Zenodo, doi:10.5281/zenodo.25579765
