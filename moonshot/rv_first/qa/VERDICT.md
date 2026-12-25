# Verdict on `NOTE.md`: "most short-period brown-dwarf orbits in Gaia DR4 are spurious"

24 December 2026. Every number comes from a script in this folder (see `README.md`).

## Answer

**The claim is right for the draft's sample, but the draft does not prove it, and it must not go out as written.**

- About **6% of the 537 orbits are real; a cautious upper limit is 16%.**
- The draft's two arguments (no transits, eccentric orbits) do not hold up on their own.
- Two other statements in the draft are wrong or unsupported (see "What must change").
- The transit argument is already public: for DR3 (Munim) and for DR4 (Daniel).
- Three tests that are not in the draft do support the claim, so the note can be saved. A replacement is in `NOTE_proposed.md`.

"Real" means: the published orbit describes a real binary at that period, whatever the companion is.

## The evidence

### 1. Tidal phase test with TESS (Daniel's method, on our stars)

A real close binary is faintest twice per orbit, at the times the Gaia orbit predicts. 192 of the 537 stars have TESS-SPOC light curves, and for 141 the phase is
known well enough. The other 345 have only QLP, which removes the signal. "Sensitive" means the largest allowed signal is at least 30 times the noise.

| Dwarfs with P < 2 d | sensitive stars | confirmed at the predicted phase | excluded at every inclination |
|---|---|---|---|
| **13-80 M_J (the draft's orbits)** | 72 | **5 = 7% (2-15%)** | 19 = 26% (17-38%) |
| 80-150 M_J | 59 | 27 = 46% (33-59%) | 24 = 41% |
| 150-300 M_J | 54 | 46 = 85% (73-93%) | 5 = 9% |
| > 300 M_J (positive control) | 117 | 109 = 93% (87-97%) | 0 |

- **Low inclination cannot rescue the orbits.** If all 72 were real stellar binaries with the inclinations Gaia would select, about 53 should be confirmed, not 5.
  That gives a real fraction of 9% (3-21%). Even if every orbit had the lowest inclination allowed for a companion no heavier than the star, the limit is < 47% (95%).
- SAP and PDCSAP fluxes agree (amplitude ratio 0.99).

### 2. Gaia velocities that the DR4 fit left out (independent of TESS)

The DR4 pipeline dropped deblended transits of stars fainter than G_RVS = 12. These are valid velocities the orbit never saw. A correct orbit predicts them (slope 1); a wrong one does not (slope 0).

| | stars | left-out velocities | mean slope (95%) |
|---|---|---|---|
| 13-80 M_J | 54 | 501 | **-0.01 (-0.15 to 0.13)** |
| secure binaries, > 150 M_J (control) | 29 | 235 | 0.92 (0.74 to 1.06) |

- The real fraction is below 11% (95%). Other ways of averaging give limits of 16-35%.
- **This works only on averages.** 11 of the 29 secure binaries have slopes below 0.5, because deblended velocities are often poor. I do not use it to judge single stars.
- These 54 stars have the poorest fits (median un-rescaled significance 3.5), so they do not represent the better orbits.

### 3. The catalogue significance is inflated, and this explains many of the bad orbits

DR4 rescales each covariance matrix to a goodness of fit of zero. Damerdji et al. (2026) say this can "inadvertently inflate" the significance of
overfitted orbits, and that the original value can be recovered. I recovered it:

- The K errors of our orbits are 0.41 times what the epoch errors allow; after undoing the rescaling the ratio is 1.08 (control: 1.82 and 0.99).
- **85% of the 537 fall below a significance of 10**, the draft's own limit (control: 1%). For 36%, Gaia's own test finds velocities consistent with a constant (control: 0%).

| Un-rescaled significance | orbits in the 537 | tested with TESS | confirmed | expected if all were real | real fraction (95%) |
|---|---|---|---|---|---|
| < 10 | 456 | 95 | **0** | 54-59 | < 7% |
| >= 10 | 81 | 46 | 10 | 25-29 | 35-40% (18-66%) |

I chose the limit of 10 after seeing our stars. Daniel's stars, which I had not used for that choice, show the same pattern (his own measurements, 202 sensitive stars):
confirmed 1/32 below 10, 12/31 at 10-15, 21/32 at 15-20, 34/46 at 20-30, 52/61 above 30.

### Why Daniel finds 65% and we find 7%

- His sample has a median un-rescaled significance of 21; ours has 4.5.
- This explains most of the gap, not all: his rates predict 14 confirmations among our 72 stars, and there are 5. His own stars with R < 1.6 R_sun also do worse.
- His explanation does fit our few real orbits: they are mostly low-mass stars (implied median mass about 125 M_J) seen at moderate or low inclination.

## Status of the 537 orbits, star by star (`star_table.csv`)

| | orbits |
|---|---|
| Confirmed by the TESS phase | 10 (2%) |
| Varies at the Gaia period, phase not confirmed | 9 (2%) |
| Excluded at every inclination for a companion no heavier than the star | 20 (4%) |
| Tested with TESS, no signal, inconclusive | 102 (19%) |
| Not tested with TESS | 396 (74%) |

So few orbits are settled one by one. The 6% is a statement about the population: 0% of the 456 plus about 38% of the 81. The 16% adds the upper limits of both groups.
It assumes that the stars without TESS-SPOC data behave like the tested ones with the same un-rescaled significance.

## What must change in the draft

| In the draft | Verdict |
|---|---|
| Title: "A TESS Transit Test Shows ..." | **Change.** The transit test does not show it. |
| 0 transits, sum of R*/a = 158 | Correct (both reproduce; Daniel's search of 104 of these stars finds no transit either), but low-inclination binaries also give no transits. |
| "Contamination can't explain it" from the deconvolution | Right conclusion, weak method. A simulation with isotropic binaries and Gaia's loss of precision for fast rotators supplies only 5-8% of these orbits. A companion mass law that rises steeply toward low masses would supply more. |
| Eccentricity check (median e = 0.31 means not circular) | **Remove.** Circular orbits refitted with the real epochs and errors give a median e of 0.30. At equal un-rescaled significance, stellar-mass orbits are just as eccentric. |
| "Unconfirmed, whatever their significance" | **Wrong.** Above an un-rescaled significance of 15, about half of our orbits and 77% of Daniel's are real. |
| "3-10 d: mostly genuine binaries" | **Unsupported.** Not tested here. Daniel's rates would confirm about 40% of them. |
| "What's new here: the transit test" | **No longer true**, see below. |

## Other checks asked for

- **Aliases and scan-law periods:** no pile-ups. The orbits are spread evenly in frequency (0.5-1.5 per day, KS p = 0.16), as random noise peaks would be. Real binaries drop by a factor of 56 over the same range.
- **Line broadening:** available for 8 confirmed stars; the inclinations from rotation and from the tidal amplitude broadly agree (medians sin i = 0.46 and 0.60).
- **False alarms:** at 3/P, where a tidal signal should be weak, 1 of 141 stars passes the same threshold. 10 of 12 signals have the right phase where chance gives 3 (p = 4e-5).

## Prior art

- **MV2 of Munim, Inc.** (Zenodo 25579765; file dated 19 Nov 2026): the same transit argument for **DR3**, 2,180 stars at P = 1-13 d, 408 transits expected and 3 seen, with
  low inclination included. Their conclusion: most of these DR3 orbits "must be wrong". They pre-registered a DR4 version; I found no graded result in the 23 Dec release, but one could appear any day.
- **Daniel** (Zenodo 25245690, 15 Dec 2026): transit shortage and phase test for DR4, mostly evolved stars.
- **Mathur** (Zenodo 25125989, 12 Dec 2026): 9% of short-period DR4 orbits are impossible because the star is too large. The paper notes that its test cannot see bad orbits around small stars; 2 of our 537 are in its table.
- **Damerdji et al.** (arXiv:2612.07386): already say that spurious and overfitted orbits remain at short periods.
- **What I found no earlier listing of:** the test with left-out velocities, the use of the un-rescaled significance to separate real from false orbits, and a phase test for dwarfs at P < 2 d.
  Searched on Zenodo and arXiv on 24 Dec 2026.

## What I could not check, and what a reader should know

- **The wrong-period null test was not completed.** It never got a queue slot (too little free memory). A partial run covered 3 stars and means nothing. The 3/P check above is a substitute, not the same test.
- **No injection test through the light-curve code.** Sensitivity is calculated; the 93% recovery of the control supports it.
- **I tightened the "excluded" rule after the first control run**, which had wrongly excluded 4 of 117 secure binaries. The control's 0 is therefore not an independent error rate.
- **Constant stars did not imitate these orbits in a small simulation** (0 of 24 trials reached a catalogue significance of 10). DR4 processed a very large number of stars, so a tiny rate could be enough, but I have not shown that.
- 346 of the 537 orbits (64%) were reached by neither test.

## Next step

Finish the wrong-period null test when the laptop has about 2.5 GB free (command in `README.md`). It is the one control still missing.
