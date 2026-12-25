# A TESS Transit Test Shows That Most Short-period Brown-dwarf Orbits in Gaia DR4 Are Spurious

*Draft RNAAS note. Author: Julian [surname]. Status: draft for Julian to check; nothing submitted.*

## Abstract

Gaia DR4 lists single-lined spectroscopic (SB1) orbits for about 1,030 bright FGK dwarfs whose minimum companion mass
is 13–80 M_J with P < 10 d. A real companion transits with probability R⋆/a, whatever its true mass, and a brown dwarf
would give a ~1% dip that TESS turns into a TOI. Across the 537 TESS-observed systems with P < 2 d, R⋆/a sums to 158,
but none has a TOI or CTOI at the Gaia period. At 3–10 d, 6 of 30.7 transit (20%), consistent with contamination by
stars seen at low inclination. Short-period orbits also lack the circular orbits expected from tides. I conclude that
most DR4 SB1 brown-dwarf orbits with P < 2 d are spurious.

## Sample and test

- **Orbits:** I selected Gaia DR4 `nss_two_body_orbit` SB1 and AstroSpectroSB1 solutions with 0.5 < P < 10 d and
  significance > 10, for stars with G < 13.5, 0.4 < BP−RP < 1.6, M_G > 3 and R_FLAME < 1.6 R☉. Of these, 1,030 have
  m₂ sin i = 13–80 M_J, computed with the FLAME mass (1 M☉ if missing).
- **TESS coverage:** 1,007 of the 1,030 fall on TESS cameras in Sectors 1–96 (median 3 sectors; `tess-point`).
- **Transit test:** a transit needs |cos i| < R⋆/a, independent of the companion's true mass. So if an orbit is real
  and the companion is a brown dwarf (sin i ≈ 1), it transits with probability R⋆/a.
- **What counts as a transit:** a TOI or CTOI of any disposition (including false positives) within 15″ whose period
  matches the Gaia period within 1% (or a factor of 2 or 3).
- **Stars at low inclination:** a stellar companion seen at low inclination can also have m₂ sin i in the brown-dwarf
  range, and it never transits. I estimated this contamination by deconvolving the m₂ sin i distribution of all
  21,221 dwarf SB1 orbits in the same sample into true masses, assuming isotropic orbits (Richardson 1972; Lucy 1974).

## Results

| P (d) | N | Σ R⋆/a | stellar contamination (deconvolution) | transits observed | Gaia e < 0.05: brown-dwarf range / m₂ sin i > 150 M_J |
|---|---|---|---|---|---|
| 0.5–2 | 537 | 158.3 | 32% | **0** | 3% / 41% |
| 2–3 | 122 | 18.7 | 77% | 0 | 7% / 51% |
| 3–10 | 348 | 30.7 | ≥ 100% | 6 | 12% / 44% |

### 3–10 d: as expected

- **Transits:** six systems transit: TOI-569, TOI-239, TOI-7154, TOI-6218, TOI-2836 and TOI-2533
  (CTOI 418012030.01). All have
  m₂ sin i = 57–80 M_J.
- **Rate:** that is 20% of Σ R⋆/a.
- **Interpretation:** the deconvolution shows that stars at low inclination can supply all of the brown-dwarf-range
  orbits at these periods. So a low transit rate is expected here, and it is the brown-dwarf desert at work rather
  than a sign of bad orbits.

### P < 2 d: the orbits fail

- **Transits:** none of 537 systems transits.
- **Expected count:** if these orbits were as reliable as the 3–10 d ones, 0.20 × 158 = 32 transits would be expected
  (Poisson probability of zero, 2 × 10⁻¹⁴).
- **Contamination can't explain it:** stars at low inclination account for only 32% of the short-period
  brown-dwarf-range orbits, so the deconvolution predicts more transits, about 115, not fewer.
- **Quality cuts don't rescue them:**
  - Requiring rv_n_good_obs_primary ≥ 20 leaves 138 systems: 28 transits expected with the deconvolution estimate, or 8
    with the 3–10 d rate; 0 observed.
  - The 29 systems with significance > 20 give 6 expected (or 1.7); 0 observed.
- **Period distribution:** the number of orbits rises toward the shortest periods (168 at 0.5–0.75 d), where real
  brown dwarfs are rarest.

### Eccentricity check

- **Expectation:** tides circularize real binaries with P < 2 d. Gaia's stellar-mass SB1 orbits there show this: 41%
  have e < 0.05 (median e = 0.06).
- **Brown-dwarf range:** only 3% of the 601 Gaia orbits have e < 0.05 (median e = 0.31).
- **80–150 M_J:** median e = 0.29, so this range looks affected too. Transits confirm it: low-mass stellar companions
  of 80–150 M_J give planet-like dips, and at 3–10 d 28% of Σ R⋆/a transit (29 of 104.5). At P < 2 d, only 1 of the
  35 transits expected at that rate is seen (`control_match.py`).
- **Consistency:** this agrees with the Gaia team's remark that "numerous spurious solutions remain evident at short
  orbital periods and small velocity amplitudes" (Damerdji et al. 2026).
- **What's new here:** the transit test measures the effect independently, and it fails even after the quality cut
  above.

## Recommendation

- **P < 2 d:** treat Gaia DR4 SB1 orbits with P < 2 d and m₂ sin i ≲ 150 M_J as unconfirmed, whatever their
  significance, unless TESS shows a transit or eclipse at the Gaia period.
- **3–10 d:** brown-dwarf-range SB1 orbits are mostly genuine binaries, and many are stars seen at low inclination.
- **Small untested subset:** 22 short-period systems with rv_n_good_obs_primary ≥ 25 and gof > −1 predict 4.2 transits
  (1.2 with the 3–10 d rate), and 0 are seen. This subset is too small to judge on its own.

## Caveats

- **TOI completeness, measured:** the same cross-match recovers 53 of the 54 known transiting giant planets
  (R > 0.7 R_J) with P < 2 d around G < 13.5 FGK stars as TOIs or CTOIs at their period (98%; NASA Exoplanet
  Archive). At 3–10 d it recovers 330 of 337 (98%). So TESS would not miss brown-dwarf transits at these periods.
- **Deep stellar eclipses are different:** they are often vetted out before becoming TOIs, so the test only works for
  planet-like depths. Among SB1 orbits with m₂ sin i > 300 M_J and P < 2 d, TOI matches are only 2% of Σ R⋆/a.
- **Transits missed by the TOI process:** I searched TESS light curves of 216 systems with P ≥ 3 d,
  rv_n_good_obs_primary ≥ 20 and no TOI, within ±0.06 in phase of the Gaia conjunction. No convincing transit was
  found; 99% of injected 1% dips were recovered.
- **Grazing transits:** these are shallower and V-shaped, and could be labelled EB. I count TOIs of any disposition,
  so those are included.
- **Deconvolution assumptions:** it assumes equal detectability at fixed m₂ sin i. Selection on K would reduce the
  contamination estimate, which only strengthens the short-period result.

**Data and code:** https://github.com/JulianAttemptsCoding/shot-for-the-stars/tree/claude/moonshot/moonshot/rv_first
(`transit_rate.py`, `purity.py`, `summary.py`).

**AI disclosure:** the analysis code and this draft were produced with an AI assistant (Claude, Anthropic). The author
checked the results.

## References

- Damerdji, Y., Gosset, E., et al. 2026, A&A, Gaia DR4: Single-lined spectroscopic binaries and multiple systems
  (arXiv:2612.07386)
- Guerrero, N. M., et al. 2021, ApJS, 254, 39
- NASA Exoplanet Archive 2026, Planetary Systems Composite Parameters, doi:10.26133/NEA13
- Burke, C. J., et al. 2020, tess-point, ASCL:2003.001
- Lucy, L. B. 1974, AJ, 79, 745
- Richardson, W. H. 1972, JOSA, 62, 55
