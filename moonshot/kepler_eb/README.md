# Kepler eclipsing binaries × Gaia DR4 SB1 orbits: which eclipse is which?

**Idea:** in a star + star binary, the deeper eclipse happens when the hotter-per-area star is covered.
If Gaia's SB1 orbit puts Kepler's primary (deeper) eclipse at the conjunction where the visible star is in front
(antiphase), the faint companion has the higher surface brightness. That points to a hot compact companion, unless the
visible star is evolved.

**Data:**
- Kirk et al. 2016 Kepler EB catalogue (VizieR J/AJ/151/68/catalog via the CfA mirror): 2,876 EBs, of which 1,887 have
  Kp < 15.
- Matched 6″ to Gaia DR4 and `nss_two_body_orbit` (`xmatch_orbits.py`): 273 EBs have a Gaia SB orbit.
- 243 are SB1 with Gaia period = Kepler period within 1%.

**Classification (`classify.py`):**
- 179 are in-phase (normal), which confirms the conjunction convention.
- 33 are antiphase; 31 are other.
- The positive controls (KOI-74, KOI-81, KIC 10657664, KOI-1224, KIC 4169521: hot white dwarfs with A/F stars) have no
  Gaia SB1, because the RVS fails on hot stars, so they could not be tested.

**Antiphase explained:**
- 22 of the 33 antiphase primaries sit on the giant/subgiant branch, against 70 of 179 for in-phase. An evolved primary is
  cooler per area than its main-sequence companion, so the antiphase eclipse is expected.
- The 4 circular "dwarf" antiphase systems (KIC 5017058, 10987439, 10601579, 8559863) lie 1–2 mag above the main
  sequence.
- All 4 have deep primary eclipses (14.7%, 1.8%, 5.8%, 4.7%; `depths.py`, Kepler PDCSAP), so their companions are stars.
  Occulting a white dwarf cannot remove more than about 0.5% of the light.

**Result:** there is no hidden white dwarf among the 243 Kepler EBs with Gaia SB1 orbits. Antiphase timing in a
main-sequence star with a shallow dip, as in Kepler-1541 b (153 ppm) and TOI-5761.01 (3.7 ppt), is rare, which
supports the white-dwarf interpretation in `../kepler1541/NOTE.md`.
