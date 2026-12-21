# Gaia DR4 eclipsing binaries × SB1 orbits: conjunction test at scale

- **Sample:** `gaiadr4.vari_eclipsing_binary` joined to `nss_two_body_orbit` (SB1, AstroSpectroSB1,
  EclipsingSpectroSB1), with the period matching to 1%: 10,175 systems (`eb_sb1.csv`).
- **Method** (`classify.py`): the phase of the companion-in-front conjunction on the Gaia EB ephemeris, where the
  primary is the deepest point in G.
- **Overall:** 8,355 in phase, 1,443 antiphase, 377 other.
- **Antiphase fraction rises with height above the main sequence:** 29% for systems more than 3 mag above it, against
  3–7% within 1.5 mag. Evolved or Algol-type primaries are cooler per area than their companions, so this is expected.
- **Near-MS, circular, one dominant eclipse** (secondary < 0.3 × primary): 680 systems.
  - 658 (97%) are in phase. This validates the sign convention used in `../kepler1541/NOTE.md`.
  - The 21 antiphase ones all have eclipses of 3.5% or deeper (`wd_candidates_gaia_eb.csv`). Several are
    EclipsingSpectroSB1 with K < 5 km/s, where the RV phase is unconstrained. The rest look like Algols: a hot star
    eclipsed by a cool, line-rich star that dominates the RVS spectrum.
- **Result: no white-dwarf candidates here, by sensitivity.**
  - A white-dwarf occultation in front of an F/G/K star is ≲ 0.1% in G.
  - Gaia's sparse epoch photometry cannot classify eclipses that shallow, so this route cannot find them. TESS/Kepler
    transit candidates can, as with Kepler-1541 b and TOI-5761.01.
