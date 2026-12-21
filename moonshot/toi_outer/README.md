# Outer Gaia DR4 orbits around TOI hosts (parked)

`fetch_host_orbits.py` pulls every `gaiadr4.nss_two_body_orbit` row for the 7,810 TOI host Gaia IDs (1,301 orbits).
`outer.py` converts each orbit to a companion mass: astrometric orbits use Thiele-Innes a0 under a dark-companion assumption; SB1 orbits use m2 sin i.
It flags orbits with P > 3x the longest TOI period as outer companions (737 rows). Of these, 13 are planet-mass and 21 brown-dwarf-mass astrometric solutions.

**Prior-art check, and why this is parked.** The Gaia DR4 exoplanet paper (arXiv:2612.15775, Sect. 2.2) selects every TBO solution with m2_upper < 30 M_J from `nss_masses`, giving 7,535 sources. Its text and tables name many of these hosts by TOI or Gaia ID: TOI-1260, 756, 2295, 2537, 1736, 3693, 5614, 1533, 677, 778, 1416, 6965, 5083, 6006, 7480, 5631 and 5802.
The rest (e.g. TOI-876, 7382, 3492, 4103, 7747, 7509, 2356, 6299) are presumably in that public candidate list too, so a cross-match adds little.
Dark-companion masses are lower limits whenever the companion is luminous, and periods near the 66-month baseline are poorly constrained.
