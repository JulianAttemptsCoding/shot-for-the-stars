# Self-lensing white dwarfs in Gaia DR4 velocity orbits
A white dwarf crossing in front of its star on a wide orbit briefly BRIGHTENS it. Gaia gives the crossing times, so only those TESS sectors are needed.
- **Prior art (Dec 2026):** arXiv:2612.16695 (Kawahara et al.) searched 14,344 DR4 binaries, found TIC 272090787 (79.6 d) and TIC 382044802 (21.7 d); arXiv:2612.19298 found the first independently.
  Their normal-mass white-dwarf selection used Orbital/AstroSpectroSB1 solutions; pure SB1 orbits entered only through the massive-companion selection. (Read from the HTML text; the numeric cuts were lost in extraction: check the PDF before claiming a gap.)
- **This search:** SB1-type orbits, P 15-1000 d, G<13, R<1.8, M2min 0.45-1.4, predicted net pulse >150 ppm, conjunction error <1.5 d at the TESS epoch: 2,424 stars, 2,143 with a predicted crossing in a TESS sector.
- **Controls:** both published systems pass the cuts (M2min 0.63 and 1.03; published ~0.64 and 1.04) and are searched blind.
- Steps: `targets.py`, `visibility.py SB1`, `tools/tic_by_cone.py`, `fetch.py`, then the pulse search.
