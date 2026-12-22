# Prior-art checks (22 Dec 2026): run these BEFORE calling anything new
1. `zenodo_sweep.py`: reads the text files of ~640 Zenodo records from 2026 for our star IDs (`ids.csv`). Known positives are built in as controls. Files are data only.
2. `name_grep.py`: the same cache searched by TOI name.
3. ExoFOP observer notes: `https://exofop.ipac.caltech.edu/tess/download_obsnotes.php?output=pipe` (all notes, 18 MB). The per-target JSON (`exofop_notes_check.py`) does NOT contain them, but does give imaging companions.
4. arXiv, VizieR EB catalogues (`tools/eb_bulk.py`), VSX, Gaia DR4 tables. SIMBAD has been down.
## Outcome
- White-dwarf note: Kepler-1541 b is credited to Gaia Collaboration 2026 (Exoplanet Archive has already made it a false positive); TOI-5307 to F. Murgas's suggestion. No earlier white-dwarf claim found for TOI-5761, TOI-6493, CTOI 290048573, TIC 238067278.
- Brown-dwarf note: only TOI-299, 2817, 4820 have no earlier report. ON HOLD.
- CTOI packets TIC 190943559 and 388560514: already posted by others. Withdrawn as new.
- Long-period EBs: 24 of 72 unlisted.
