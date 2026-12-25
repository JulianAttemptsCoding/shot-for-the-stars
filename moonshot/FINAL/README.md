# Finished work (25 Dec 2026)

On Julian's laptop, the folder `READY_TO_SEND` (next to `moonshot`, not on GitHub) has the same files with the e-mail address filled in, and
the page `START.html` with the text of every e-mail. Only Julian sends them.

| File | Content | Goes to | Status |
|---|---|---|---|
| `circle_packings.zip`, `circle_packings_list.csv` | 243 circle packings, each better than the value listed on 25 Dec 2026 | [Packomania](https://www.packomania.com/) | not sent. Must arrive by 31 December, German time |
| `paper1_white_dwarfs.pdf` | three white dwarfs that pass behind their stars | [CAOSP](https://www.astro.sk/caosp/caosp.php) | not sent |
| `paper2_red_dwarfs.pdf` | eight red dwarfs that eclipse larger stars | CAOSP | not sent |
| `paper3_false_gaia_orbits.pdf` | most short Gaia orbits with brown-dwarf masses are not real | CAOSP | not sent |
| `moving_patterns*` | 26 spaceships in range-2 cellular automata | [5S database](https://speedydelete.com/5s/) | submitted 25 Dec, [issue 24](https://github.com/speedydelete/sssss/issues/24) |

The papers are in the journal's own LaTeX format (class caosp310). `python moonshot/tools/build_final.py` rebuilds this folder.

## Before a paper is sent
1. Read it. It says that the author checked the results, and a referee will ask questions.
2. Open every reference once. All were matched with Crossref, arXiv or Zenodo on 25 December, or are web pages that opened that day.
3. Repeat the search for earlier claims if more than a day has passed (`priorart/sameday.py`).
4. The journal asks for a complete postal address. The papers only say "Independent researcher".
5. Keep the AI disclosure.
