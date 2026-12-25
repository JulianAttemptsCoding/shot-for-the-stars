# How to send packings to Packomania

Read on 24 Dec 2026 from the site's own pages (`hints.html`, `pending-requests.html`, home page). Nothing has been sent.

- Send by e-mail to the address at the bottom of https://www.packomania.com/ (E. Specht). The date of arrival counts: "All submissions
  will be processed, within each category, in strict order in which they are received."
- The home page says: "Please be advised that no new results will be accepted in January. All submissions will be strictly ignored."
  So it has to arrive by 31 Dec 2026 (German time), or wait until February 2027.
- Processing takes months. Until then an entry stands in the public list of pending requests with name, date and category.
- Credit: the finder's name in the "reference" column, in the history of updates and in `author.txt`. Several listed finders name an
  AI system or work with one, and I found no rule against it. Say plainly how the packings were found.
- Files: one per packing, named like `chp120.pck`, zipped together. Line 1: radius. Line 2: name. From line 3: x y.
  The container has circumradius 1 and centre (0,0), flat side down, as in the site's own coordinate files.
- The files in `pck/` have the word NAME in line 2. `python moonshot/packings/set_name.py "Your Name"` fills it in and rebuilds the zip.
- Just before sending, run `python moonshot/packings/run_batch.py --finish` after a fresh read of the tables (the unattended run does both),
  drop every file whose gain in `records.csv` is not above 1e-9, and look at the pending list for the same category.

Suggested text: "Dear Prof. Specht, here are N candidates for chp, coc, cno, cdc, chd and cdd in the .pck format. They were found
with a basin-hopping program written with the help of an AI system (Claude) and checked in 60-digit arithmetic. Best regards, ..."

## Friedman's Packing Center
E-mail with a picture in the same orientation, colour, pixel size, file type and name as the one it replaces, the side or radius to
5 decimals, the full name, and for a new submitter some words on the method. Extensions only up to n = 50. Pages there changed daily in
December 2026. I have not tried it.
