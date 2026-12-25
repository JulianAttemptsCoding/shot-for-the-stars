# tables: improving public record tables that credit contributors by name

Question: is there a public table of combinatorial records, maintained in 2026 and crediting contributors
by name, where one laptop (6 cores, RTX 2060, shared with other agents) can improve several entries in a
few hours, so that Julian is credited?

Status (24 Dec 2026): step 1 (scouting) done. Step 2 (search) in progress on the mixed binary/ternary
code table.

## Step 1: scouting (checked 24 Dec 2026)

Ranking by my estimate of the chance that this laptop improves several entries in a few hours.
"Worked" = how hard people have already pushed on the entries.

| # | Table | Maintained? | Credit | How to submit | AI rules | Worked | Chance |
|---|---|---|---|---|---|---|---|
| 1 | Brouwer, mixed binary/ternary codes N(m,n,d) [23codes.html](https://aeb.win.tue.nl/codes/23codes.html) | yes, page changed 2026-12-16 | name in the text, "due to X (email, date)" | email aeb@cwi.nl | none stated; the same maintainer openly credits AI-assisted codes on the constant-weight page ("with Claude (Anthropic)", "constructed autonomously by his AI agent") | 1998 paper, a Spanish football-pool forum 2010-2013, then in Oct-Dec 2026 Oscar Sanchez (about 40 entries), Warren Smith (3), Ben Meadows (1). 227 of the truly mixed cells are still open (lower < upper) | medium: the best of these |
| 2 | Brouwer, constant-weight codes A(n,d,w) [Andw.html](https://aeb.win.tue.nl/codes/Andw.html) | yes, 2026-12-21 | label in the cell plus a names list with email dates | email aeb@cwi.nl | AI-assisted work credited openly | very heavily worked since July 2026: about 70 labelled contributors, some with hundreds of codes; tabu search (arXiv:2608.13906), automated strategy search (arXiv:2603.00174), prescribed automorphisms (arXiv:2610.24025) | low to medium |
| 3 | Brouwer, unrestricted q-ary codes A_q(n,d), q = 2..5 ([binary](https://aeb.win.tue.nl/codes/binary-1.html), [ternary](https://aeb.win.tue.nl/codes/ternary-1.html), [quaternary](https://aeb.win.tue.nl/codes/quaternary-1.html), [5-ary](https://aeb.win.tue.nl/codes/5ary-1.html)) | yes, Nov-Dec 2026 | name in the text | email | as above | few open cells; Laaksonen-Östergård 2016-2019 (groups + clique search), and in Oct-Dec 2026 at least ten people (Sanchez, Meadows, Erdmann, Pearse, Dilker, Chen, Gupta, Pajak, Piñeiro Feick, Ota et al.) | low |
| 4 | Gordon, [AI Results](https://dmgordon.org/AI_Results/) (coverings, difference sets, circulant weighing matrices) | yes, 23 entries from 23 Nov to 22 Dec 2026, 5 of them on 20-22 Dec | name, date, link | email with a GitHub or paper link | made for AI-assisted results | crowded. A covering bound only counts if it beats the live table at coveringrepository.com, which took about 100 improvements on 24-25 Dec alone (automated tools, dynamic-programming constructions). Difference-set and weighing-matrix cases are being settled by several groups | low |
| 5 | Acerbi, [Covering Repository](https://coveringrepository.com) (successor of La Jolla) | yes, very active | name per covering, "Top contributors" | only through a paid "Validator" subscription (terms, section 5) | none stated; robots.txt blocks AI crawlers and the terms forbid mirroring | about 100 improvements per day in late Dec 2026 | low, and it costs money |
| 6 | Dobbelaere, [sorting networks](https://bertdobbelaere.github.io/sorting_networks.html) | yes, 2026-12-24 | name in the history list | email | AI-assisted networks listed (OpenEvolve) | 19 and 29 inputs improved in Dec 2026; SorterHunter-class searches | low |
| 7 | Comellas, [degree-diameter graphs](https://web.mat.upc.edu/francesc.comellas/delta-d/desc_g/desc_g5.html) | yes, 2026-12-09 | "Obtained by / Communicated by" with name; AI tools named | email | AI-assisted entries accepted | many AI-assisted Cayley-graph entries in Dec 2026. The Combinatorics Wiki copy was unreachable (TLS certificate error) | low to medium |
| 8 | Grassl, [codetables.de](https://codetables.de) | email address given; newest dated news 2024-05-24 | per-code construction notes | email | none stated | linear codes, worked on for decades | low |
| 9 | Covering arrays (Colbourn tables) | discontinued in 2025 ([BHT report 2026-001](https://www1.bht-berlin.de/FB_II/reports/Report-2026-001.pdf)); successor tables by Wagner and Simos (per [arXiv:2612.15106](https://arxiv.org/abs/2612.15106)) | unclear | no public route found | unknown | many entries from recursive constructions | unknown |
| 10 | Radziszowski, [Small Ramsey Numbers](https://www.cs.rit.edu/~spr/ElJC/eline.html) | revision 18, Jan 2026 | only by citing a published paper | paper | none stated | lower bounds pushed by large searches | low |
| - | [La Jolla Covering Repository](https://dmgordon.org/covering-designs/) | frozen 1 March 2026, servers shut Aug 2026 | - | closed | - | - | closed |
| - | Kéri, [covering codes](http://old.sztaki.hu/~keri/codes/index.htm) | last update 2011-11-21 | - | - | - | - | closed |
| - | Agrell, [code bounds](https://codes.se/bounds/) | "not updated any longer" (2020 note) | - | - | - | - | closed |
| - | [Game of Sloanes](https://github.com/gnikylime/GameofSloanes) (line packings) | last updated 2026-04-21, pull requests | creator code | PR | ChatGPT packings labelled "oai" | - | skipped: packings belong to another agent |
| - | OEIS | - | - | - | forbids AI-assisted submissions | - | excluded |

Why the mixed table is first: it is maintained, the maintainer accepts AI-assisted codes, and most of its
lower bounds still come from 1998 or from a 2010-2013 forum. One person (Oscar Sanchez) swept it in
Oct 2026, so the easy entries may be gone. Its codes are small, so a search with prescribed automorphism
groups and clique (independent set) search runs in seconds to minutes per entry.

Not used: the Covering Repository costs money to submit to and its robots.txt asks AI tools to stay away;
I fetched only a few of its public pages, once.

Saved copies of the pages: `SCRATCH/tables/web/` (not committed).
Parsers: `parse_mixed.py` (mixed table to CSV), `parse_andw.py` (constant-weight table to CSV).

## Step 2: search (in progress)

Method (planned): points of F2^m x F3^n; choose a group G of isometries (translations, coordinate
permutations within each block, sign changes of ternary coordinates); compute orbits; keep orbits whose
internal minimum distance is at least d; build the conflict graph between orbits; find a maximum-weight
independent set with iterated local search (weights = orbit sizes). C++ inner loop.

## Step 3: controls

To do: reproduce known entries (for example N(5,5,5) = 33, N(6,5,5) = 66, N(8,5,5) >= 192,
A_3(6,3) = 38) before trusting any new value; independent checker that reads only the output file.
