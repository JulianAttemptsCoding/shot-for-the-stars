# New spaceships in range-2 cellular automata (checked 25 Dec 2026)

26 moving patterns ("spaceships") in range-2 outer-totalistic rules. 10 have a speed that the public 5S collection (Smallest Spaceships
Supporting Specific Speeds) did not contain, 16 are smaller than the ship listed there. The copy compared is from 25 Dec 2026, 01:01 UT.

| Name | Speed | Cells | Rule |
|---|---|---|---|
| Julian's Rook | (3,0)c/4 | 8 | R2,C2,S3,7,B6,12-14 |
| Julian's Bishop | (2,2)c/5 | 3 (listed: 7) | R2,C2,S13,B3 |
| Julian's Chariot | (7,0)c/8 | 8 | R2,C2,S1,7,B4,7,10 |

The other 23 have no name yet. `named_ships.png` shows the three.

**Check:** `r2search.cpp` found them. `verify.py`, a second simulator that shares no code with it, reproduces speed, period and cell count of all
26. The same program reproduces 120 of 120 ships of the collection. All 31 raw finds stop working when a needed birth number is removed.

**Limits:** "new" means not in the 5S collection for these rules. I could not search the ConwayLife forum (it refuses automated requests),
so a ship could have been posted there without entering the collection. A larger ship at a multiple of the same speed is sometimes known; see
the column `velocity_in_5s_at_any_period`. These are separate from Julian's Knight, which lives on the main branch.

| File | Content |
|---|---|
| `finds.csv` | all 26 with rule ranges |
| `lines_5s.txt` | the same in the format of the 5S collection |
| `julian_ships.zip`, `julians_bishop.rle` | patterns that open in Golly |
| `raw/` | output of the search |

## How to post them
1. Make an account on https://conwaylife.com/forums/ and search the 5S thread for the three speeds above.
2. Check the forum's rules on AI help first. I found none, but could not open the forum pages.
3. Post `lines_5s.txt` in the thread "Smallest Spaceships Supporting Specific Speeds (5s) Project" with the three names, and say that the
   search program was written with an AI assistant. The finder picks the name.
