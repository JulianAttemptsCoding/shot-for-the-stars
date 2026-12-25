# Circle packings better than the listed records

Each packing puts N equal circles into a unit container; a larger radius is better. `records.csv` lists those with a larger radius than
[Packomania](https://www.packomania.com/) showed when its tables were read (25 Dec 2026, 00:43 PST): **243 packings**, N = 53-120. `pck/` has the coordinates.
The listed values beaten here are almost all by the site's keeper (242 of 243). The search stopped early for lack of memory; more
time would probably improve more entries.

**Checks:** 50-digit arithmetic (`check50.py`), a separate exact check that shares no code with it (`lead_check.py`), and a control: the
program found 29 of 30 known records with N = 20-56 again and beat the last one.
**Open:** the site's list of pending requests shows entries by others for the same containers, among them one of 20 December with 72
candidates. Their files are not public, so some of these may already be beaten or found.
**How to send them:** `HOWTO.md`. Deadline 31 December 2026, German time.
