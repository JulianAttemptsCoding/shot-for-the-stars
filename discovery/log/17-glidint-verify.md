Question | Do the six minimum-population discrepancies and two failed rule endpoints survive replacing both the Hensel decoder and simulation code, or do they reflect a shared implementation error?

Evidence | [Independent review packet](../glidint_review/README.md). A conditional GET of the public GlidINT file returned 304. I found no indexed erratum for these IDs in the searches performed. Access to the complete forum history was limited, so this cannot establish priority.

Check | From the repository root run `python discovery/glidint_consistency.py`, then `python discovery/glidint_review/verify.py --cache search/groups --download` and `python discovery/glidint_review/intervals.py search/groups`. The full scan compares each orbit's true phase minimum to the stored value, even if its first population agrees. It flagged 29 of 22,604 entries. The separate pure Python checker uses lifelib's independently published square lookup, tests controls and verifies all 29 flagged trajectories. The six discrepancies and two endpoint failures survive. The other 23 have valid, narrower intervals.

Decision | A concrete, reproducible catalog correction is ready for outside review. This is independent software validation, not independent human verification. These results do not claim discovery of the original ships. No contact or submission occurred.

Next | Start a human review with 7622, a small totalistic example needing no Hensel notation. Check the maintainer's intended minimum-population convention and any intervening updates before requesting attribution for a correction. Obtain Julian's authorization before external communication.
