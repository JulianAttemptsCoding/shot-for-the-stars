Question | Does a public three-cell record predate the six-tick path?

Evidence | [Lepa](https://conwaylife.com/wiki/User%3AUltimium/LeapWiki/Lepa) already travels (2,1)c/8. The [GlidINT snapshot](14-knight-precedent.md) has zero three-cell patterns in the supplied starting RLE column of 22,604 rows. This source lacks coverage for the precursor question. It cannot support a priority claim. No exact MAP hit surfaced in the limited web search.

Check | Parse the next-to-last colon field with glidint_review/verify.py cells. Convert complex positions to (real,imag) integer pairs, use knight_three/verify.py shape and compare tick6.rle. A rotated o2$o2$2bo! passes. Exactly one pattern has the ordinary Life glider geometry. No other phases were counted in this check.

Decision | Retry using a collection that indexes initial seeds. Speed precedent established, seed geometry, path and conditional theorem priority open.

Next | Look for an actual three-cell enumeration or forum seed search with a positive control. Do not rescan GlidINT starting columns.
