Question | Can one optional Knight control an arbitrary number of clean outputs using only initially supplied Knights?

Evidence | [Construction](../knight_fanout/README.md). Two clock Knights coalesce to zero in the absence of a data Knight. With the data present the original and one additional Knight escape. The 27-cell on case is minimum among clean copiers starting only from complete separated Knights. Repeating clock pairs at shifts (8,4) every 32 ticks gives k+1 output Knights for k sites. Any finite input stream works with spacing 64(k+1).

Check | Run `python discovery/knight_fanout/copygate.py` and `python discovery/knight_fanout/check.py`. Integer projection inequalities cover all k and both inputs. The separate dense decoder checked all frames, including the 16-output and five-bit examples. With three sites spaced by 24 ticks, both test inputs failed.

Decision | A conditional minimum and explicit construction for the original rule. Clock pulses are provided for every bit and site. Duplication in other rules is known. This is no proof of an autonomous source or universal computation.

Next | Check whether pulse collisions can carry out arithmetic without extra data copies. Test direct full-pattern replay and all contact phases.
