Question | Did the four clean six-bit examples recover after an earlier error?

Evidence | No deviation at any update through ticks 6440, 6444, 6448 and 6464 respectively for spacings 897, 898, 899 and 903. The nonempty expected pulse remained exact for 16 additional ticks.

Check | python discovery/log/50-replay.py compares five separated, independently simulated words with their joint evolution and the tile readout. All 22 project tests passed.

Decision | No recovery in these four cases. The five-hour reserve was reached before the nearby scan. Save this as partial work.

Next | Skip these four completed cases. Use batch_readout.measure to screen gaps 895–905 at digit indices 4 and 6 with A present. For any clean separated candidates call check(gap,i) from the replay script and test for intervening differences.
