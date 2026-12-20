Question | Can a changed update later recover its entire independent trajectory?

Evidence | Yes. [Direct examples and interval proof](../knight_adder/RECOVERY.md). One-bit 1+0 then 0+0 changes for 22, 15 and 12 ticks at gaps 80, 81 and 82 before complete recovery. At 83 it fails and at 84 the shared windows are silent. The exact allowed constant periods for this no-carry-input layout under separated launches are 120 and every integer from 168 upward.

Check | Run recovery.py, verify_recovery.py, one_bit_period.py and stream_control.py in discovery/knight_adder. Of 6,344 separated one-bit pairs ten recovered, six with live output. A 17-word sequence confirmed 120 and 168 while 121 missed 83 cells. All 22 unit tests passed. For the original five-word scan, batch_readout.measure for digit indices 4 and 6 at gaps 895–905 found six clean five-bit runs. Running check(d,4) from 50-replay.py for d=895–899 and 903 confirmed none diverged and all remained correct for 16 extra ticks.

Decision | Verified real recovery and an exact one-bit timing result. Wider words have different limits. The new files are outside the previous ZIP. No novelty claim.

Next | Test the northern star pair against its parallax discrepancy, then the fossil comparison. For future arithmetic work test whether recovered bursts can recur indefinitely without interactions with adjacent bursts.
