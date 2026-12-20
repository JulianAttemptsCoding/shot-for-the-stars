Question | Does the extended Julian Knight recovery packet reproduce independently from a clean directory?

Evidence | [Recovery packet](../Julian-Knight-Recovery.zip) contains 166 research files and a checksum manifest. The original archive is preserved. The included knight_adder/RECOVERY.md describes the one-bit scope and the four commands for the extension. No priority claim is made.

Check | All 115 internal Markdown links resolve. After extraction to a fresh temporary directory, replay_lab.py --full and the separate commands verify_recovery.py, one_bit_period.py, stream_control.py and recovery.py passed. All archived CSV and RLE outputs matched after normalizing line endings. Archive SHA-256 a6113b4484ef21aeb138030f868f8861fe1dd906c0296a357bd61410acad5ca9.

Decision | Verified the local extension and its reproducibility. No submission or naming request made.

Next | Complete the full velocity control experiment and retain negative as well as positive evidence.
