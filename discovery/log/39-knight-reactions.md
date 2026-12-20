Question | Can clean collisions in the fixed rule create a different ship, restore reusable logic and feed a second layer of gates?

Evidence | [Packet](../KNIGHT-LAB.md) and [offline lab](../Knight-Lab.html). One of 1,347 two-Knight encounter classes yields a clean axial ship moving two columns in five ticks. It has exactly one six-cell trigger among 149,357 relevant shapes. Stationary blocks turn the collision into AND. A supplied clock pulse adds NAND. Three gates compute (AB) OR (CD) on arbitrary finite input trains with a 192-tick interval. The 16-word stream gives 0001000100011111, restoring every block with no extra cells.

Check | Extract [the archived copy](../Julian-Knight-Lab.zip) into a new directory and run `python replay_lab.py --full`. It passed, including all 73 checksums. The shorter 85-tick connection fails a 100-tick approach despite passing a shorter launch. The adopted 117-tick link clears all phases, checked by exact integer separation and a direct 3,075-tick replay. A separate browser check compared all 5,432 frames across 34 files with a second simulator. All 22 project tests pass.

Decision | Verified a particular two-stage circuit. Clocks and all input copies are supplied at the start. This does not establish universal computation, autonomous signal production or priority.

Next | Seek a reusable pulse splitter or a controlled two-output interaction. Require both presence and absence cases to reset all catalysts and check unused signals. Preserve the clean collision result if a proposed amplifier fails.
