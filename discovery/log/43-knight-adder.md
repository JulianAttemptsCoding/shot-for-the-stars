Question | Can Julian’s unmodified J rule add two arbitrary finite unsigned integers with real inter-stage carries and no further input after launch?

Evidence | [Construction and proof](../knight_adder/README.md). Each digit uses six supplied clock Knights and up to two data Knights. The outgoing carry exactly matches the next input after 471 ticks and offset (142,−24). Read n bits plus overflow at file tick 497 + 471(n−1). No stationary walls, cells edited during the run or extra data copies are needed. Single-bit full addition also supports finite input streams at spacing 480.

Check | In discovery/knight_adder run half.py, full.py, width.py and arithmetic.py. Both the classification by past/current/future and the slower all-ray certificate in chain.py passed. Verified 15 + 1 through four carry stages with an independent decoder, and 37 + 86 = 123 in 3,323 ticks. Changing a clock phase breaks the expected output. A first intermediate assertion omitted a still-flying final clock at local tick 457. Including it recovered exact equality with the computed lattice before final read. All 8 input combinations and the 3,857-tick stream pass.

Decision | Verified a finite family of adders of arbitrary width in this rule, with externally supplied clock pulses. No claim of priority or general universality.

Next | Deliver an interactive independent calculator with actual decoded output, verify against all small operands, and seek an external precedent for this exact rule and pulse-only layout before any priority claim.
