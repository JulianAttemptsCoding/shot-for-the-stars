Question | Does a physical light-time model of TIC 454543162 gain support over a free timing cycle or a sudden change after the orbital and velocity parameters are fitted together?

Evidence | [Full joint results](../timing/joint/README.md). Fits at 3,386 days with the required velocity and 2,203 days without it have nearly identical scores (65.73 and 65.46). Repeating the search with no outer velocity simulated, 3,663 of 16,384 trials favor the linked fit at least as much as the observations. The fixed 2,227-day explanation is weakened. A jump fits worse (76.31).

Check | Run `python discovery/timing/joint/verify.py` then `python discovery/timing/joint/windows.py`. Direct gradients, velocity sign, Kepler fit and conditional simulation checks pass. I separately recalculated the 54 reference forecasts and scanned near-tied periods and break dates. Under a four-score tolerance 461 fits yield overlapping jump and cyclic prediction envelopes throughout 2027. On 30 August they overlap by 4.20 minutes, reversing an impression of clean separation from the preferred examples.

Decision | Verified timing change. The data leave the physical cause open. Conditional simulations are not probabilities of a companion. One eclipse can challenge an individual prediction but is unlikely to decide between model families.

Next | Preserve projections before new data. Use an independent spectroscopic baseline and multiple timed primary eclipses with an explicit error model. No contact or observation request.
