# Gaia 5258142235029970816 · 17 December 2026 UTC

Question | Can a sixfold alias explain the published clocks?

Evidence | [Gaia fit rows](../wide/checks/sb1details.csv) give an SB1 period of 9.4773242 ± 0.0018631 days and an eclipse model of 1.6068906 days. The ratio is 5.89793. Six eclipse cycles exceed one velocity cycle by 3 hours 56 minutes. Exact 6:1 would require a clock of 1.5795540 days, 39.36 minutes shorter than the eclipse fit.

Check | The mismatch exceeds 87 times the velocity period's quoted error alone. **The eclipse period error is blank**, so this is not a joint significance. Neither the frequency difference (0.5168/day) nor sum (0.7278/day) matches a simple one-day alias. Halving or doubling the eclipse period gives the same fractional mismatch with 12 or 3 cycles. The two eclipse predictions drift by a full cycle every 92.85 days. Run `python -m unittest discover -s discovery -p test_light.py`.

Decision | Reject an exact sixfold interpretation of the printed values. A bad fit, sampling alias, nearby variable or genuine second clock remains possible. Only 16/25 velocity observations were marked good. The cached text searches found no independent target clock by exact Gaia ID in the Zenodo extracts or harmonics screen. The TESS event tables alone lack a verified TIC identification for this target.

Next | Cross-match by position at RA 153.970296°, Dec −58.955841°. Seek public TESS pixels and Gaia epoch photometry. Compare 1.606891 and 1.579554 days, their half/double alternatives and 9.477324 days on separate seasons. About 46.4 days separates the predictions by half a cycle. Check odd/even depths, difference-image location and the velocity sampling window before claiming multiplicity.
