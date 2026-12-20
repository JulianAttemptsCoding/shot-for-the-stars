Question | Can a reviewer reproduce the TIC 454543162 historical and radial-velocity checks offline and see evidence against the original explanation?

Evidence | [Review ZIP](../TIC454543162-review.zip), [guide](../timing/review/README.md) and [figure](../timing/review/eclipse-test.png). Input boundary is the downloaded ASAS records, individual Gaia radial velocities, extracted TESS primary timings and eclipse profile plus the derived Gaia photometric offsets. The packet omits the raw spacecraft image cubes and Gaia photometric reduction. A local version date and checksums do not establish priority.

Check | Assemble with `python discovery/timing/assemble.py` after generating the previous runs and figure. The archived reduction uses a tabulated profile derived from the original TESS sectors and the same timing equations. Extract into an empty directory and run `python replay.py`. This verified hashes, reprocessed ASAS, rebuilt the clocks and competing fits, checked velocity models, regenerated the figure and matched stored results. The 459,392-byte archive has SHA-256 d5ad2004adec74976f0185e1dfbfb9d7079f011eda38cda57cd873b4d213cca1. All 21 project tests passed.

Decision | The historical eclipse test is reproducible from the enclosed data. A period jump remains a competitor, and including the predicted velocity worsens the 6.1-year model. No hidden star or external credit is claimed.

Next | Verify institutional acknowledgements, redistribution, authorship, journal policy and priority before any external use. No publication or contact authorized. Future observations need enough phase coverage of the short binary to test a slower velocity variation.
