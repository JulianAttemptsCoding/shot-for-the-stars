# Puppis prior search, 17 December 2026 UTC

Question | Is the Puppis pair listed in either of the Gaia DR3 astrometric-binary wide-pair tables in [Zenodo 12791391](https://zenodo.org/records/12791391)?

Evidence | Run `python discovery/wide/prior.py`. The script verifies the published file digests and checks both orders of the IDs and J2016.0 positions within two arcseconds for each component. [Results](../wide/puppis_prior.csv) include both positive controls. Neither component was found. The nearest listed components are 2,090 and 2,777 arcsec away.

Check | Reversing the first pair of each table recovers one pair by coordinates and ID. The 6,998 and 7,820 rows overlap by 27 pairs, giving the published 14,791 unique pairs.

Decision | No prior pairing here. Limited relevance because the tables select an astrometric acceleration or orbital solution in DR3. The known spectroscopic orbit need not qualify. Priority remains unresolved.

Next | Favor a survey without the astrometric-orbit restriction. Do not requery these files without a new release.
