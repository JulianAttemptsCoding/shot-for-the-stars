# CD-77 721 catalog checks, 2026-12-17

Question | Does a young-star catalog covering Galactic latitude −17.8° identify a shared association, or is the proposed wide pair already listed at either end?

Evidence | Reproduce with `python discovery/wide/association.py`. The four cached `discovery/wide/checks/cd77_*.tsv` responses contain public Harvard VizieR query URLs and dates. The [SPYGLASS IV survey](https://www.rkerrastro.com/spyglass-program) covers nearby young populations out to 1 kpc, including the latitude and approximate 223 pc distance of this field. Neither 60″ cone returned any rows in [SPYGLASS IV table 1](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJ/954/134/table1), [El-Badry et al.](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/MNRAS/506/2269/catalog), or [WDS](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=B/wds/wds). The inner cone includes the close candidate 4.51″ away. The other cone centers on Gaia 5779383451783347328, 228.7″ from the inner system.

Check | Confirmed returned centers and radii. The identical query recovered Orion Gaia 3211811457739333248 in SCYA 115 with Found=1 and recovered STF 1861 in both binary catalogs (one El-Badry row and two WDS rows). Removing the last table or appending a server error to each cached response caused the parser to reject it.

Decision | No catalog evidence here for a shared young association or prior listing in these binary tables. This resolves the earlier endpoint uncertainty in run 3. Selection effects can omit real members and known multiples. An older moving group or unbound pair remains possible. Neither novelty nor a bound fourth star is established.

Next | Look for published multi-epoch radial velocities for the outer source and compare with the inner binary's systemic velocity accounting for its orbital fit. A significant discrepancy above the conservative escape speed at projected separation could rule out binding. A match alone cannot establish it.
