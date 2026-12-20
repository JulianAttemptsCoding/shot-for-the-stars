Question | Is TIC 454543162 an already measured eclipse-timing variation in the Esmer et al. survey? A positional match within 84 arcseconds (four TESS pixels), even under another ID, would trigger a check of the original timing series.

Evidence | The [152-system ETV study](https://arxiv.org/abs/2503.20900) gives no such match. The nearest row of [table A2](https://vizier.cfa.harvard.edu/viz-bin/VizieR-3?-source=J%2FAJ%2F170%2F322%2Ftablea2) is TIC 303427297, 14.77444 degrees away. None of 159 TIC entries within 84 arcseconds is among the 152 unique IDs.

Check | Exact VizieR request URLs are in the headers of [the timing sample](../timing/esmer2025.tsv) and [the TIC cone](../timing/tic454_cone.tsv). Ignore # lines, units and dashes, trim fields as strings and compare TIC sets. Compute astropy.coordinates.SkyCoord.separation in degrees from 171.9493514, −72.1907623 using the final two columns. The cone recovers TIC 454543162, TYC 9233-00479-1 and Gaia 5228121577547916800 together at 0.216 arcsec. The published brown dwarf candidate TIC 350297040 is in A2 with period 10.8739196 days. An 84 arcsec search centered at 96.51599, −59.01617 recovers exactly the control TIC 260502102.

Decision | This excludes overlap with the published 152 systems only. Gaia already identified a spectroscopic binary. The measured drift is a separate possible contribution. This check cannot establish novelty or a third body.

Next | Prioritize an independent timing baseline and direct sector footprint check before another catalog search. Preserve the frozen model comparison.
