# Discovery checkpoint · 16 December 2026

Julian wants a real, independently verifiable discovery with a recognized route to his name or initials. Other fields are welcome. Check credit rules and prior records early. No external contact, publishing, submitting or pushing without authorization.

## Current result

Use [the revised draft](review_draft.docx) and [the six-row audit](audit.csv). The older JDSO manuscript, preview and six-pair cover letter are superseded. No pair has secured priority, binding confirmation, a name or an assigned code.

* **07351−1212 in Puppis** is strongest. Both stars are known. The possible discovery is a third member of TYC 5405-1190-1. The 2MASS, Pan-STARRS, Gaia and 5 kpc checks are recorded in [triples](../triples/README.md). The faint companion lacks a Gaia radial velocity. No checked Gaia pairing table linked this exact pair.
* **05178+5402** is a second lead. Use the inner binary's systemic velocity of 24.85 ± 2.89 km/s, not the single-star radial velocity. The outer star has 24.16 ± 2.38 km/s. Their difference has an uncertainty of 3.75 km/s, much greater than the indicative escape speed. The parallax discrepancy is 2.05 combined standard errors.
* **03359−4003 and 14322−6429** already have Gaia DR4 ResolvedPairLinear solutions. **17159−4619** is explicitly linked in nss_multiplicity. A processing link need not be a discovery of a physical association. Exclude these from a first-pairing claim. **18151−2950** has nominal relative speed 2.91 km/s versus estimated escape speed 0.88 km/s, with radial uncertainty 1.39 km/s. This is tension, not a definitive rejection.

## Next high-value tests

1. Check recent multiplicity catalogs and supplements for 05178+5402 by both identifiers, sky coordinates, aliases and neighbors. Look for existing primary or secondary designations. An unrestricted VizieR search timed out or failed. Use targeted queries with positive controls. Check whether additional independent spectra exist for both finalists.
2. Test false matches across the full 1,198-target selection using offset or shuffled controls with preserved local density and the same cuts. Local counts alone cannot establish search-wide confidence. Revisit attempted physical exclusions with Gaia SB1 mass bounds, projection, systemic-velocity uncertainties and systematics.
3. If no further archival check changes the conclusion, prepare a concise final verification packet and describe the needed human review. The [WDS FAQ](https://www.astro.gsu.edu/wds/faq.html) explains how published discoveries receive codes. JUL has no match in the checked files. Only the catalog can confirm availability and eligibility. Consider other nameable discoveries if that route stalls, and verify naming rules before any large search.

## Efficient handoff

Check current usage before starting. Prefer one unresolved test per run, reuse cached data, and defer expensive research when either usage window reaches 90%. Respect concurrent Claude edits. Save evidence and update this file. Avoid repeat downloads of the 5 kpc catalog. Check git status before editing. These are operating recommendations, not enforced quota limits.

Run python verify.py and python audit.py from doubles. The original verifier tests the six-row calculations. The additional audit uses exact unordered ID pairs in the cached [ESA Gaia archive](https://gea.esac.esa.int/archive/) responses. Use python audit.py --refresh only to retrieve new data. The resolved and supplementary tables are searched with all twelve source IDs. The 4 arcsec multiplicity processing radius limits the meaning of non-detections. Run draft.py with python-docx to generate the review copy. The [JDSO submission rules](https://doublestarsjournal.org/index.php/jdso/about/submissions) require their template and referee review. This draft needs author verification and journal formatting.
