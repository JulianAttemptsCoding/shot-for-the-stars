# Discovery checkpoint Â· 16 December 2026

Julian wants a real, independently verifiable discovery with a recognized route to his name or initials. Other fields are welcome. Check credit rules and prior records early. No external contact, publishing, submitting or pushing without authorization.

## Current result

Use [the revised draft](review_draft.docx) and [the six-row audit](audit.csv). The older JDSO manuscript, preview and six-pair cover letter are superseded. No pair has secured priority, binding confirmation, a name or an assigned code.

* **07351âˆ’1212 in Puppis** is strongest. Both stars are known. The possible discovery is a third member of TYC 5405-1190-1. The 2MASS, Pan-STARRS, Gaia and 5 kpc checks are recorded in [triples](../triples/README.md). The faint companion lacks a Gaia radial velocity. No checked Gaia pairing table linked this exact pair.
* **05178+5402** is a second lead. Use the inner binary's systemic velocity of 24.85 Â± 2.89 km/s, not the single-star radial velocity. The outer star has 24.16 Â± 2.38 km/s. Their difference has an uncertainty of 3.75 km/s, much greater than the indicative escape speed. The parallax discrepancy is 2.05 combined standard errors.
* **03359âˆ’4003 and 14322âˆ’6429** already have Gaia DR4 ResolvedPairLinear solutions. **17159âˆ’4619** is explicitly linked in nss_multiplicity. A processing link need not be a discovery of a physical association. Exclude these from a first-pairing claim. **18151âˆ’2950** has nominal relative speed 2.91 km/s versus estimated escape speed 0.88 km/s, with radial uncertainty 1.39 km/s. This is tension, not a definitive rejection.

## Completed follow-up

* Both candidates passed an offset-field comparison. Run offsets.py then controls.py. We kept each of the 1,198 primary stars' parallax and motion, shifted the search center by 120 arcseconds at a reproducible random angle and repeated the same 32.4 arcsec cone search. After the inner 0.3 arcsec exclusion we found 4,687 real-field neighbors and 4,516 controls. Of these, 157 versus 35 passed the broad astrometric cuts. Requiring RUWE below 1.6, separation above 0.9 arcsec and projected minimum binding mass below five solar masses left 48 versus zero before WDS exclusions. A post hoc tighter cut (separation below 6 arcsec, motion difference below 0.15 mas/yr and parallax discrepancy below 2.1 combined errors) left seven versus zero, including both finalists. See [matches](offset_matches.csv). One offset per primary is a diagnostic, not a candidate probability or proof of binding. The lack of a bright central source in control fields can also change completeness.
* Both fields had zero SDSS DR17 SpecObj matches within 15 arcsec and zero APOGEE apogeeStar matches in the checked boxes. Both endpoints returned positive controls. See spectra.py and [SDSS SkyServer](https://skyserver.sdss.org/dr17/). Other spectrum services timed out or returned errors. A null result there cannot be inferred. Searches for the two pairs' TIC, UCAC4, Gaia and 2MASS aliases found no specific earlier companion report. No official priority clearance.
* [Julian's Knight](../julian/README.md) is a separate named mathematical construction with two SAT checks, an orbit verifier and a working demonstration. No outside acceptance is claimed.

## Binding sensitivity, 16 December

[54 scenarios](binding.csv) from python binding.py test each pair with three mass assumptions and true separations of one, two and four times the projected value. The edge-on model solves the spectroscopic mass function using the Gaia primary mass, period, eccentricity and velocity amplitude. An inclined model uses 60 degrees. The catalog_low scenario combines the two reported lower mass columns for stress testing only. It is not a joint confidence limit. The outer star estimate stays fixed. The [Gaia mass table documentation](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_masses.html) flags known issues. These scenarios are illustrative and supersede no measured velocities.

For 07351-1212 the edge-on mass model allows at most 1.18 km/s of radial difference at projected separation, falling to 0.57 km/s at four times that distance. There is no companion radial velocity, and even the binary systemic uncertainty alone is 1.47 km/s. For 05178+5402 the nominal relative speed of 0.79 km/s is below the model's 1.23 km/s escape speed at projected separation but above 0.61 km/s at four times that separation. The measured radial uncertainty of 3.75 km/s overwhelms this difference. Both remain candidates. A single new companion velocity alone may not settle either case. Calculations use central tangential speeds and independent formal velocity errors, without assigning probabilities to geometries or modeling additional systematics.

## Next high-value tests

1. Check both fields for independent radial velocities using targeted LAMOST or southern survey releases. Check recent multiplicity supplements by coordinates and both identifier orders. Do not repeat the same SDSS queries or generic text search. Focus on better systemic velocities for the inner binaries as well as outer-star spectra. Model radial velocity systematics if an independent measurement is found.
2. Hensel round-trip and web checks are done. Compare julian/equivalents.txt with a suitable isotropic non-totalistic spaceship corpus if one becomes available. The Catagolue connection timed out. If useful, add machine-verifiable proof certificates for the constrained uniqueness result. Preserve attribution for AI assistance.
3. The [WDS FAQ](https://www.astro.gsu.edu/wds/faq.html) explains how published discoveries receive codes. JUL has no match in the checked files. Only the catalog can confirm availability and eligibility. Avoid submissions without permission.

## Efficient handoff

Check current usage before starting. Prefer one unresolved test per run, reuse cached data, and defer expensive research when either usage window reaches 90%. Respect concurrent Claude edits. Save evidence and update this file. Avoid repeat downloads of the 5 kpc catalog. Check git status before editing. These are operating recommendations, not enforced quota limits.

Run python verify.py and python audit.py from doubles. The original verifier tests the six-row calculations. The additional audit uses exact unordered ID pairs in the cached [ESA Gaia archive](https://gea.esac.esa.int/archive/) responses. Use python audit.py --refresh only to retrieve new data. The resolved and supplementary tables are searched with all twelve source IDs. The 4 arcsec multiplicity processing radius limits the meaning of non-detections. Run draft.py with python-docx to generate the review copy. The [JDSO submission rules](https://doublestarsjournal.org/index.php/jdso/about/submissions) require their template and referee review. This draft needs author verification and journal formatting.
