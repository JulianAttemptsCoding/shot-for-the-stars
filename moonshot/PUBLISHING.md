# How Julian can publish and get credit (checked 21 Dec 2026, updated 25 Dec 2026)

Each route needs Julian's own account and a final human check. Nothing here has been submitted.

## 1. TESS community planet candidate (CTOI) — main route
* **What:** upload a planet candidate to [ExoFOP-TESS](https://exofop.ipac.caltech.edu/tess/). It becomes a CTOI named `TIC.01`. The TESS TOI team reviews it and may promote it to a numbered TOI ([TESS: what are TOI releases](https://tess.mit.edu/?p=1262)).
* **Credit:** under the [TFOP WG publication policy](https://tess.mit.edu/wp-content/uploads/TFOPWG_PublicationPolicyv17.pdf), whoever first submits a CTOI should be invited to co-author any paper on that object. The CTOI table also lists the submitting user.
* **Precedent:** of the 1,252 CTOIs last modified in 2026, 1,173 came from the RAVEN pipeline account. The other 79 came from 18 other user accounts, some of them individual searchers (`moonshot/gaia_transits/data/ctoi.txt`).
* **Needed:** an ExoFOP login, plus per candidate: TIC, period, epoch (BJD), depth (ppm), duration, the evidence, and a note. The candidate must not already be a TOI or CTOI.
* **Disclosure:** state in the notes that the search was AI-assisted.

## 1b. Research Notes of the AAS (RNAAS): closed to papers 1 and 2
- **Rule since 29 October 2026** ([editorial, Lintott & Vishniac, RNAAS 10, 309](https://doi.org/10.3847/2515-5172/aeba86)):
  no more notes that use open data and standard tools to find transits in TESS or Kepler data and present a single
  candidate or a small number of candidates, including eclipsing binaries. The editors say this matches how they already
  treat AI-assisted notes on a star or a few stars in Gaia data.
- **Exception, at the board's discretion:** candidates from a systematic search, normally one documented in a
  peer-reviewed paper, with more validation than a check for confusion.
- **Correction:** the 21 December version of this page recommended RNAAS. It missed this editorial.
- **Papers 1 and 2:** send to a refereed journal. First choice is [CAOSP](https://www.astro.sk/caosp/caosp.php): free for authors,
  refereed, eclipsing binaries are a normal topic, no arXiv paper needed. Other options, fees and AI rules are in
  `kepler1541/qa/novelty_journals.md`. CAOSP has its own LaTeX style; the PDFs here use the AAS style.
- **Paper 3** is a test of a whole sample and not of single candidates. The editorial does not clearly cover it. Ask the RNAAS
  editors first, or send it to CAOSP too.
- **ExoFOP notes** (separate from any paper): `toi_orbits/exofop_notes.csv` and `toi_orbits/exofop_notes_epoch.csv`.

## 2. Dan Gordon's AI Results page (combinatorics)
* [dmgordon.org/AI_Results](https://dmgordon.org/AI_Results/) lists new AI-assisted results on circulant weighing matrices, difference sets and covering designs, credited by name. To be listed, email the result with a GitHub or paper link.
* Crowded in December 2026. GSI, kzwrx and FRONTIER have released results for most of the open table cases, so new entries need genuinely new arguments.

## 3. AAVSO VSX (variable stars): probably closed until 2027
* Reported by one of the agents on 24 December from the AAVSO blog, **not confirmed**: my own requests for those pages
  were refused (error 403). New VSX accounts stopped on 14 December 2026, and new submissions pause from about
  14 January 2027 until VSX 2.0. Please open https://aavso.org/blog/preparing-for-vsx-2-0/ in a browser to check.
* If you already have a VSX account, tell me: that changes the plan.
* Gaia DR4 publishes variability classes for about 315 million sources, so few stars still count as new.

## Not usable
* **OEIS** [forbids AI-generated submissions](https://oeis.org/wiki/Use_of_AI_for_OEIS_Submissions_is_Forbidden).
* **La Jolla covering designs** froze on 1 March 2026.
* **RNAAS** for one or a few TESS, Kepler or Gaia stars (section 1b).

## Citable record
* A public GitHub repository with a `CITATION.cff`, optionally archived on Zenodo for a DOI. Keep AI disclosure and exact data provenance.

## Circle packing records (moonshot/packings)
- Free, by e-mail to the keeper of [Packomania](https://www.packomania.com/). Finders are credited by name. Steps in `packings/HOWTO.md`.
- **Must arrive by 31 December 2026** (German time). The site ignores everything sent in January.

## Moving patterns (moonshot/ca_ships)
- Post in the ConwayLife forum thread on the 5S project. Steps in `ca_ships/README.md`.

## After paper 1 is published
- Ask the NASA Exoplanet Archive helpdesk to add the reference to Kepler-1541 b.

## New species: naming archaea under the SeqCode (moonshot/new_species)
- **What can be named:** prokaryotes described from a genome sequence alone (no culture) under the SeqCode. Names count
  once they are effectively published in a peer-reviewed journal and registered at registry.seqco.de, which is free.
  Priority dates from registration, once the DOI is entered.
- **Ready:** draft protologues for *Nitrosopumilus cotylorhizae* and *N. medusicola*, two new species from Sanger ASG genomes
  from the jellyfish *Cotylorhiza tuberculata* (`new_species/PROTOLOGUE.md`). 33 more unnamed species are listed with
  their checks.
- **Julian's steps:**
  1. Courtesy email to contact@darwintreeoflife.org about the planned description, offering co-authorship.
  2. Ask a microbiologist or SeqCode curator to check the Latin names and the protologue.
  3. Submit a short description paper; check each journal's fees and SeqCode stance.
  4. Register the names and type genomes, then enter the DOI.
- **Don'ts:**
  - Do not name a species after yourself.
  - Do not name cultured isolates, which belong to the labs that grew them.
  - Do not claim the organisms are symbionts without evidence; the draft says "recovered from".
- **Disclosure:** journals and SeqCode curators may require stating that AI tools were used.

## Third lead: dark companions in Gaia DR4 SB1 orbits (moonshot/hidden_wd)
- This is a candidate list only. Gaia DPAC already publishes the masses (`nss_masses`); the open contribution is
  identifying and testing them.
- Not ready to publish until SIMBAD and literature checks are done (CDS was down) and the TESS photometry is clean.

## LaTeX files
Each paper has `note.tex` and `note.pdf` next to `NOTE.md`, made by `tools/md2aastex.py` and compiled with tectonic and
`tools/aastex701.cls`. Surname, affiliation and e-mail are placeholders. `python tools/build_final.py` rebuilds the `FINAL/` folder.
