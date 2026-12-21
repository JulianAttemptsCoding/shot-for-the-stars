# How Julian can publish and get credit (checked 21 Dec 2026)

Each route needs Julian's own account and a final human check. Nothing here has been submitted.

## 1. TESS community planet candidate (CTOI) — main route
* **What:** upload a planet candidate to [ExoFOP-TESS](https://exofop.ipac.caltech.edu/tess/). It becomes a CTOI named `TIC.01`. The TESS TOI team reviews it and may promote it to a numbered TOI ([TESS: what are TOI releases](https://tess.mit.edu/?p=1262)).
* **Credit:** under the [TFOP WG publication policy](https://tess.mit.edu/wp-content/uploads/TFOPWG_PublicationPolicyv17.pdf), whoever first submits a CTOI should be invited to co-author any paper on that object. The CTOI table also lists the submitting user.
* **Precedent:** of the 1,252 CTOIs last modified in 2026, 1,173 came from the RAVEN pipeline account. The other 79 came from 18 other user accounts, some of them individual searchers (`moonshot/gaia_transits/data/ctoi.txt`).
* **Needed:** an ExoFOP login, plus per candidate: TIC, period, epoch (BJD), depth (ppm), duration, the evidence, and a note. The candidate must not already be a TOI or CTOI.
* **Disclosure:** state in the notes that the search was AI-assisted.

## 1b. Research Notes of the AAS (RNAAS): route for the TOI × Gaia result (15 new transiting brown-dwarf candidates)
- **The journal.** It is open access, has no publication charges, and is not peer reviewed; the editors only moderate notes. It is indexed in ADS with a DOI.
- **Format.** At most 1,500 words including the title, headers, captions and references. That includes an abstract of up to 150 words. One figure *or* one table.
- **AI disclosure.** The AAS LLM guidelines require one. AI-generated content must never be presented as original data, and the author must verify all results and references.
- **Sources:** https://journals.aas.org/research-note-preparation-guidelines , https://journals.aas.org/article-charges-and-copyright , https://journals.aas.org/author-llm-guidelines
- **Draft:** [toi_orbits/NOTE.md](toi_orbits/NOTE.md): 1,483 words counting the table, so under the limit even if the table counts. Extra figures are in the repo: `toi_orbits.png`, `bd_rv_phase.png`. Julian must be the author, check every number, add an affiliation (or "independent researcher") and submit through the AAS system.
- **Speed.** Gaia DR4 came out in December 2026, so TFOP teams will run the same cross-match soon.
- **ExoFOP notes ready to paste:** `toi_orbits/exofop_notes.csv` (Gaia orbits) and `toi_orbits/exofop_notes_epoch.csv` (epoch-RV results, 121 TOIs).
- **Optional courtesy.** Several candidates have 11–14 TRES spectra on ExoFOP, so a ground-based team is probably preparing orbits. Julian could email the TFOP SG2 contact before submitting. That avoids a clash and can lead to co-authorship. It is Julian's call.
- **ExoFOP.** A registered user can also upload a per-TOI note or file giving the Gaia mass for each brown-dwarf and EB TOI. That puts the information where TFOP observers look.

## 2. Dan Gordon's AI Results page (combinatorics)
* [dmgordon.org/AI_Results](https://dmgordon.org/AI_Results/) lists new AI-assisted results on circulant weighing matrices, difference sets and covering designs, credited by name. To be listed, email the result with a GitHub or paper link.
* Crowded in December 2026. GSI, kzwrx and FRONTIER have released results for most of the open table cases, so new entries need genuinely new arguments.

## 3. AAVSO VSX (variable stars)
* VSX credits the discoverer of a new variable, at up to 5 submissions a week. It requires period analysis, and the star must be unpublished. Gaia DR4 now publishes variability classifications for about 315 million sources, so few stars still qualify as new.

## Not usable
* **OEIS** [forbids AI-generated submissions](https://oeis.org/wiki/Use_of_AI_for_OEIS_Submissions_is_Forbidden).
* **La Jolla covering designs** froze on 1 March 2026.

## Citable record
* A public GitHub repository with a `CITATION.cff`, optionally archived on Zenodo for a DOI. Keep AI disclosure and exact data provenance.

## Second note: Kepler-1541 (moonshot/kepler1541/NOTE.md)

- Same route: an RNAAS research note (~800 words, one figure). Independent of the TOI brown-dwarf note; the two can be submitted separately.
- The claim corrects the interpretation in Gaia Collaboration 2026 (arXiv:2612.06171, Sect. 6.2): the Kepler dip is the white dwarf occultation, not its transit. Optional courtesy (Julian's call): tell the paper's Sect. 6.2 authors before or when submitting.
- After publication the NASA Exoplanet Archive can be asked to update Kepler-1541 b's status (their helpdesk takes literature-based disposition changes).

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

## Upload-ready LaTeX (22 Dec)

Each research-note draft now has an AASTeX v7 manuscript next to it: `kepler1541/note.tex` (+ `kepler1541.png`),
`toi_orbits/note.tex` and `rv_first/note.tex`, each with a compiled `note.pdf`. They were generated from the NOTE.md files
by `tools/md2aastex.py` and compiled with tectonic and `tools/aastex701.cls` (AASTeX 7.0.1, from CTAN).

To submit one:
1. **Fill in the placeholders** in `note.tex`: your surname, affiliation ("Independent Researcher, City, Country" is
   fine) and e-mail. ORCID is optional: `\author[0000-...]{...}`.
2. **Overleaf:** create a blank project and upload `note.tex`, `aastex701.cls` and, for the white-dwarf note, the
   figure. Compile it.
3. **Submit** at https://aas.msubmit.net (Research Notes; no fee; CC-BY 4.0). The UAT keywords are chosen in the
   submission form.

Journal rules checked against journals.aas.org/research-note-preparation-guidelines:
- **Length:** at most 1,500 words including title, headers, captions and references. Abstracts are at most 150 words:
  141, 145 and 121 here.
- **One figure or one table, not both.**
- **First person:** a single-author note uses "I", not "we" (fixed in `rv_first`; the other two never used "we").
- **Limit:** at most 20 notes per first author in 12 months.

**Watch the brown-dwarf note's length:** its 30-row table adds about 1,200 words of cell text. If the editorial office
counts tables, cut the table to the 15 new candidates.
