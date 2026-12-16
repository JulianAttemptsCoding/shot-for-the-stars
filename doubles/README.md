# Candidate wide companions

**The six-pair submission is superseded. Do not submit it or its cover letter.** See the [updated audit and next steps](STATUS.md) and [two-candidate review draft](review_draft.docx).

<details>
<summary>Historical six-pair proposal and old instructions</summary>

# Six new double stars: the route to a name in the WDS

Julian | AI-assisted archival analysis | 16 December 2026 | Manuscript ready to submit, not yet submitted

**[JDSO_manuscript.docx](JDSO_manuscript.docx) is a complete paper for the *Journal of Double Star Observations* (JDSO).** It reports six double stars that no catalogue lists yet. Each one is a wide companion to a Gaia DR4 spectroscopic binary, so each system is probably a triple star. Once the paper is published, the Washington Double Star Catalog (WDS) can list the six pairs under a discoverer code for you, for example "XYZ 1" to "XYZ 6". That is how S. W. Burnham's pairs became "BU" and F. G. W. Struve's became "STF". [manuscript_preview.pdf](manuscript_preview.pdf) shows how the document renders.

| WDS | Inner binary | ρ (″) | θ (°) | G mags | Distance | Notes |
|---|---|---:|---:|---|---:|---|
| 07351−1212 | TYC 5405-1190-1, P = 2.562 d | 5.85 | 246.1 | 10.85 / 17.59 | 654 pc | M-dwarf companion, also in 2MASS |
| 17159−4619 | P = 3.919 d | 4.43 | 192.9 | 12.88 / 14.47 | 777 pc | radial velocities agree within 1.5σ |
| 18151−2950 | P = 24.2 d (component B) | 12.66 | 75.5 | 10.39 / 12.69 | 693 pc | A is a red giant; radial velocities agree within 2.1σ |
| 05178+5402 | P = 4.823 d | 5.81 | 60.8 | 13.22 / 14.21 | 573 pc | radial velocities agree to −0.7 ± 3.7 km/s |
| 03359−4003 | P = 5.809 d | 1.56 | 200.7 | 12.76 / 17.66 | 513 pc | closest pair, 800 au projected |
| 14322−6429 | P = 2.198 d | 2.03 | 351.3 | 12.49 / 14.38 | 1,356 pc | velocity near escape: "probable" |

All six have consistent parallaxes and a velocity difference below the estimated escape velocity. Fewer than 0.01 chance alignments are expected per pair. None appears in the WDS (120″ cone), the El-Badry et al. (2021) or SUPERWIDE catalogues, or the WDS Supplement or the 5 kpc Gaia wide-binary catalogue (checked during the [earlier screen](../triples/README.md)). Each VizieR query returned rows when pointed at a control field, so the empty results are real. `python verify.py` re-checks every number in the paper.

## Why a double star, according to the official rules

We read these official guides on 16 December 2026:

* **Asteroids.** The IAU [rules for naming minor planets](https://www.wgsbn-iau.org/documentation/NamesAndCitations.pdf) (WGSBN, section 2) state that "names proposed by discoverers cannot contain their own surname." Someone else would have to name one after you.
* **Comets.** The IAU [comet-naming guidelines](https://www.wgsbn-iau.org/documentation/CometNamingGuidelines.pdf) name comets after their discoverers, but only for a discovery reported to the Minor Planet Center in time for follow-up observations (Guidelines 1–2). Archival data analysis does not qualify.
* **Stars.** On its [Buying Stars and Star Names](https://iauarchive.eso.org/public/themes/buying_star_names/) page, the IAU distances itself from commercial star naming and does not recognise purchased names. Its Working Group on Star Names approves only traditional and cultural names. (iau.org returned 404 on the 16th, so this comes from the IAU archive mirror found by web search.)
* **Double stars.** The [WDS FAQ](https://www.astro.gsu.edu/wds/faq.html) explains that a pair takes its discoverer's designation when it is "resolved and published for the first time." Data are added to the WDS "from refereed journals, both professional and amateur." The [JDSO](https://doublestarsjournal.org/index.php/jdso/about/submissions) is a refereed journal that publishes double-star papers by amateurs and students. Its recent issues include papers based on Gaia data.

So a refereed JDSO paper on new pairs is the realistic route. The WDS, not the author, assigns the discoverer code, and recent practice for archival discoveries is up to them. The cover letter below asks for a code explicitly.

## What you need to do

The submission must come from you, so it hasn't been sent.

1. **Fill in your details.** Rebuild the manuscript with your full name and affiliation, for example `python build_paper.py "Julian Lastname" "Independent researcher, City, State; you@example.com"`. If you are a student, JDSO welcomes that: give your school, and consider adding a teacher or mentor as a co-author.
2. **Read and own the paper.** The acknowledgements disclose the AI assistance. The referee may ask questions, so be ready to explain each test. Section 2 of the paper describes all of them.
3. **Check the template.** JDSO requires its [Word template](https://docs.google.com/document/d/1SdCP1qYGVouVsq8l5c2hPNfyWbra-dk-/copy). This manuscript follows the template's instructions: Times New Roman, 11 pt, single spacing, numbered sections, table titles above tables, and the WDS and Gaia acknowledgement taglines. Paste it into the template if the editor asks.
4. **Submit.** Register at [doublestarsjournal.org](https://doublestarsjournal.org/index.php/jdso/about/submissions) and upload the .docx with the cover letter below.
5. **After acceptance**, email the WDS team the published reference and the Table 1 measures. Their FAQ invites authors to send a flat ASCII file of the tabular data and to ask for the "ready to fold into the catalog" format. Ask them to confirm your discoverer code.

## Cover letter (JDSO)

> Dear Editor,
>
> Please consider "Six New Wide Companions to Gaia DR4 Spectroscopic Binaries" for the Journal of Double Star Observations. The paper reports six double stars not listed in the WDS or in the major Gaia wide-binary catalogues. Each has a single-lined spectroscopic binary with a Gaia DR4 orbit as one component, so each is probably a hierarchical triple. Table 1 gives first measures in WDS format, and the paper presents parallax, proper-motion, radial-velocity and chance-alignment tests. The analysis used public Gaia DR4 and 2MASS data with the help of an AI coding assistant, as stated in the acknowledgements. All code and tables are public. The manuscript has not been submitted elsewhere.
>
> Sincerely,
> Julian [Surname]

## Note to the WDS after publication

> Subject: New pairs for the WDS, discoverer designation request
>
> The paper [reference] reports six new pairs with first measures at epoch 2017.5 from Gaia DR4, plus 2MASS measures for four of them (WDS 07351−1212, 17159−4619, 18151−2950, 05178+5402, 03359−4003, 14322−6429). The measures are attached as a flat ASCII table. Could you add them to the WDS and assign a discoverer code? If a surname-based code such as [XYZ] is free, I would be grateful to use it.

## Files and reproduction

`fetch.py` downloads the inputs from the Gaia archive and VizieR (CfA mirror) into `cache/`. `measures.py` computes [pairs.csv](pairs.csv). `figure.py` draws [cmd.png](cmd.png). `build_paper.py` writes the manuscript, and `verify.py` checks it offline. The candidates come from the [triples screen](../triples/README.md), which explains the selection. Pair 07351−1212 is the [Puppis system](../triples/README.md) described there.

## Limitations

Projected separations and tangential velocities cannot prove a bound orbit. A shared motion through space without a bound orbit is still possible, especially for the widest pair. Masses come from the main sequence and ignore extinction. 14322−6429 is marginal. Two pairs are closer than about 2″, where Gaia astrometry is less reliable. The catalogue checks cannot rule out a recent or pending publication. The 2MASS position of 18151−2950 is probably affected by crowding.

</details>
