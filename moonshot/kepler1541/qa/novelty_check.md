# Who said it before? Prior claims and credit for the six white-dwarf systems

24 Dec 2026. Times are UT. "Not found" means: not found in the places listed in section 7. Our dates are commit times;
I did not check when the branch became public.

## 1. Result

- **Four of the six companions were called white dwarfs, or white-dwarf candidates, before our first commit**: Kepler-1541, TOI-5761, TOI-5307, TOI-6493.
- **The phase test with Gaia DR4 is not new either.** S. I. Stinga published it for TESS candidates on 5 December 2026. MV2 used it on 16 December to name white dwarfs.
- CTOI 290048573: the dark companion was public. I found nobody who called it a white dwarf or linked it to the dip.
- TIC 238067278: I found no earlier report of the dip or of a white dwarf. Its orbit has been public since Gaia DR3 (2022).

| System | White dwarf first said by | Companion behind the star at the dip, first said by | Our first commit | What is still ours |
|---|---|---|---|---|
| Kepler-1541 b | Gaia DR4 flag (2 Dec 2026); Gaia Collaboration, arXiv:2612.06171, Sect. 6.2 (3 Dec): about 0.5 Msun; NASA Exoplanet Archive (11 Dec) | nobody earlier found. A. Canli reports "the dip at the opposite conjunction" on 23 Dec and draws no conclusion | d42cb80, 21 Dec 17:48 | the event is the occultation, not a transit; transit and self-lensing cancel at phase 0.5; about 4,600-4,900 K |
| TOI-5761.01 | Gaia DR4 flag (2 Dec); MV2 (16 Dec 08:17): 0.58 Msun; W. C. W. Fung, SkyDex (public 17 Dec 12:16, dated 6 Dec by the author): 0.56 Msun, 14,000-18,000 K | D. Latham (10 Oct 2022): velocities "out of phase"; Stinga (5 Dec): "occultation"; MV2; Fung | cc8151c, 21 Dec 18:03 | refinements: temperature from g, i and TESS together, ingress time, limit at phase 0.5, correction of its use as a planet (Fairnington et al. 2025) |
| TOI-5307.01 | F. Murgas, from MuSCAT2 colours (Nov 2022; ExoFOP note 35515, 5 Mar 2023) | Stinga (5 Dec 2026): "occultation" | 23cb54c, 22 Dec 10:14 | joining the two: mass and phase confirm Murgas; no dip at phase 0.5; about 7,650 K |
| TOI-6493.01 | Gaia DR4 flag (2 Dec); MV2 (16 Dec 08:17): 0.55 Msun | MV2 (16 Dec). Stinga marks it "uncertain" | 60a19fe, 22 Dec 12:18 | temperature from four colours, about 6,000-6,400 K; limit at phase 0.5 |
| CTOI 290048573.01 | not found. GAMS (Shahaf et al. 2026): neither one main-sequence star nor a close pair fits (P = 5e-8). Fung (SkyDex, 19 Dec): one of 85 "dark-companion dwarfs", at least 0.59 Msun | not found. R. Kadlec lists "NO_ECLIPSE" at the Gaia period in 5 sectors | 23cb54c, 22 Dec 10:14 | white dwarf, occultation, temperature |
| TIC 238067278 | not found | not found | 60b3671, 22 Dec 09:27 | everything except the Gaia orbit and the GALEX source |

**Gaia flag**: column `white_dwarf_candidate` in `gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0`. It is true for 2,625 of 135,489 orbits,
among them Kepler-1541, TOI-5761, TOI-6493 and the control TOI-6936. It is false for CTOI 290048573. TOI-5307 and TIC 238067278 are not in that table.
The Gaia paper calls them "2 625 white-dwarf-companion candidates, which are flagged in the catalog". (`novelty_gaia_wdflag.py`)

**Stellar companion listed, no white dwarf named** (TOI-5761 / 5307 / 6493): N. Daniel (15 Dec, Zenodo 25228568) 0.56 / 0.62 / 0.54 Msun, "We accept either conjunction";
E. R. van Dam (16 Dec, Zenodo 25304384) 0.59 / 0.64 / 0.55 Msun, phase column empty for these three; D. Semedo (19 Dec, Zenodo 25430916).
Both TOI-5761 and TOI-5307 were already listed as eclipsing binaries by Tarrants & Mendes (2023).

## 2. Who must be credited for the method

An honest paper needs at least the four in bold.

- **Santerne et al. 2013**: a binary that shows only its secondary eclipse has velocities "in antiphase with the ephemeris".
- **Muirhead et al. 2013**: the velocity phase showed that the planet candidate KOI-256.01 is "the occultation of a white dwarf as it passes behind the M dwarf".
- TFOP observers: code "SB1-" for velocities out of phase with the ephemeris. TOI-5761 has it in the note of 10 Sep 2024.
- Tarrants & Mendes 2023: Gaia DR3 orbits at TESS periods. They note that some dips may be secondary eclipses.
- Binnenfeld et al. 2026 (2 Dec): first fits of Gaia DR4 epoch velocities at TESS periods, with the conjunction compared to the transit.
- **Stinga 2026** (5 Dec, Zenodo 24857121): 230 open TESS candidates with a stellar companion, each marked `transit` or `occultation` where the orbit allows it.
- Badul 2026 (8 Dec, Zenodo 24969301): epoch-velocity fits at TESS ephemerides, 26 TOIs, none of ours.
- **MV2 2026** (16 Dec, Zenodo 25277292): sign of the velocities for 88 TESS candidates, six white-dwarf candidates. Made by AI agents, but public and dated.
- Daniel 2026 (22 Dec, Zenodo 25530311): the same for hot companions of A and F stars.
- Canli 2026 (23 Dec, Zenodo 25580018): community, K2 and Kepler candidates; 46 have the companion behind the star.

## 3. Replacement text for NOTE.md

**Title.** The present one reads as six discoveries and is close to the Gaia heading "A white dwarf disguised as a terrestrial planet". Proposal:
> Masses and Temperatures of Six White Dwarfs Occulted by Their Stars, from Gaia DR4 Velocities and Kepler and TESS Photometry

**Abstract**, replace the sentence that begins "The star is in front of its companion at every dip":
> The star is in front of its companion at every dip of Kepler-1541 b, which the NASA Exoplanet Archive no longer lists as a planet, and of the planet candidates TOI-5761.01, TOI-5307.01, TOI-6493.01 and CTOI 290048573.01. Four of these companions had already been proposed as white dwarfs: Kepler-1541 by the Gaia Collaboration, TOI-5307 by F. Murgas from the colours of the dip, and TOI-5761 and TOI-6493 in online records of December 2026. I measure them with one method and add two systems for which I found no earlier white-dwarf claim, CTOI 290048573 and TIC 238067278.

**Method**, add after "the dip is the companion's occultation":
> This test is not new. Velocities in antiphase with the ephemeris are expected when only the secondary eclipse of a binary is seen (Santerne et al. 2013), and the velocity phase showed that the planet candidate KOI-256.01 is a white dwarf passing behind an M dwarf (Muirhead et al. 2013). Binnenfeld et al. (2026) compared Gaia DR4 velocities with TESS ephemerides. Stinga (2026) listed 230 open TESS candidates with a stellar companion and marked on which side the companion is at the dip. MV2 (2026) named six white-dwarf candidates in this way, among them TOI-5761.01 and TOI-6493.01. Daniel (2026) used the test for hot companions of A and F stars, and Canli (2026) for community, K2 and Kepler candidates.

**Kepler-1541 b**, replace the sentence on the Gaia Collaboration:
> The Gaia Collaboration (2026a, Sect. 6.2) found an astrometric orbit of low significance at this period and argued that the companion is a white dwarf of about 0.5 M☉. A second Gaia paper gives a velocity orbit with K = 39.2 ± 4.7 km/s and calls the system an eclipsing binary (Gaia Collaboration 2026b). The first paper matched a predicted transit to the Kepler epoch. Astrometry alone cannot tell a transit from an occultation, because the ascending node has a 180° ambiguity that only velocities resolve. The velocities put the star in front at the Kepler event, so the event is the occultation of the white dwarf. Canli (2026) also found the dip at the opposite conjunction but drew no conclusion, because the other Gaia DR4 orbits of the star disagree.

**TOI-5761.01**, new opening:
> TOI-5761.01 was known to be a binary. D. Latham measured velocities out of phase with the dip (ExoFOP-TESS, 2022), Tarrants & Mendes (2023) listed it as an eclipsing binary, and Stinga (2026) placed the companion behind the star at the dip. MV2 (2026) and Fung (2026a) identified a white dwarf of 0.58 and 0.56 M☉. My fit agrees and adds a temperature from three bands.

**TOI-5307.01**, replace "the observers suggested a white dwarf":
> F. Murgas suggested an M dwarf with a white dwarf from these colours (ExoFOP-TESS, 2022-2023), and Stinga (2026) placed the companion behind the star at the dip. The Gaia velocities and the missing dip at phase 0.5 confirm the suggestion.

**TOI-6493.01**, replace "came from the candidate screen":
> MV2 (2026) named the companion a white-dwarf candidate of 0.55 M☉ from the same Gaia velocities. Follow-up observers had retired the candidate as a blended binary because its depth depends strongly on colour (R. Schwarz, K. Barkaoui and D. Radford, ExoFOP-TESS, 2024), which Tschudi (2026) also reports.

**CTOI 290048573.01**, add:
> Neither one main-sequence star nor a close pair explains the Gaia orbit (Shahaf et al. 2026), and Fung (2026b) lists the star among dwarfs with dark companions. Kadlec (2026) reports no eclipse at the Gaia period. I found no earlier link between the companion and the dip.

**TIC 238067278**, replace the last sentence:
> Gaia DR3 and DR4 list the star as a single-lined binary and GALEX lists an ultraviolet source. I found no earlier report of the dip or of a white dwarf. The star is not in VSX, in the TESS and Gaia DR3 eclipsing-binary catalogues, or in the lists of eclipsing Gaia DR4 binaries by Mukhanov (2026) and Elbehidy (2026). It may be in the ultraviolet-excess sample of Garbutt et al. (2026), whose table is not public yet.

**Acknowledgements**, ExoFOP's standard text:
> This research has made use of the Exoplanet Follow-up Observation Program (ExoFOP; DOI: 10.26134/ExoFOP5) website, which is operated by the California Institute of Technology, under contract with the National Aeronautics and Space Administration under the Exoplanet Exploration Program.

**Permission comes first.** ExoFOP policy (https://exofop.ipac.caltech.edu/tess/pcp.php): "The user who uploaded the data should be contacted before unpublished data are used
in a new analysis or publication." The paper uses unpublished data of R. Schwarz (TOI-5761, TOI-6493), K. Barkaoui (TOI-6493), F. Murgas (TOI-5307) and D. Latham (TOI-5761).
Only Julian can write to them. Nothing was sent.

Write "independently" for TOI-5761 or TOI-6493 only if nobody on our side had seen the MV2, Fung or Stinga pages before 21-22 December.

## 4. Conflicts a referee will raise

1. The Gaia paper gives a "predicted transit time" only 0.27 d from the Kepler epoch. That looks like the opposite of our claim. It is the 180° ambiguity; the same paper says velocities "resolve the π ambiguity in the longitude of the ascending node".
2. Gaia DR4 has three orbits for Kepler-1541: velocities 8.4060 ± 0.0027 d (e = 0.13, K = 39.2 km/s); astrometry 8.4076 ± 0.0019 d (e = 0.72, significance 2.7); astrometry 11.460 ± 0.004 d (e = 0.58, significance 5.2). The note mentions only the second. It also gives K = 47 [43, 53] km/s and not 39.2.
3. TOI-5307: Gaia's astrometric orbit has 12.70 d, the velocities and the dip have 5.298 d.
4. MV2 names three more candidates: TOI-7689.01 (0.60 Msun, M4 dwarf, "strong"), TOI-7723.01 and TOI-6225.01 ("weak velocity sign"). The note says all TESS candidates were screened, so it must say what happened to these.
5. Kadlec's "NO_ECLIPSE" for CTOI 290048573. I did not find out how shallow a dip his search could see.

## 5. References, checked at Crossref, arXiv, Zenodo or DataCite (`novelty_refs.csv`)

Change in the note: Feliz et al. 2021 is **AJ, 161, 247**. Motherway et al. 2026 is now **AJ, 171, 159**. For the Gaia DR3 eclipsing binaries cite Mowlavi et al. 2023, A&A, 674, A16.
Correct as they stand: Agol 2003; Bédard 2020; Fairnington 2025 (MNRAS, 540, 1144); Gajdoš 2019; Morton 2016; Nauenberg 1972; Prša 2022; VizieR I/358; arXiv:2612.06171.

To add:
- Binnenfeld et al. 2026, arXiv:2612.03385. Gaia DR4 velocities at TESS periods.
- Canli 2026, doi:10.5281/zenodo.25580018. Opposite conjunction for K04024.01 and TOI-5761.01.
- Daniel 2026, doi:10.5281/zenodo.25530311 (hot white dwarfs) and doi:10.5281/zenodo.25228568 (stellar companions of TOIs).
- Fung 2026a, https://skydex.org/gaia-dr4-548058859427458688. TOI-5761 as an occulted white dwarf.
- Fung 2026b, https://skydex.org/gaia-dr4-tess-four-ellipsoidal-compact-binaries. Dark companion of CTOI 290048573.
- Gaia Collaboration (Sozzetti et al.) 2026b, arXiv:2612.15775. Velocity orbit of Kepler-1541.
- Kadlec 2026, doi:10.5281/zenodo.25594562. No eclipse for CTOI 290048573.
- Muirhead et al. 2013, ApJ, 767, 111. KOI-256.
- MV2 of Munim, Inc. 2026, v0.147.0, doi:10.5281/zenodo.25277292. White-dwarf candidates TOI-5761.01 and TOI-6493.01.
- Santerne et al. 2013, A&A, 557, A139. Secondary-only eclipses as false positives.
- Semedo 2026, doi:10.5281/zenodo.25430916, and van Dam 2026, doi:10.5281/zenodo.25304384. Stellar companions of the three TOIs.
- Shahaf et al. 2026, arXiv:2612.15890. GAMS catalogue.
- Stinga 2026, doi:10.5281/zenodo.24857121. Side of the companion at the dip.
- Tarrants & Mendes 2023, arXiv:2310.12380. TOI-5761 and TOI-5307 as binaries.
- Tschudi 2026, arXiv:2607.23781. Colour-dependent depth of TOI-6493.01.
- Useful: Kruse & Agol 2014, Science, 344, 275 (KOI-3278); Kawahara et al. 2026, arXiv:2612.16695; Rowan 2026, arXiv:2612.19298; Thomas et al. 2026, arXiv:2612.39110 (Gaia velocities tell transit from occultation).

From Zenodo or arXiv pages I read, but not in the csv: Elbehidy 2026, doi:10.5281/zenodo.25451082; Mukhanov 2026, doi:10.5281/zenodo.24923266; Garbutt et al. 2026, arXiv:2609.25216.

## 6. A correction to our own earlier statements

Earlier project files say there is no earlier listing for TOI-5761 and TOI-6493. That was wrong. The first Zenodo sweep (718 records) did not contain the MV2 record. I did not check whether it contained Stinga's. Neither title nor description of the two names our stars, so only the files show it.

## 7. What was searched, and what was not

| Place | Control | Result for the six |
|---|---|---|
| ExoFOP notes (33,547, read 24 Dec) | known note found | no new note since 22 Dec |
| NASA Exoplanet Archive | Kepler-1540 b returned | Kepler-1541 b no longer a planet |
| Zenodo: 3,230 records since 2 Dec, titles and descriptions | - | none names our stars |
| Zenodo: files | 4 known records found again | 449 of 4,805 relevant files read (PDFs not counted), plus 23 records read completely and 3 partly, chosen by title |
| SkyDex: index and 3,878 text files | TOI-5761 page found | TOI-5761, CTOI 290048573 (see table); TIC 238067278 scanned by one user, nothing claimed |
| Gaia DR4 compact-companion, eclipsing-binary and transit tables | rows returned | none of the six. Kepler-1541 is in Gaia's exoplanet candidate table (Gaia-RVOI-00058, Gaia-TROI-00350) |
| arXiv: 22 full texts and 79 titles since 1 Dec | known papers returned | only the papers named above |
| VizieR: 18 catalogues of white-dwarf binaries, eclipsing binaries and variables | own first row found again | no white-dwarf or eclipse listing; VSX has Kepler-1541, TOI-5761 and TOI-5307 as rotating stars |

**Not checked**
- The remaining Zenodo files, including nearly all files over 5 MB and most PDFs. The sweep was stopped to save resources.
- White-dwarf lists I could not read: Garbutt et al. 2026 (table not public), and Shahaf 2024, Nayak 2024, Garbutt 2024, Rebassa-Mansergas 2021, Anguiano 2022 and Bianchi 2020 (not on the VizieR mirror I used).
- GitHub beyond an identifier search and about a dozen repositories. The `github` part of the script has never been run.
- SkyDex pages closed to robots, and open submissions there.
- Papers under review. Fung's page says a note on TOI-5761 was sent to RNAAS on 6 Dec.
- TFOP-internal pages, social media, conference abstracts, and the live SIMBAD reference lists.
- Canli's first version (23 Dec 16:30); I read version 2. Kadlec's versions 1 and 2; I read version 3.

## 8. Repeat this on the day of submission (from the worktree)

    python -X utf8 moonshot/kepler1541/qa/novelty_search.py CACHE_DIR --parts exofop,archive,skydex,arxiv --cpu 9
    python .moonshot-local/slot.py --mem 400 -- python -X utf8 moonshot/kepler1541/qa/novelty_search.py CACHE_DIR --parts zenodo --minutes 9
    python -X utf8 moonshot/kepler1541/qa/novelty_gaia_wdflag.py

The second line goes on where it stopped; repeat it until "files not yet read" is 0. `novelty_hits.csv` marks what is new.
Other scripts: `novelty_refs.py`, `novelty_vizier.py`, `novelty_gams.py`, `novelty_gaia_tables.py`. Journals: `novelty_journals.md`.

## Repeat of 25 Dec 2026
- New since 24 Dec: zenodo 25596820 (Kadlec, version 4.0) lists TIC 238067278 only in the input pool of 206 screened edge-on binaries, not among its 69 eclipsing binaries. No claim about a dip or a white dwarf.
- zenodo 25622738 lists CTOI 290048573.01 as "no period match". No claim.
- The Zenodo control failed with `--since 2026-12-24`, because the four control records are older than that. With all December records indexed (3,247) it passes. Seven files could not be opened in the short run.
