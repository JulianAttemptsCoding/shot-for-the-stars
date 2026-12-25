# Were the 72 eclipsing binaries already known? (checked 24 Dec 2026)

## Verdict
- **Four of the eight systems in the paper were listed before.** "I found no earlier listing" holds only for TIC 466336052,
  34308477, 115944079 and 149847663. It is wrong for TIC 46744354, 389013422 and 67669587. TIC 198362901 is the SuperWASP binary.
- **All 72:** 46 were listed as eclipsing, 6 only as unconfirmed candidates, and for 20 I found nothing.
- The note's "at least 48 ... in October-December 2026" is wrong in both directions. Six of its 23 "unlisted" stars were listed. Three of
  its 49 "listed" stars were not: one false text match, one star that was only searched, one that was rejected. Two listings date from
  27 September 2026, before October.
- This check is not finished: see "What was not checked".

## 1. The eight systems

| TIC | Who listed it first as eclipsing or transiting | When | Where | Period | Type |
|---|---|---|---|---|---|
| 46744354 | Gaia Collaboration | 2 Dec 2026 | Gaia DR4 `vari_classifier_result` | none | `EP` (planet transit), wrong |
| 46744354 | M. Mukhanov | 5 Dec 2026, 20:44 UTC | Zenodo 24874720 (version 1), `new_eclipsing_binaries_53.csv` | 43.0637 d, right | eclipsing binary, right |
| 389013422 | S. Dmitriev | 17 Dec 2026, 09:54 UTC | Zenodo 25322567, `AAVSO_VSX_READY_PKG28_CLEAN_2026-12-17.csv` | 39.5422 d, right | EA (candidate), right |
| 67669587 | Planet Hunters TESS volunteers | 26 Nov 2020 | Zooniverse Talk, subject 52582893 (sector 30) | none | `#eclipsingbinary`, right |
| 67669587 | R. Awasthi | 31 May 2026 | Zenodo 20481440 (automated candidate list) | 13.433 d, wrong | eclipsing-binary candidate, right |
| 198362901 | Schanche et al. | 2019 | SuperWASP false-positive catalogue | 12.054 d, wrong (one third) | `EBLM`, right |
| 466336052, 34308477, 115944079, 149847663 | nobody found | | | | |

**TIC 46744354 and "EP".** The table is `gaiadr4.vari_classifier_result`; `EP` means "exoplanetary transit" in the DR4 documentation. Classifier
`Ovr` gives EP with probability 0.970 (the published best class), `Multiclass` gives 0.949. The table has no period. The star is not in
`vari_planetary_transit` and not in `vari_eclipsing_binary`; DR3 has nothing. So DR4 itself lists transit-like dips, with the wrong cause. Our earlier
check had the value on disk (`front_known.csv`, `dr4_class` = EP) but only looked for `ECL`. Mukhanov's version 1 has eclipses at BTJD 2183.249 and
2226.305, depth 3.20%, 3.6 h; the note's T0 is BTJD 2226.30, the same event. Version 2 (24876885, 22:25 UTC the same day) removed the star because of the
EP class. Zenodo's normal search shows only the newest version, which is why this was missed.

**TIC 389013422.** Dmitriev's epoch BJD 2460090.7633 is 19.00 cycles after the note's T0, so it is the same eclipse series (depth 5.8%). The star is also a
known rotational variable (Gao et al. 2025, 7.197 d; Fetherolf et al. 2023). The live Villanova TESS database has a signal entry marked "In catalog? False",
without a period.

**TIC 67669587.** Seven public comments (26 Nov to 9 Dec 2020) tag it as an eclipsing binary; one gives "~3.11d" after the start of sector 30, which is
BTJD 2119.00, the note's T0. The TESS pipeline has the same event (sector 30, TCE 1, depth 19.7%, meaningless period 13.43 d). ExoMiner++ (Valizadegan et al.
2025) labels it `NTP` (not a transit), which is wrong. Nobody found had linked the eclipse to the 70.1 d orbit.

**TIC 198362901.** 1SWASP J170708.55+551303.5, comment "4xFIES and 3xIDS show object mass too large to be a planet": the low-mass companion was already
known from spectra. For the fit: LAMOST has public velocities (J/ApJS/258/26, 9 rows; +20.5 km/s on BJD 2458233.34, -22.2 km/s on BJD 2458242.25).

**The four others.** Nothing in: Gaia DR3 and DR4 variability tables, VSX (copy of 18 Oct 2026), ASAS-SN live, ExoFOP, Planet Hunters TESS Talk, Villanova live,
and a search of all VizieR tables at the star's position (for TIC 466336052 that answer breaks off, so 409 tables were asked one by one). A survey of 27 Sep
2026 (Zenodo 22998329) looked at TIC 149847663 and found no dip, because the DR3 period put its search window 1.5 d off the eclipse.

Controls that were found: WASP-18, HD 209458 and three DR4 eclipsing binaries (Gaia); 1SWASP J170708.55+551303.5 (VizieR); ASASSN-V J000015.20+643626.5;
TIC 91961, 101462, 120016 (Villanova); TIC 424865156 (ExoFOP); TIC 142276270 (Talk). Two independent file searches agreed on 104 of 104 star and file pairs.

## 2. All 72 systems
Method for the 64 others: one scripted match of star numbers (DR4, DR3, DR2, TIC, Tycho, 2MASS) against files already on disk, the Gaia tables, five eclipsing-binary catalogues, VSX,
TOI/CTOI lists, ground-survey lists and Villanova. "Unconfirmed" = the author held it back or saw one eclipse only. Numbers are Zenodo records. A period is marked only when wrong by more than 1%.

| TIC | P (d) | listed in front_final | status now | first listing found | also in | Gaia DR4 classifier |
|---|---|---|---|---|---|---|
| 46744354 | 43.06 | no | listed | Mukhanov, 2026-12-05, 24874720: EB, 43.064 d |  | class EP (0.97) |
| 389013422 | 39.54 | no | listed | Dmitriev, 2026-12-17, 25322567: EB candidate, 39.542 d |  | class SOLARLIKE |
| 67669587 | 70.09 | no | listed | Planet Hunters TESS volunteers, 2020-11-26, Talk subject 52582893: EB, no period given | Awasthi, 2026-05-31, 20481440: EB candidate, 13.433 d (wrong) |  |
| 198362901 | 36.16 | yes | listed | Schanche et al. (SuperWASP), 2019, MNRAS 488, 4905: EB, 12.054 d (wrong) |  |  |
| 466336052 | 32.14 | no | unlisted | nothing found |  |  |
| 34308477 | 49.29 | no | unlisted | nothing found |  |  |
| 115944079 | 30.47 | no | unlisted | nothing found |  |  |
| 149847663 | 31.54 | no | unlisted | nothing found |  |  |
| 4600 | 75.94 | yes | candidate | Chopard-Vilhem, 2026-09-27, 22998329: unconfirmed: one eclipse, no period given |  |  |
| 3895388 | 31.24 | yes | unlisted | the earlier match was false: the digits "15.3895388" in the light curve of another star (Zenodo 24549451) |  |  |
| 12864144 | 32.80 | yes | listed | Wallner, 2026-11-30, 24677051: EB, 32.788 d | Chopard-Vilhem, 2026-09-27, 22998329: unconfirmed: one eclipse, no period given |  |
| 23474553 | 32.96 | yes | listed | Chopard-Vilhem, 2026-09-27, 22998329: EB, 32.954 d | Dmitriev, 2026-12-17, 25317516: EB candidate, 32.954 d | class EP (0.97) |
| 27255305 | 31.97 | yes | listed | Wallner, 2026-11-30, 24677051: EB, 31.975 d | Mukhanov, 2026-12-05, 24876885: EB, 31.976 d; Dmitriev, 2026-12-17, 25321494: EB candidate, 31.973 d | no class; EA/EB 0.83 |
| 32763148 | 67.43 | yes | listed | Mukhanov, 2026-12-05, 24876885: EB, 67.406 d |  |  |
| 38899686 | 35.94 | yes | listed | Wallner, 2026-11-30, 24677051: EB, 35.934 d | Dmitriev, 2026-12-18, 25389780: EB candidate, 35.934 d |  |
| 41975716 | 68.96 | yes | candidate | Chopard-Vilhem, 2026-09-27, 22998329: unconfirmed: one eclipse, no period given |  |  |
| 43362048 | 45.05 | no | unlisted | nothing found |  |  |
| 44267585 | 57.53 | no | unlisted | nothing found |  |  |
| 56257643 | 66.70 | yes | listed | Wallner, 2026-11-30, 24677051: EB, 66.699 d | Mukhanov, 2026-12-05, 24874720: EB, 66.697 d |  |
| 69892105 | 69.42 | yes | unlisted | only among the stars that Banyal searched, not among the eclipsing systems found (Zenodo 24547891) |  |  |
| 70872156 | 43.88 | no | unlisted | nothing found |  |  |
| 72422763 | 39.20 | yes | listed | Mukhanov, 2026-12-05, 24876885: EB, 39.187 d | Tekulapally, 2026-12-15, 25226268: EB, 39.201 d |  |
| 83213647 | 30.25 | no | unlisted | nothing found |  |  |
| 88250138 | 32.41 | yes | listed | Banyal, 2026-11-26, 24547891: EB, 32.413 d | Wallner, 2026-11-30, 24677051: unconfirmed: held back, 32.413 d; Dmitriev, 2026-12-17, 25317066: EB candidate, 32.413 d | no class; EP 0.61 |
| 99865484 | 111.39 | no | unlisted | nothing found |  |  |
| 100826297 | 43.05 | yes | listed | Wallner, 2026-11-30, 24677051: EB, 43.052 d |  |  |
| 101718875 | 45.58 | yes | candidate | Wallner, 2026-11-30, 24677051: unconfirmed: held back, 45.591 d |  |  |
| 123365080 | 48.53 | yes | listed | Banyal, 2026-11-26, 24547891: EB, 48.527 d | Dmitriev, 2026-12-17, 25322567: EB candidate, 48.520 d; Liendo, 2026-12-19, 25426672: EB, no period given | no class; EP 0.95 |
| 135044439 | 37.64 | yes | listed | Wallner, 2026-11-30, 24677051: EB, 37.622 d |  |  |
| 142944895 | 220.63 | yes | listed | Chopard-Vilhem, 2026-10-13, 23342416: EB, 220.542 d | Banyal, 2026-11-26, 24547891: EB, 220.692 d; Dmitriev, 2026-12-16, 25289445: EB candidate, 220.542 d |  |
| 147201651 | 119.19 | yes | listed | Mukhanov, 2026-12-05, 24874720: EB, 119.194 d | Wallner, 2026-11-30, 24677051: unconfirmed: held back, 119.189 d |  |
| 147712113 | 40.75 | no | unlisted | nothing found |  |  |
| 154424475 | 45.09 | yes | listed | Banyal, 2026-11-26, 24547891: EB, 45.094 d | Wallner, 2026-11-30, 24677051: unconfirmed: held back, 45.096 d; Kadlec, 2026-12-17, 25320279: EB, 45.094 d |  |
| 157449234 | 142.00 | yes | listed | Kadlec, 2026-12-06, 24881307: EB, 142.001 d | Dmitriev, 2026-12-16, 25294672: EB candidate, 141.771 d |  |
| 159524787 | 33.48 | no | unlisted | nothing found |  |  |
| 161461460 | 32.16 | yes | candidate | Chopard-Vilhem, 2026-11-08, 23986126: unconfirmed: likely, 32.158 d | Wallner, 2026-11-30, 24677051: unconfirmed: held back, 32.160 d | no class; EP 0.95 |
| 176661950 | 58.57 | yes | listed | Dmitriev, 2026-12-17, 25322567: EB candidate, 58.608 d | Dmitriev, 2026-12-18, 25372180: EB candidate, 58.566 d | no class; EP 0.64 |
| 178539190 | 108.22 | yes | listed | Banyal, 2026-11-26, 24547891: EB, 108.382 d | Wallner, 2026-11-30, 24677051: unconfirmed: held back, 108.241 d; Juenemann, 2026-12-23, 25581101: unconfirmed: dip, no period given |  |
| 189241190 | 32.02 | yes | listed | Banyal, 2026-11-26, 24547891: EB, 32.015 d |  |  |
| 192845785 | 33.46 | yes | listed | Wallner, 2026-11-30, 24677051: EB, 33.469 d | Kadlec, 2026-12-06, 24881307: EB, 33.486 d; Tekulapally, 2026-12-15, 25226268: EB, 33.469 d; Dmitriev, 2026-12-17, 25317066: EB candidate, 33.469 d | class EP (0.98) |
| 200440067 | 118.73 | yes | listed | Banyal, 2026-11-26, 24547891: EB, 118.796 d | Wallner, 2026-11-30, 24677051: EB, 118.706 d; Kadlec, 2026-12-06, 24881307: EB, 118.734 d |  |
| 202154941 | 35.62 | yes | listed | Mukhanov, 2026-12-05, 24874720: EB, 35.623 d | Tekulapally, 2026-12-15, 25226268: EB, 35.623 d | no class; ECL 0.90 |
| 206621612 | 116.34 | yes | listed | Banyal, 2026-11-26, 24547891: EB, 116.310 d | Wallner, 2026-11-30, 24677051: unconfirmed: held back, 116.304 d; Dmitriev, 2026-12-16, 25292737: EB candidate, 116.284 d |  |
| 218292999 | 37.92 | yes | unlisted | Wallner, 2026-11-30, 24677051: rejected, 37.922 d (examined and rejected by Wallner ("no coherent dip", Zenodo 24677051)) |  |  |
| 233509785 | 105.65 | yes | listed | Mukhanov, 2026-12-05, 24876885: EB, 105.649 d | Kadlec, 2026-12-06, 24881307: EB, 105.649 d; Tekulapally, 2026-12-15, 25226268: EB, 105.655 d |  |
| 233640767 | 30.31 | yes | listed | Wallner, 2026-11-30, 24677051: EB, 30.306 d | Mukhanov, 2026-12-05, 24874720: EB, 30.306 d; Kadlec, 2026-12-06, 24881307: EB, 30.306 d; Dmitriev, 2026-12-17, 25318958: EB candidate, 30.306 d |  |
| 240026725 | 38.77 | yes | listed | Wallner, 2026-11-30, 24677051: EB, 38.755 d | Mukhanov, 2026-12-05, 24874720: EB, 38.767 d; Tekulapally, 2026-12-15, 25226268: EB, 38.756 d |  |
| 241503768 | 46.25 | yes | listed | Mukhanov, 2026-12-05, 24876885: EB, 46.247 d | Wallner, 2026-11-30, 24677051: unconfirmed: held back, 46.264 d |  |
| 261333707 | 50.48 | yes | candidate | Wallner, 2026-11-30, 24677051: unconfirmed: held back, 50.463 d |  |  |
| 270563356 | 31.84 | no | unlisted | nothing found |  |  |
| 272540685 | 82.21 | yes | listed | Dmitriev, 2026-12-16, 25287394: EB candidate, 82.215 d |  |  |
| 276915851 | 60.74 | yes | listed | Banyal, 2026-11-26, 24547891: EB, 60.730 d | Mukhanov, 2026-12-05, 24876885: EB, 60.743 d | class SOLARLIKE |
| 285581998 | 37.12 | yes | listed | Wallner, 2026-11-30, 24677051: EB, 37.119 d |  | no class; ECL 0.96 |
| 289129868 | 64.28 | yes | listed | Mukhanov, 2026-12-05, 24876885: EB, 64.278 d | Tekulapally, 2026-12-15, 25226268: EB, 64.334 d |  |
| 296643903 | 64.33 | no | unlisted | nothing found |  |  |
| 299058121 | 44.63 | no | unlisted | nothing found |  |  |
| 300949637 | 120.14 | no | unlisted | nothing found |  |  |
| 343021057 | 53.88 | no | listed | Wallner, 2026-11-30, 24677051: EB, 53.915 d |  |  |
| 370134617 | 80.59 | yes | listed | Chopard-Vilhem, 2026-09-27, 22998329: EB, 80.605 d | Wurmser, 2026-12-15, 25239103: EB, 80.605 d |  |
| 372829994 | 37.09 | yes | listed | Wallner, 2026-11-30, 24677051: EB, 37.090 d | Tekulapally, 2026-12-15, 25226268: EB, 37.091 d |  |
| 380035972 | 79.96 | no | listed | Kapsoulis, 2026-12-16, 25305276: EB, 79.942 d |  |  |
| 393125801 | 47.63 | yes | listed | Mukhanov, 2026-12-05, 24874720: EB, 47.629 d | Chopard-Vilhem, 2026-09-27, 22998329: unconfirmed: one eclipse, no period given; Kadlec, 2026-12-06, 24881307: EB, 47.629 d |  |
| 398402989 | 58.73 | yes | listed | Chopard-Vilhem, 2026-10-13, 23342416: EB, no period given | Banyal, 2026-11-26, 24547891: EB, 58.731 d; Mukhanov, 2026-12-05, 24876885: EB, 58.734 d; Dmitriev, 2026-12-16, 25287394: EB candidate, 58.731 d | no class; EA/EB 0.36 |
| 403845563 | 79.19 | yes | listed | Kadlec, 2026-12-06, 24881307: EB, 79.187 d |  |  |
| 404715740 | 36.54 | yes | listed | Mukhanov, 2026-12-05, 24876885: EB, 36.537 d |  |  |
| 418644719 | 45.36 | yes | listed | Mukhanov, 2026-12-05, 24874720: EB, 45.362 d |  |  |
| 421941867 | 36.47 | yes | candidate | Wallner, 2026-11-30, 24677051: unconfirmed: held back, 36.472 d |  |  |
| 432227324 | 39.53 | no | unlisted | nothing found |  |  |
| 437470250 | 101.12 | no | listed | Kapsoulis, 2026-12-16, 25305276: EB, 101.053 d |  | no class; EP 0.30 |
| 452577132 | 61.63 | yes | listed | Mukhanov, 2026-12-05, 24876885: EB, 61.631 d | Wallner, 2026-11-30, 24677051: unconfirmed: held back, 61.625 d; Dmitriev, 2026-12-18, 25389780: EB candidate, 61.626 d |  |
| 455819369 | 41.90 | no | unlisted | nothing found |  |  |
| 468212326 | 40.92 | yes | listed | Mukhanov, 2026-12-05, 24876885: EB, 40.905 d | Tekulapally, 2026-12-15, 25226268: EB, 40.907 d |  |

## 3. Corrected list
- **No earlier listing found (20):** 432227324, 299058121, 159524787, 466336052, 34308477, 455819369, 43362048, 115944079, 296643903, 83213647, 3895388, 270563356, 69892105, 149847663, 218292999, 70872156, 147712113, 99865484, 44267585, 300949637.
- **Unconfirmed candidates only (6):** 421941867, 4600, 41975716, 161461460, 101718875, 261333707.
- Changes for `front_final.csv`, column `listed_elsewhere`: to True for 46744354, 389013422, 67669587, 343021057, 380035972, 437470250; to False for 3895388, 69892105, 218292999.

## 4. Replacement text for the note
**Abstract (147 words; masses and radii as in the draft, the refit may change them):**

> I searched TESS photometry of 13,036 stars with Gaia DR4 single-lined spectroscopic orbits (periods 30–300 d) for eclipses at the predicted conjunctions. After vetting, 72 systems absent from the main eclipsing-binary catalogs show eclipses. At least 46 had been listed as eclipsing before, 44 of them in public deposits of September–December 2026; 6 more were listed as unconfirmed candidates, and I found no earlier listing for 20. For four of these and four listed systems, one of them a SuperWASP binary whose catalogued period was a third of the true one, I derive masses and radii, given Gaia model parameters for the primaries. The companions have masses of 0.24–0.48 M☉ and radii of 0.26–0.46 R☉ on orbits of 30–70 d, where tides and irradiation are weak. Their radii are on average 2.0 ± 1.9% larger than a 5 Gyr model isochrone, which is not a significant excess.

**Search section, second paragraph, up to "with P = 12.054 d.":**

> Systems were compared with five eclipsing-binary catalogs, the AAVSO VSX (copy of 18 October 2026), the TOI and CTOI lists, the Gaia DR4 variability tables, and about 3,300 data files from Zenodo records, including older versions. Several groups ran closely related searches (Banyal & Surya 2026; Chopard-Vilhem 2026a, 2026b; Dmitriev 2026; Kadlec 2026a, 2026b; Kapsoulis 2026; Mukhanov 2026; Tekulapally 2026; Wallner 2026). In all, 46 of the 72 had been listed as eclipsing and 6 more as unconfirmed candidates. The Gaia DR4 classifier puts three of the 72 (TIC 46744354, 23474553 and 192845785) in its planet-transit class, without a period.
>
> Four of the eight systems in the table had been listed before. TIC 46744354 is in the first version of Mukhanov (2026; doi:10.5281/zenodo.24874720) with the same period and eclipses, and was left out of later versions because of its Gaia class. TIC 389013422 was listed as a candidate with P = 39.542 d on 17 December 2026 (Dmitriev 2026). TIC 67669587 was tagged as an eclipsing binary by Planet Hunters TESS volunteers in November 2020, from the same single eclipse and without a period (Talk subject 52582893). TIC 198362901 is an eclipsing low-mass binary in the SuperWASP false-positive catalog (Schanche et al. 2019), with P = 12.054 d.

Then keep "The true period is three times longer: ..." and add: "I found no earlier listing for TIC 466336052, 34308477, 115944079 and 149847663." Delete "SIMBAD ... lists none of the remaining 24 as eclipsing" or limit it to these four.

## 5. Credits
Systems of the 72 that each source lists as eclipsing (candidates included): Mukhanov 19, Dmitriev 15, Wallner 13, Banyal 10, Kadlec 8, Tekulapally 8, Chopard-Vilhem 4, Kapsoulis 2, Awasthi 1, Planet Hunters TESS volunteers 1, Schanche et al. (SuperWASP) 1, Liendo 1, Wurmser 1.
- **Mukhanov 24876885 and 24923266 are versions 2 and 5 of one record**, not two works. Cite once: doi:10.5281/zenodo.24874719 (all versions), and version 1 (24874720) for TIC 46744354.
- **Chopard-Vilhem 23405354** (v1.2.0) says it is superseded by 1.4.0; cite doi:10.5281/zenodo.23342415 (all versions). **Missing: the same author's survey of SB1 orbits**, doi:10.5281/zenodo.22998328, 27 Sep 2026, first to list TIC 23474553 and 370134617.
- **Wallner 24677051** used Gaia DR3 orbits with ASAS-SN and ZTF, not TESS. It kept some of our stars, held back others and rejected one: "listed" must not include the last two groups.
- **Tekulapally 25226268:** our stars are in its `already_published.csv`, found again and credited to Mukhanov, Kadlec and others.
- **Missing:** Banyal & Surya 24547891 (26 Nov, before DR4), Dmitriev 25322567 and sister records, Kapsoulis 25305276, Kadlec 24881307. With one star each: Wurmser 25239103, Liendo 25426672, Awasthi 20481440, Juenemann (doi:10.5281/zenodo.25324446).
- Kadlec 25320279 and Schanche et al. 2019 are described correctly.

## 6. What was not checked
- **Live VSX:** error 504 on every try; the AAVSO main site has a robot check, which I did not try to pass. The copy is from 18 Oct 2026, before DR4. Dmitriev's files are formatted for VSX submission, so new entries are likely.
- **Zenodo:** 6,371 record versions indexed (9 of 15 index searches finished). Of 9,104 listed files 3,282 were searched; 5,822 were not (2,020 PDFs, 627 files above 12 MB, the rest not downloaded or not reached). Not read: the volunteer search tables (Planodia) for the sectors with eclipses of the four stars.
- **arXiv:** 279 papers downloaded, texts not searched. Full-text search at OpenAlex answered for two of the eight stars only.
- **Planet Hunters TESS Talk** was asked for the eight only, not for the 16 other unlisted stars, and it finds only comments in which the TIC number was typed.
- ASAS-SN live and ExoFOP pages: the eight only. The matches of the other 64 were not read one by one at the source.

## 7. Repeat on the day of submission
`python moonshot/longp_eb/qa/novelty_check.py` prints PASS, INCOMPLETE or FAIL for each star marked `unlisted` in `novelty_ids.csv`. Run it once with `--since 2026-09-01` to
finish the open Zenodo and arXiv part (it skips the files in `novelty_zenodo_done.txt`), then with `--tic 466336052,34308477,115944079,149847663 --full`. Tested on five stars
without the Zenodo and arXiv parts: it finds the listings of TIC 46744354, 67669587 and 198362901. **The Zenodo and arXiv parts have not been run yet.** All listings: `novelty_hits.csv`.
