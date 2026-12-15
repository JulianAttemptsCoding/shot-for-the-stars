# Two concentrations toward Cassiopeia

**Assessment** — Promising bright stellar groups. Physical membership, priority and any claim to a name remain open. The strongest evidence is that two separate concentrations recur in the same narrow range of motion. The faint stars fail to confirm either one convincingly.

| Local seed | ICRS centre in degrees | Seed stars | Median proper motion in mas/yr | Weighted parallax in mas | Bright count / mean control | Faint count / mean control |
|---|---|---:|---|---:|---:|---:|
| 35447 | 20.92835, +57.21510 | 10 | −1.144, −1.189 | 0.347 | 12 / 2.10 | 12 / 11.84 |
| 91779 | 19.88206, +57.48940 | 16 | −1.149, −1.090 | 0.321 | 13 / 2.54 | 17 / 13.15 |

## Evidence and counterchecks

* The [six-field scan](six_fields.csv) used 506,322 filtered Gaia DR4 records across three scales, yielding 97 detections including repeats. We retained [source lists](six_candidates.csv) for high colour–magnitude correlation (rho > 0.64), at least nine stars and zero direct UCC membership ID hits. We checked [six positions](six_counts.csv) using fresh archive cones and [ten VizieR tables](six_overlaps.csv). Neither western set matched a published member within 2 arcsec in those tables or the additional 486-group list. Other fields have overlaps including Theia 574 and NGC 457. Incompleteness, changed IDs and missing catalogues can hide earlier work. Nearby [HSC 1021 and CWNU 3279](https://ucc.ar/_clusters/hsc1021/) have right ascension motions near −2.12 mas/yr.
* [Counts](west_controls.csv) use 6 arcmin apertures, motion and parallax residuals below 2.5 in error units with intrinsic floors, tentative Gaia bias subtraction, and 3,618 overlapping comparison centres away from both groups. Bright means G < 18.5 and faint spans 18.5 to 20.5. The same bright stars selected the groups. The cones have broad astrometric prefilters and lose some faint stars with large errors.
* [Conditional shuffles](west_shuffle.csv) redistributed selection among positions in 1 mag G and 0.25 mag BP−RP bins. The quality variant also stratifies by parallax error in thirds of a factor of two. For either fixed motion window, the brightest sample peaks at 16 stars near 91779 and 13 near 35447 after excluding the first peak’s inner 30 arcmin. None of 2,000 draws per variant attained both counts. The two motion windows largely overlap. The peak separation rule was chosen after inspection and the shuffles omit the search over fields, scales and motions. **No global significance follows.** The faint peak locations shift away from the seeds. Even the unusual faint pair for the 35447 window misses both centres, illustrating the danger of selecting displaced peaks.
* [Pan-STARRS DR2](west_photometry.csv) gives tight g−i sequences against i. Of 5,000 local draws matched in G, 59 and 116 had equally small or smaller median absolute residuals. Restricting draws to the 20 closest available astrometric neighbours per magnitude pool gives 91 and 163. Gaia colour entered selection and correlates with Pan-STARRS colour. Gaia DR3 recovers 9 and 15 IDs respectively and shares observations with DR4.
* [Bootstrap differences](west_offsets.csv) for 35447 minus 91779 span +0.004 to +0.049 mas in parallax and −0.139 to −0.017 mas/yr in declination motion (central 95%, resampled stars only). Calibration errors and field contamination remain. The 37 arcmin separation alone gives no evidence of binding.
* [Crossmatches](west_cross.csv) include seven and one clean 2MASS AAA sources within one arcsec. Only one star, Gaia ID 413000279918923776, provides both APOGEE DR17 and [LAMOST DR12 medium-resolution spectroscopy](west_velocity.csv). The eight LAMOST rows include repeated bands and coadds from a single night. Its combined velocity near −89 km/s differs from APOGEE’s −66 km/s with 12.8 km/s visit scatter. Template effects or variability remain plausible. Neither group has a measured velocity consensus.

## Reproduction and credit

After the repository’s main fetch, run the following from the repository root. The first three commands rebuild the initial scan and can be skipped when using the frozen seed tables.

```sh
cd search
python prepare.py
python six_fields.py --recover
cd ..
python search/west_pipeline.py --fetch
```

Omit the directory changes too when skipping recovery. The optional pipeline includes the earlier close-pair audit. Omit `--fetch` for cached inputs. Query text is in [six_cones.py](six_cones.py), [six_vizier.py](six_vizier.py), [west.py](west.py) and [epochs.py](../cassiopeia/epochs.py). Raw records remain local.

Next priority is a blind search with the full detection procedure repeated on matched control fields and a comparison against alternative published centres. A reproducible independent confirmation and prior-work audit could support an authored discovery report with proposed catalogue labels. Personal naming would depend on community adoption. No designation has been requested.
