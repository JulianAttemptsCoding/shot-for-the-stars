# Cassiopeia • Independent time series and the shape of the group

**Decision** — Keep the wider stellar concentration as a candidate. The evidence for two distinct clusters depends heavily on the original bright stars. We independently recovered a clear stellar period, but Gaia had already recorded the frequency. Neither result justifies a personal designation.

## A signal that survives three filters

![Phase curves for the periodic star in ZTF green, near-infrared and red light](west_light.png)

Gaia DR4 **413410359093019520** lies in the western peak. A search through [ZTF light curves](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html) recovered a period near 3.392 days independently in green and red light. The red-band fit gives 3.39218 days. Gaia’s [variability classifier features](west_frequency.csv) already contain a frequency corresponding to 3.39171 days. There is no priority claim for the variability or period.

| ZTF band | Usable observations | Fitted semiamplitude at red period | Phase in cycles |
|---|---:|---:|---:|
| g | 613 | 0.0197 mag | −0.231 |
| r | 951 | 0.0219 mag | −0.238 |
| i | 85 | 0.0179 mag | −0.239 |

* We queried 42 positions, obtained 41 usable time series and ran [blind searches](west_periods.csv) in g and r over 0.04–6 cycles per day. Each search used separate object baselines, a 0.01 mag uncertainty floor and a second pass subtracting common exposure residuals. Removing narrow intervals around daily harmonics reduces cadence artefacts. Quoted false-alarm estimates assume independent noise and omit the full selection process.
* The [red-band fits](west_alias.csv) favour this period over the tested daily aliases, half and double periods. A [second harmonic](west_harmonics.csv) improves the red fit, with weaker effects in g and i. Yearly phase changes and the sparse older Pan-STARRS data limit interpretation. The 46 clean Pan-STARRS points give a semiamplitude of only 0.007 mag at the ZTF period. A rotating spotted star is possible. The variability mechanism remains unresolved.
* The closest Gaia neighbour lies 6.9 arcsec away. No [other resolved ZTF object](west_blend.csv) in the 12.6 arcsec search with at least 40 clean detections has power above 0.027 at the adopted period. Red-band power for the target exceeds 0.17. Fainter unresolved neighbours remain possible.

## Population checks

**Rotation and ages.** Eight of 42 stars have Gaia rotation entries, seven have reported periods and five have sub-day periods supported by multiple segments. In [20,000 draws per matching scheme](west_rotation_controls.csv), 2,575 to 6,804 control draws also produced at least five such stars. The rotation data provide weak evidence for shared youth. The [FLAME ages and flags](west_activity.csv) span a wide range and depend on stellar models. We retained the invalidity flags on supplemental radial velocities and excluded them from physical conclusions.

**Prior work.** [Gaia neighbourhood links](west_links.csv) provide a probable DR3 counterpart for 40 stars, including one changed identifier. None of the 45 possible DR3 links hit the UCC membership snapshot. We queried [12 additional cluster and association catalogues and four variability catalogues](west_lit_counts.csv) at [VizieR](https://vizier.cds.unistra.fr/) within 32 arcmin. Only two cluster catalogues returned coordinate rows, including HSC 1021 stars. No cluster record matched the shortlist within 2 arcsec. Three stars already appear in both VSX and the Gaia DR3 classification table [under these identifiers](west_lit_matches.csv). The 3.392-day star was absent from those four variability tables. Its DR4 feature entry shows why a negative catalogue screen cannot establish novelty.

**One population or two?** We compared [spatial likelihoods](west_shape.csv) within 45 arcmin, allowing a field component plus either one elongated Gaussian centred between the peaks or two equal circular Gaussians at the peaks. We varied the motion radius, parallax filter and field density, including a smoothed control from an adjacent proper-motion range. The widths were chosen using bright stars. We then retained the widths and refitted the excess fraction in each test sample.

| Sample | Median log likelihood advantage of two circular peaks over one elongated population |
|---|---:|
| All bright stars | +6.47 |
| Bright stars after removing the four initial selections | −4.22 |
| Fainter stars | −3.26 |

The fainter sample favours the transferred single elongated shape for all 12 settings. Refitting widths separately reduces the median difference to +0.07. Two elongated components can also resemble one broad structure. The longest single-component scale reaches the search boundary in some fits. These are descriptive comparisons at selected locations. They cannot establish separate bound systems.

## Reproduce

After the [physical follow-up](west_physics.md), run the following from the search directory. The downloads use ESA Gaia TAP, VizieR, IRSA ZTF and MAST Pan-STARRS. Archive updates can change results. Only compact derived tables and plots are included.

```sh
python west_aux.py
python west_literature.py
python west_catalogues.py
python west_activity.py
python west_ztf.py
python west_periods.py
python west_target.py
python west_confirm.py
python west_light.py
python west_shape.py
```

The remaining opportunity for credit lies in establishing whether the wider population is distinct from previously mapped Galactic structure. Accurate velocities across the field and a search for continuity beyond the original cone would help. An authored discovery report could propose a catalogue label if the object survives those checks. Adoption is uncertain.

The [HSC 1001 comparison](west_corridor.md) tests whether the Cassiopeia population connects to a known cluster.
