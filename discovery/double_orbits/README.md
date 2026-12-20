# Two orbits in the same part of the sky

**29 candidate systems** pass the main screen. Two more pass only the looser thresholds. The 87,878 unique sources comprise 83,706 SB1 and 4,172 SB2 solutions. Of 1,145 neighboring pairs, 186 met the separation cuts and 46 of those also passed parallax agreement. Six of the 29 involve a target of an earlier project search. None of the 31 pairs or their 62 entries matches a source in the comparison set of 925 astrometric pairs. This is an initial list for follow-up, with no new designation assigned.

The 128 displaced skies produced six nominal matches in total (0.047 per sky), seven under looser criteria. This supports an excess of nearby sources with compatible motion. It is not a probability that an individual quadruple is real. The independent angular check found the same 1,145 pairs to better than 0.000001 arcsecond.

[Candidate table](compared.csv) · [Raw search criteria and archive receipt](input.json) · [Controls](controls.csv) · [Independent check](qa.json)

## What was searched

The [ESA Gaia DR4 orbit table](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_two_body_orbit.html) supplies the two spectroscopic solutions. The [main catalog](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html) supplies positions, proper motions and parallaxes. An SB1 has a measured orbit of one set of spectral lines. An SB2 has two. A pair of such sources could be four stars. The interpretation depends on both solutions being real, independent and physically associated.

The fixed search used plain SB1 and SB2 models, 0.3–1,200 day periods with reported fractional uncertainty under 0.2%, at least 15 primary observations, amplitude at least 7 km/s, positive systemic velocity error below 3 km/s, parallax above 0.55 mas at signal-to-noise of at least 20, RUWE below 1.5, total proper motion above 3 mas/year and G brighter than 14.5. This omits many classes of genuine multiples. The ESA anonymous query hit its time limit, so the same search was made in disjoint intervals of source number. Source numbers remain decimal strings.

Pairs had to lie between 2 and 180 arcseconds and within 30,000 projected au, and to agree in parallax to within three combined formal standard errors. At the mean parallax, each star's space motion uses its own line of sight and tangential basis. The projected separation times the squared three-dimensional velocity difference divided by 1,774.26 is a lower bound in solar masses for a bound system **under the common-distance and measured-motion assumptions**. We kept nominal values below eight. A sensitivity list allows a 0.03 mas pair error floor and twelve solar masses. These are screening thresholds, not measurements of the system masses. Inner orbital motion, different instrument offsets, unresolved spectral overlap and poor fits can bias the inferred velocities.

## Checks and limits

Each of 128 displaced skies shifted one member of each unordered pair by 12–30 arcminutes in a random direction and reused the real velocities. These controls test local projection accidents. They will not catch absorption lines leaking into both spectra, common moving groups, or modeling problems. A synthetic pair straddling zero right ascension passed while the high-velocity and different-distance impostors failed. A separate Astropy spherical search had to reproduce the complete neighbor list and separations.

[Islam's 2026 preprint](https://arxiv.org/abs/2612.21015) uses astrometry for the inner orbits. Cross-checks use the exact source numbers of the [925-pair public release](https://zenodo.org/records/25134536). Its selection differs from this one. Absence from a single list cannot establish discovery or priority.

## Replay

From this folder run `python combine.py` to fetch missing public regions or reassemble the cached ones, `python pairs.py`, then `python verify.py`. The last two scripts work from the combined input and the public comparison ZIP. Dependencies are requests, pandas, NumPy, SciPy and Astropy. The two existing project target lists supply the optional prior-search flag. The SHA-256 checks identify the exact data snapshot. The code does not run anything inside the downloaded ZIP.
