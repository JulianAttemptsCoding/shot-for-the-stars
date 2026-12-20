# Two systems worth following up after screening 2,400 binaries

17 December 2026 UTC · AI-assisted exploratory analysis · Free public data

**The best immediate target for velocity follow-up is TYC 8939-2139-1. The most interesting new configuration is around CD-77 721.** All stars are already cataloged. The question is whether the apparent associations are real and previously unreported. Neither priority nor gravitational binding has been established.

## TYC 8939-2139-1 · TIC 302857678

The 6.5975-day binary and its possible companion are 7.601 arcsec apart in Gaia DR4, about 5,342 au projected. The [2MASS table](checks/viz5248201103707836928.tsv) resolves two clean detections 7.635 arcsec apart. The two parallax measurements differ by 1.72 combined formal errors in DR4 and 0.44 in DR3. The older positions support two genuine sources. They do not show a curved orbit.

The outer velocity differs from the binary's center-of-mass estimate by −0.031 ± 1.355 km/s. The uncertainty overwhelms the apparent agreement. At an illustrative three solar masses and the projected separation, escape speed is 1.00 km/s. The observed tangential difference alone is 0.81 km/s, leaving only about 0.59 km/s for radial motion under that assumption. A larger true separation tightens the constraint. The [Gaia spectroscopy summary](checks/rvs.csv) reports 15 deblended transits and a 72.54 km/s robust range. Inspect individual epochs before using this velocity as evidence.

## CD-77 721 · TIC 406972660

The 2.2349-day binary has a possible companion 4.509 arcsec away, about 1,004 au projected. Its parallax differs by 1.31 formal errors. The faint source lacks a valid Gaia velocity and a separate match in the [2MASS cone](checks/viz5779382867667792128.tsv). Its blue plus red flux divided by G flux is 4.65, compared with 1.66 for the more distant star of similar G brightness. The companion is eight magnitudes fainter than the binary. Treat its color as suspect and seek independent resolved images.

**An additional lead** emerged beyond the original 18 arcsec search. Gaia DR4 `5779383451783347328` is 228.697 arcsec away, about 50,904 au in projection. The motion difference is 0.124 mas/yr and the parallax difference is 0.73 formal errors. At this distance the projected speed difference is about 0.13 km/s. The simple estimate ignores perspective across the field. At three solar masses the projected escape speed is only 0.32 km/s. A shared moving group, chance alignment or unbound co-motion remains possible.

Of seven sources in the [one-degree filtered query](checks/outer.csv), only these two neighbors pass both a 1.3 mas/yr motion cut and a four-error parallax cut relative to the binary. This was an exploratory follow-up. The distant star is outside the original priority cones. Check prior records around its own position before developing a multiple-system claim.

## What happened to all eleven leads

The [audit](audit.csv) preserves both IDs, coordinates, velocity errors, angular and physical separations, flags and earlier links. The table below identifies each field by the primary's Gaia DR4 source ID. A Gaia processing link warrants excluding a first-pairing claim even when the physical interpretation is unsettled.

| Primary | Arcsec | Projected au | First assessment and direction |
|---|---:|---:|---|
| 5248201103707836928 | 7.60 | 5,342 | TYC 8939-2139-1. Two clean infrared detections. Check the radial velocities individually. |
| 5779382867667792128 | 4.51 | 1,004 | CD-77 721. Resolve the faint source independently and investigate the wider neighbor. |
| 3470116803875125504 | 6.54 | 687 | Strong apparent velocity match, but WDSS 1231234−320432 already measures it back to 1911. Useful recovery control. |
| 5262119477804262528 | 5.92 | 2,624 | WDSS 0654218−734945 gives both components. Variable velocity and contaminated 2MASS photometry weaken physical inference. |
| 983987800768246144 | 3.94 | 1,321 | Gaia resolved pair. Secondary velocity varies strongly. Possible follow-up on blending, no first-pairing claim. |
| 111539269885525888 | 3.99 | 844 | Gaia resolved pair with close DR3 parallax agreement. A useful high-contrast detection control. |
| 3012905612388011392 | 3.35 | 1,121 | Gaia resolved pair with G = 19.33 secondary. Check completeness near the faint limit. |
| 3868147567976293760 | 4.15 | 679 | Gaia GBMS already links both to another source. Check component identities before inferring multiplicity. |
| 170384999063309440 | 3.34 | 664 | Gaia resolved pair. Incomplete DR3 comparison makes it useful for testing changes between releases. |
| 4482349542239586560 | 8.31 | 1,110 | GBMS link. DR3 parallax tension of 3.18 formal errors fell to 1.79 in DR4. Check astrometric systematics. |
| 3842271249011176576 | 2.43 | 602 | Gaia resolved pair and links to a third identifier. The nominal 0.055 km/s radial difference is smaller than its 0.95 km/s error. Check duplicate solutions. |

## Selection and quality checks

1. [Gaia DR4 TAP](https://gea.esac.esa.int/archive/) returned a capped, unordered 30,000-row set of short-period single-lined binaries. From outside the earlier search, retain 2,400 with precise systemic velocities, parallax above 1 mas and absolute Galactic latitude above 12°. The [frozen IDs and centers](primaries.csv) define the actual sample. This selection favors relatively nearby, bright systems.
2. [Frozen cuts](protocol.md) on 2,400 real and 2,400 displaced cones give the [following counts](counts.csv). Of 1,901 real neighbors and 1,491 comparison neighbors, 795 and 661 pass quality cuts. The broader screen retains 189 versus zero, the preferred screen 148 versus zero. Adding a 0.03 mas parallax allowance changes these to 199 and 171 real matches. The [full match table](matches.csv) includes ten sensitivity-only broad matches. Offset fields lack the central star's glare. These controls do not yield individual probabilities.
3. Remove fields near the [WDS](https://www.astro.gsu.edu/wds/) or matching the [5 kpc catalog](https://zenodo.org/records/17957444) by component ID or proximity. Eleven remain. Two known pairs were recovered in both [VizieR WDS](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=B/wds/wds) and [El-Badry et al.](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/MNRAS/506/2269/catalog) controls. None of the eleven has a returned entry in those 35 arcsec cones. The June 2026 [Multiple Star Catalog](http://www.ctio.noirlab.edu/~atokovin/stars/) returns Castor and no field within 120 arcsec of these primaries.
4. Match unordered IDs in six Gaia tables. Five have resolved-pair links and two more have GBMS links. Check the remaining four in the [WDS Supplement](https://www.astro.gsu.edu/wds/Supplement/wdss_summ.txt). Two [matches](wdss.csv) were confirmed by separation and component coordinates, including a changed DR2 identifier. The two remaining fields also have [SIMBAD](https://simbad.harvard.edu/simbad/) entries for previously known spectroscopic binaries. Their [individual](checks/simbad_east.txt) [bibliographies](checks/simbad_south.txt) are starting points for further review. An empty pairing search cannot establish priority.

## Reproduce

From the repository root use Python with NumPy, pandas, SciPy, Astropy and requests. Run `python discovery/wide/audit.py` and `python discovery/wide/context.py`. The audit uses the existing public MSC cache. If absent, run `python doubles/msc2026.py` first. The [compressed neighbor table](neighbors.csv.gz) allows recalculation of all selection counts offline. The original Gaia response order may change.

To refresh missing inputs use [fetch.py](fetch.py), [screen.py](screen.py), [links.py](links.py), [supplement.py](supplement.py) and [context.py](context.py) with `--fetch` on the last command only. The full scan requires the four cached WDS files from [the earlier workflow](../../triples/screen.py) and the 5 kpc FITS file from [index5.py](../../triples/index5.py). The [Puppis test](prior.py) is separate. Keep release dates and snapshots together. Do not mix new catalog responses into the frozen analysis.

Credit to ESA and Gaia DPAC, CDS VizieR and SIMBAD, USNO WDS, the 2MASS project and the cited catalog authors. No official discovery designation has been requested or assigned.
