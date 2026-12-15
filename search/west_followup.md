# Do the two peaks belong to a larger population?

**A wider excess survives masking both centres.** Confidence is moderate that there is spatial structure in the selected Gaia stars. Confidence is low that this defines one previously uncatalogued association. The colours of the faint stars and the changing result across sky quadrants are important counterevidence.

![Star positions and Gaia colour–magnitude diagram](west_map.png)

## Repeating the discovery scan

[Replaying the search](west_replay.csv) recovered the 13 original selections across six fields and three scales, including repeated detections. We kept astrometry, photometry and UCC flags together and reassigned sky positions within bins of 1 mag in G and one third of a magnitude in BP−RP. Ten trials per field also constrained the shuffle to roughly one-degree cells. Ten more per field allowed the whole field. In each trial the algorithm chose new centres, suppressed nearby repeats within scale, and reapplied the count, colour and catalogue cuts.

We scored disjoint pairs separated by 0.30–0.80 degrees with motion vectors within 0.15 mas/yr and parallaxes within 0.05 mas, using the lower contrast score. We also allowed 1.5 degrees, 0.30 mas/yr and 0.10 mas. The observed pair scored 5.209. Two local replays produced qualifying pairs, both in the same field and both below 4. No shuffled pair reached 5.209 under either rule. **Seven of 20 complete six-field replays** produced at least one single detection that strong. The pair thresholds came from these data. The limited number of complete replays, earlier searches and genuine sky structure erased by shuffling prevent a global false-alarm estimate.

[Gaia DR3](west_repeat.csv) recovers 13 and 16 bright stars within 6 arcmin versus control averages of 4.77 and 5.19. DR3 shares measurements with DR4. With the broader union of original selections removed by position, the corresponding DR4 counts drop to two stars at each peak. The individual faint peaks away from the original centres depend strongly on the error cut and have weak DR3 support.

## Looking beyond the centres

We queried a 2.4-degree cone about (20.44°, +57.34°) and examined its inner 24 arcmin, excluding 8 arcmin around both seeds. We subtracted the tentative parallax bias and measured offsets from 0.335 mas and (−1.15, −1.14) mas/yr. A comparison population at motion offsets of 0.22–0.36 mas/yr, with the same parallax cut, tracks sky density. [Counts](west_annuli.csv) use that population to scale the 0.8–2.4 degree background.

| Selection | Motion radius in mas/yr | Parallax tolerance in mas | Stars | Expected |
|---|---:|---:|---:|---:|
| G < 18.5 | 0.10 | 0.08 | 22 | 5.43 |
| G ≥ 18.5 and < 20.5 | 0.16 | 0.16 | 50 | 24.03 |

* Neither count was equalled by any of [4,104 displaced apertures](west_displaced.csv) with matching holes. These apertures overlap extensively. The windows above highlight favourable results among several widths. With the narrow bright-star window applied to faint stars the excess falls to 8 versus 5.59. With 12 arcmin masks the highlighted selections still give 17 and 43 stars.
* [Removing all earlier candidates](west_quadrants.csv) drops one bright star from the larger-scale selection. Using a closer 0.45–0.8 degree control annulus gives 21 versus 8.49 bright and 50 versus 23.81 faint. Omitting the northeast quadrant weakens this to 9 versus 4.89 and 29 versus 17.16. DR3 shows a smaller excess, with nominal one-sided probabilities around 0.06 for each sample before quadrant removal.
* [Gaia colour residuals](west_sequence.csv) relative to a line fitted only to the original 26 stars are smaller for bright candidates than distant controls. The faint residuals are larger than expected. A linear extrapolation may miss a curved sequence. [Pan-STARRS](west_pan.csv) also favours the bright candidates. For i and z, 99 of 10,000 comparison samples matched or beat their median absolute residual, rising to 1,257 for faint stars. Draws use replacement from nearby stars of similar brightness and astrometry. Survey colours are correlated.
* The [72 selected stars](west_between.csv) have [no membership matches](west_between_audit.csv) in the UCC snapshot, ten VizieR tables or the 486-group file by the tested criteria. The nearest of [178 additional published centres](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/AJ/171/24) is Dias 105, over 2.27 degrees from either seed. Coverage and earlier designations remain uncertain.

## Decision

Treat the peaks and intervening stars as a single research question. A spatially extended young population, overlapping unrelated groups and structure in the Galactic field all remain plausible. A common age and distance after allowing for extinction, and velocities for multiple stars, would materially improve the case. Only an independently verified result with a documented priority search could support a proposed catalogue label in an authored report. Personal naming remains uncertain.

## Reproduce

After [recovering the six fields and running the western pipeline](west.md), run these commands from the search directory. The replay uses four worker processes. The map requires Matplotlib.

```sh
python west_replay.py
python west_repeat.py
python west_annuli.py
python west_between.py
python west_pan.py
python west_quadrants.py
python west_map.py
```

[Gaia DR3 and VizieR queries](west_extra.py), [the wider ESA query](west_region.py) and [the MAST query](west_pan.py) cache inputs locally. The first two commands also accept a directory containing previously downloaded row groups as the first argument. The replay accepts the number of alternating local and field shuffles as a second argument, defaulting to 20.

The [physical follow-up](west_physics.md) tests a common distance without preselecting stars by parallax and examines the colours and velocities of a 42-star shortlist.
