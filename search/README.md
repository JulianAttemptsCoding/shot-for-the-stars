# How the field was selected

The discovery scan covered 1,093,773 filtered records in eleven Gaia DR4 Parquet row groups. Each file is a separate region. The patch numbers are approximate directions used to find the files, not the stars’ exact Galactic longitudes. The smaller Auriga recovery example uses the inputs downloaded by fetch.py at the repository root.

## Survey control

Run `python summary.py` here to aggregate the saved per-centre lists. Trial zero is the original sky. Each of 15 additional trials per region shuffled positions within randomly shifted 0.7° cells, keeping each star’s proper motions and parallax together. We retained centres with at least 12 stars including the centre in the inner five-dimensional sphere. Column n counts the inner sphere of radius 1.42 and b the larger sphere of radius 3.3. These are counts per star, so several centres can correspond to one group.

With at least 14 inner and at most 60 outer stars, four centres passed in the real data. Two are part of the Auriga group. The shuffled trials averaged 1.2 and reached eight. At 14 and 75, six passed compared with an average of 6.2. Many shuffled peaks came from the same rich field near FSR 0905. The cutoffs were explored after discovery, the experiment retains real motion concentrations, and it tests one scale without the full recentering and catalogue selection. It gives no survey-wide false-alarm probability.

## Optional full rerun

First run fetch.py from the repository root. Then use this directory as the working directory. The following commands request public data from the ESA Gaia CDN and can require several hundred MB of downloads and several minutes. They write under dr4 and groups.

1. Run `python prepare.py`, then `python streamg.py` for the discovery patch.
2. Run `python bulkgrid.py` for the other ten patches. Verify all ten raw CSV files exist. Network errors are logged per patch. Repeat after a transient error.
3. Run `python density.py` then `python zrank.py` to build the candidate list, and `python nullsky.py` to regenerate the shuffle results in groups. The frozen summary reads the checked-in lists in the current directory. Run a copy of summary.py inside groups to summarize a new run.

The three scales in density.py use positions in degrees, proper motions in mas/yr and parallaxes in mas. The concentration ranking in zrank.py is an exploratory score using a nominal 5% inner fraction, not a calibrated significance. The search includes incompletely sampled edges and multiple trials. A sky match alone is insufficient for novelty screening. See the [local methods](../auriga/METHODS.md) for the checks on the leading field.

## Four additional sky fields

A separate [scan](extra_fields.csv) used another 311,865 filtered rows in four DR4 row groups with the Cassiopeia selection. Of 14 detections, five had a magnitude-colour rank correlation above 0.6. Three substantially overlap UBC 1530 or Teutsch 312. The remaining two each had only seven stars in the original selection. [Fresh cone checks](extra_followup.csv) show six fainter matches versus 9.12 expected for 70721 and 14 versus 13.32 for 95463 inside 18 arcmin using a 0.15 mas/yr floor. These do not provide strong follow-up leads.

The test uses the search centres and raw motions from clscan.py with a 2.5 error cut on radial proper-motion residual and absolute parallax residual. Floors are 0.05 or 0.15 mas/yr and 0.04 mas. The fainter interval is 18.5 to 20.5 in G. Comparison counts use the area-scaled 30 to 60 arcmin annulus in the same prefiltered queries. After the repository fetch, run python prepare.py and python extra_fields.py --recover in the search directory to repeat the original downloads, detection and membership comparisons. The default check reuses the frozen detection list and recomputes the follow-up counts.

The [six-field extension](west.md) examines two western concentrations and provides a separate validation command.
