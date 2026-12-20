# Puppis field sensitivity, 17 December 2026 UTC

Question | Can the two published-in-repo counts be reproduced, and does the zero count survive changing the comparison?

Evidence | Run `python discovery/field.py` from the repository root. The [cached field](../../doubles/cache/field_3033874742246494848.csv) and [target rows](../../triples/astrometry.csv) give 32 combinations of area, magnitude, motion, parallax calculation and sigma threshold. Exclude the target pair throughout.

Check | The original annulus yields 0/2,122 usable stars. The full cached field with the wider magnitude limit and the original wide-field cuts yields 2/4,332. These reproduce the [review](../../triples/review.csv) and [pair table](../../doubles/pairs.csv). Holding the original annulus, magnitude, motion and four-sigma cuts fixed while switching to the pair-weighted parallax with a 0.03 mas uncertainty allowance yields 2/2,122. One match differs from the two in the full-field three-sigma result.

Decision | The count ranges from 0 to 6 across different selections and denominators. A zero is sensitive to the parallax model. This diagnostic cannot assign a chance-alignment probability. It does not change the measured separation or motion of the two target stars.

Next | Check prior reports. When designing the matched controls, fix the parallax model in advance and report sensitivity to the alternative on the same sample.
