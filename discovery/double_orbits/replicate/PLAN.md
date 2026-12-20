# Prospective 3-to-2 screen in a second spectroscopic sample

Written 2026-12-20 UTC before the expanded ADQL query. This is a local analysis plan with a checksum, not external registration.

## Motivation and claim boundary

In the initial 29 double-orbit candidates, rows 0, 15 and 28 have P_long / P_short within 0.25% of 1.5. The pattern was noticed after inspecting periods. The first sample and this width are exploratory. A [2025 study of eclipsing systems](https://doi.org/10.1093/mnras/staf364) already investigated 3-to-2 clustering. [Tremaine's dynamics analysis](https://academic.oup.com/mnras/article/493/4/5583/5801038) gives stringent requirements for capture. Even if these values recur, two independent inner orbits in an extremely wide system with a near-commensurability do not establish dynamical resonance or binding.

## Fixed design

* Use the Gaia DR4 SB1/SB2 parent query below. Remove any source with multiple returned rows. Exclude **both endpoints of every pair within 180″ in the original 87,878-source search**, even if the pair failed its selection. This avoids reusing stars whose ratios may already have been seen. Every new pair must include at least one component outside the original parent. The catalog and instrument are shared, so this is a held-out sample of objects, not independent observations.
* Run the original unordered, three-dimensional space-velocity and separation screen unchanged. Keep 2–180″, at most 30,000 au, strict parallax discrepancy below three standard errors, and a conditional mass floor below eight solar masses. For a shared component retain only the pair with the lower mass floor, breaking ties by ordered decimal source strings. Keep separate numbers for all pairs passing and the disjoint set. Run 32 displaced-sky draws as an environment diagnostic.
* The primary count is the number of disjoint pairs with |(longer/shorter)/1.5 − 1| ≤ 0.0025 based on the reported point estimates. Hold the list of periods fixed, shuffle all endpoints into pairs 100,000 times with NumPy seed 362053 and report the number with at least the observed count, using the add-one rule. A one-sided fraction below 0.05 and at least two qualifying systems would warrant follow-up. Otherwise record failure to reproduce. If there are fewer than ten systems, explicitly report inadequate power whatever the count. Do not widen the window or pool the original sample into the main result.
* Secondary checks use the same window with both sources outside the original parent, the subset with mass floor below four, and pairs with both fractional period uncertainties below 0.002. Descriptive width checks at 0.1% and 1% are secondary. Test sensitivity to local stellar characteristics by regrouping nearest neighbors in parallax and G before random pairing. The presence or absence of candidates in these tests does not replace the primary count. Do not assign a calibration based on physics to these shuffle frequencies.
* Permutations cannot capture selection coupled through stellar age, alias structure or shared sky timing. For any positive individual matches check neighboring spectra, published identities, period errors, membership of known associations and distinct periods. No names or claims of first identification are attached.

## Parent filters

```sql
FROM gaiadr4.nss_two_body_orbit b JOIN gaiadr4.gaia_source g ON b.source_id=g.source_id
WHERE b.solution_type IN ('SB1','SB2') AND b.period BETWEEN 0.3 AND 1200
AND b.period_error>0 AND b.period_error<0.01*b.period AND b.rv_n_obs_primary>=12
AND b.semi_amplitude_primary>=5 AND b.center_of_mass_velocity_error>0
AND b.center_of_mass_velocity_error<5 AND g.parallax>0.35 AND g.parallax_over_error>=12
AND g.ruwe<2 AND g.pm>1 AND g.phot_g_mean_mag<15
```

The search uses the [published Gaia DR4 two-body orbit data](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_two_body_orbit.html) and the public ESA TAP service. No hand-selected substitutions are permitted in the primary calculation.
