Question | Does the 6.8841 d, K ≈ 299 km/s fit for Gaia 2057684098122582656 hold across the published velocities? Check the counts at each quality cut. A fit limited to a small subset, poor predictions for other valid epochs, or strong competing periods would undercut reliance on the 17.68 solar mass function.

Evidence | Reproduced the DR4 fit on exactly 14 transits. Of 54 published transits, three lack velocities (reason 2048). Of 51 numerical velocities, 11 fail the outlier validity check (512). Another 23 valid velocities have outlier_status=1. Of the remaining 17, three have deblending/reblending bits 55 or 56 and the star is faint enough for their exclusion (G_RVS=12.7764). Applying each exclusion once leaves 14. The 10 blended numerical measurements overlap several cuts. See the [epoch flags](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html) and [SB1 cleaning rules](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_spectroSB1/ssec_cu4nss_spectroSB1_cleaning.html).

Check | The published orbit predicts the 14 retained velocities with χ²=6.400345 (archive objective 6.4003444). A weighted constant gives 327.08. A bounded search of 20 separated sinusoid peaks from 1 to 100 days with four starting orientations per peak also recovered 6.88410 d as the best local Kepler fit. A competing 1.32405 d fit reached the chosen eccentricity ceiling of 0.8 with χ²=7.34. Even tightening the ceiling to 0.6 gave a 1.32408428 d example with χ²=8.095 and f=1.848 solar masses, independently verified with a bracketed Kepler solver. These are competing mathematical fits on the same selected points. No physical viability or false-alarm inference follows from this search.

Decision | Downgrade the extreme mass lead. The published K=299.2 ± 46.7 km/s and f=17.68 solar masses depend heavily on transit 88816132056044832 (359.93 ± 22.28 km/s, next highest retained value 79.93). Omitting it and locally refitting gives K=216.5 and f=7.04. Deleting any other single transit gives K=289.9–355.3. On all 40 valid velocities the original orbit gives χ²=551.75 versus 466.11 for a constant. The additional 26 were filtered for quality and cannot serve as unbiased validation. No secure alternative period, companion classification or discovery claim.

Next | Check independent public photometry at 6.88410 and 1.32408 days and their first harmonics, including pixel localization and time-sampling controls. A photometric null cannot decide between these orbits. Independent precise velocities would be more decisive.

## Reproduction

Run `python discovery/wide/mass_epochs.py` from the root. The three inputs in `discovery/wide/checks/` use the suffix `_2057684098122582656.csv`. The epochs file uses [ESA RVS range reads](https://cdn.gea.esac.esa.int/Gaia/gdr4/Spectroscopy/RvsEpochParametersSingle/) from region 32101, sector 001, file 001, zero-based row group 1. The script converts the BJD offset to J2017.5 by subtracting 2739.375 days. Regenerate the orbit and light rows using [ESA TAP](https://gea.esac.esa.int/tap-server/tap/sync) with CSV output.

```sql
SELECT source_id,period,t_periastron,arg_periastron,eccentricity,semi_amplitude_primary,center_of_mass_velocity,rv_n_obs_primary,rv_n_good_obs_primary,obj_func_value FROM gaiadr4.nss_two_body_orbit WHERE source_id=2057684098122582656

SELECT source_id,grvs_mag,astrometric_excess_noise,ref_epoch FROM gaiadr4.gaia_source WHERE source_id=2057684098122582656
```

The 15 existing discovery tests passed with `python -m unittest discover -s discovery -v`. The new numerical checks run directly in the audit script.
