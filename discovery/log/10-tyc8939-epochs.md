Question | Is the apparent radial-velocity agreement between TYC 8939-2139-1 and Gaia 5248201030692192896 stable to removing deblended and outlying transits? Compare separate sample estimates and uncertainties to the radial speed allowed at the projected separation. A robust discrepancy could disfavor binding, while imprecision alone cannot establish it.

Evidence | Of 42 [epoch rows](../wide/checks/epochs_5248201030692192896.csv), one has no velocity (2048) and seven numerical velocities are invalid (512). Of 41 numerical measurements, 15 have deblending bit 56 set and none have reblending bit 55. Of 34 valid measurements, 11 are deblended, leaving 23 clean with outlier status zero. No SB2 or emission-line flags were set. The published 72.544 km/s range is sensitive to two problematic endpoints. Transit 41621550678430621 has an invalid −27.224 ± 22.554 km/s velocity and transit 114788276496167513 has a valid but deblended +45.320 ± 12.283 km/s velocity.

Check | Removing only the RV outlier bit from the numerical sample reproduces the [catalog statistics](../wide/checks/rvstats_5248201030692192896.csv) with 38 measurements, median 2.9498 km/s, range 72.544 km/s and constant-velocity p = 0.4260. That sample includes four invalid measurements. The source uses Gaia method 2, which combines cross-correlation functions. The catalog velocity of 3.802 ± 1.303 km/s is therefore a different estimator from these [inverse-variance means](../wide/tyc_velocity.csv).

| Epoch selection | Count | Mean ± formal error (km/s) | Difference from inner systemic velocity (km/s) |
|---|---:|---:|---:|
| All valid | 34 | 4.034 ± 1.216 | +0.202 ± 1.271 |
| Valid without the deblended maximum | 33 | 3.626 ± 1.222 | −0.206 ± 1.277 |
| Valid deblended only | 11 | 2.784 ± 2.203 | −1.048 ± 2.234 |
| Clean | 23 | 4.582 ± 1.458 | +0.750 ± 1.504 |

Decision | Retain as an unresolved candidate. The clean mean spans 4.060–4.954 km/s when omitting each transit in turn. The [inner binary](../wide/audit.csv) has γ = 3.832 ± 0.371 km/s. The approximate clean 95% interval for the difference is −2.20 to +3.70 km/s assuming independent Gaussian errors. It includes zero and speeds too high for binding. At 5,342 au and transverse speed 0.807 km/s the maximum absolute radial differences are 0.114, 0.587 and 0.823 km/s for total masses of 2, 3 and 4 solar masses. Using the nominal clean difference raises the minimum mass from 1.96 to 3.65 solar masses, but the uncertainty precludes a mass inference. The three-solar-mass case allows at most 8,173 au true separation even at equal radial velocities. These are conditional limits, ignoring proper-motion errors, systematics and unresolved orbital motion.

Next | Check public spectroscopic catalogs for independent velocities with spatial resolution sufficient for this 7.60″ pair. A combined uncertainty below 0.3 km/s would help distinguish the three-solar-mass limit. This also requires improving the current 0.371 km/s inner systemic error. Reject shared-aperture measurements as independent evidence.

## Reproduction

Run `python discovery/wide/tyc_epochs.py` and `python -m unittest discover -s discovery -v` from the project root. The audit and 17 tests passed. The [ESA public epoch archive](https://cdn.gea.esac.esa.int/Gaia/gdr4/Spectroscopy/RvsEpochParametersSingle/) was accessed by HTTP range reads of region 90122, sector 001, file 001, row group 0. The temporary reader cache is isolated from the doubles project. For the extra [ESA TAP](https://gea.esac.esa.int/tap-server/tap/sync) summary select the CSV header fields from gaiadr4.all_source_rvs where source_id=5248201030692192896. See the official [epoch flags](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html) and [multi-transit methods](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_rvs.html).
