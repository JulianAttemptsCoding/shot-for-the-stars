SELECT n.source_id, n.solution_type, n.period, n.period_error, n.eccentricity, n.eccentricity_error, n.arg_periastron, n.arg_periastron_error,
 n.t_periastron, n.t_periastron_error, n.semi_amplitude_primary, n.semi_amplitude_primary_error, n.center_of_mass_velocity, n.significance, n.correlations,
 n.gof, n.flags, n.efficiency, n.conf_spectro_period, n.bootstrap_probability, n.n_significant_periods, n.highest_peaks_ratio, n.largest_gap_in_phase,
 n.f_statistics, n.rv_n_good_obs_primary, n.rv_n_obs_primary, g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp, g.parallax, g.ruwe, g.vbroad, g.vbroad_error,
 g.vbroad_nb_transits, g.vbroad_origin, g.grvs_mag, g.rvs_spec_sig_to_noise, g.rv_expected_sig_to_noise, g.radial_velocity, g.radial_velocity_error, g.rv_nb_transits,
 g.rv_renormalised_gof, g.fraction_double_lined, g.phot_variable_flag, g.phot_variable_best_class, g.teff, g.logg, g.ebpminrp,
 a.mass_flame, a.radius_flame, a.lum_flame, r.rv_template_vsini, r.rv_template_teff, r.rv_mean_of_errors_robust, r.rv_amplitude_robust, r.rv_std_dev_robust,
 r.rv_chisq_pvalue, r.vbroad_std_dev, r.vbroad_is_valid
FROM gaiadr4.nss_two_body_orbit AS n
JOIN gaiadr4.gaia_source AS g ON g.source_id = n.source_id
LEFT JOIN gaiadr4.ap_xp AS a ON a.source_id = n.source_id
LEFT JOIN gaiadr4.all_source_rvs AS r ON r.source_id = n.source_id
WHERE n.period BETWEEN {P1} AND {P2} AND n.significance > {SIG} AND g.phot_g_mean_mag < 13.5 AND g.bp_rp BETWEEN 0.4 AND 1.6 AND g.parallax > 1
 AND n.solution_type IN ('SB1', 'AstroSpectroSB1', 'SB1ScanAngleK1')
