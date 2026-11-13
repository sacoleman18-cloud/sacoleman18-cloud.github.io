# Diagnostic: compare posterior mean, geometric mean, and median LGCP intensity.
# Run after 04_SSM_fit_v2.R has saved its fitted model and posterior output.

# ==========================================================
# Packages and saved model inputs
# ==========================================================
required_packages_jc <- c("sf", "ggplot2", "fmesher", "inlabru", "here")
missing_packages_jc <- required_packages_jc[
	!vapply(required_packages_jc, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages_jc) > 0L) {
	stop(
		"Install the required packages before running this check: ",
		paste(missing_packages_jc, collapse = ", ")
	)
}

here::i_am("R scripts/06_jensen_check.R")
mesh_bundle_path_jc <- here::here(
	"rds",
	"victoria_coha_spatial_distribution_ssm_mesh.rds"
)
fit_output_path_jc <- here::here(
	"rds",
	"victoria_coha_ssm_delta_predictions_v2.rds"
)
mesh_bundle_jc <- readRDS(mesh_bundle_path_jc)
fit_output_jc <- readRDS(fit_output_path_jc)

if (is.null(fit_output_jc$fit_v2)) {
	stop("The saved v2 output does not contain fit_v2; rerun 02_model_fit.R.")
}

mesh_jc <- mesh_bundle_jc$ssm_mesh
study_boundary_jc <- mesh_bundle_jc$study_boundary
study_crs_jc <- sf::st_crs(mesh_bundle_jc$crs_study_area)
fmesher::fm_crs(mesh_jc) <- study_crs_jc
fit_v2_jc <- fit_output_jc$fit_v2
sex_counts_jc <- mesh_bundle_jc$ssm_sex_counts
observed_male_jc <- sum(sex_counts_jc$male_count)
observed_female_jc <- sum(sex_counts_jc$female_count)

cat("Observed male/female events:", observed_male_jc, "/", observed_female_jc, "\n")

# ==========================================================
# Posterior predictions on the saved mesh integration points
# ==========================================================
integration_points_jc <- fmesher::fm_int(
	mesh_jc,
	samplers = study_boundary_jc,
	format = "sf"
)
integration_points_jc <- sf::st_set_crs(integration_points_jc, study_crs_jc)
area_weights_jc <- integration_points_jc$weight
study_area_m2_jc <- sum(area_weights_jc)

# Predict both linear predictors and their exponentials from the same joint
# posterior samples. The linear-predictor means, SDs, and medians are therefore
# paired with the corresponding intensity summaries at each integration point.
posterior_predictions_jc <- inlabru::predict(
	fit_v2_jc,
	newdata = integration_points_jc,
	formula = ~data.frame(
		linpred_male_jc = mu_v2 + rho_v2 / 2 + w_shared_v2 + delta_v2 / 2,
		linpred_female_jc = mu_v2 - rho_v2 / 2 + w_shared_v2 - delta_v2 / 2,
		intensity_male_jc = exp(mu_v2 + rho_v2 / 2 + w_shared_v2 + delta_v2 / 2),
		intensity_female_jc = exp(mu_v2 - rho_v2 / 2 + w_shared_v2 - delta_v2 / 2)
	),
	n.samples = 1000,
	seed = 20261105
)

required_prediction_fields_jc <- c(
	"mean", "sd", "q0.5"
)
for (field_jc in c("linpred_male_jc", "linpred_female_jc",
	"intensity_male_jc", "intensity_female_jc")) {
	if (is.null(posterior_predictions_jc[[field_jc]])) {
		stop("Missing posterior predictions for ", field_jc, ".")
	}
	missing_summaries_jc <- setdiff(
		required_prediction_fields_jc,
		names(posterior_predictions_jc[[field_jc]])
	)
	if (length(missing_summaries_jc) > 0L) {
		stop(
			"Posterior predictions for ", field_jc,
			" lack summary field(s): ",
			paste(missing_summaries_jc, collapse = ", ")
		)
	}
}

# ==========================================================
# Three count summaries for each sex
# ==========================================================
# exp(E[eta]) is the Jensen-free geometric-mean intensity. E[exp(eta)] is the
# posterior mean intensity and the posterior expected event rate. The
# pointwise posterior median of exp(eta) is robust to a few large draws.
summarize_sex_counts_jc <- function(sex_jc, observed_jc, linpred_jc, intensity_jc) {
	counts_jc <- c(
		exp_of_mean_linear_predictor = sum(
			area_weights_jc * exp(linpred_jc$mean)
		),
		posterior_mean_intensity = sum(
			area_weights_jc * intensity_jc$mean
		),
		posterior_median_intensity = sum(
			area_weights_jc * intensity_jc$q0.5
		)
	)
	data.frame(
		sex = sex_jc,
		summary = names(counts_jc),
		observed = observed_jc,
		fitted = unname(counts_jc),
		fitted_percent_of_observed = 100 * unname(counts_jc) / observed_jc,
		row.names = NULL
	)
}

count_comparison_jc <- rbind(
	summarize_sex_counts_jc(
		"Male",
		observed_male_jc,
		posterior_predictions_jc$linpred_male_jc,
		posterior_predictions_jc$intensity_male_jc
	),
	summarize_sex_counts_jc(
		"Female",
		observed_female_jc,
		posterior_predictions_jc$linpred_female_jc,
		posterior_predictions_jc$intensity_female_jc
	)
)
cat("\nIntegrated fitted counts by intensity summary:\n")
print(count_comparison_jc, row.names = FALSE, digits = 6)

# ==========================================================
# Spatial Jensen inflation and variance relationship
# ==========================================================
inflation_ratio_jc <- posterior_predictions_jc$intensity_male_jc$mean /
	exp(posterior_predictions_jc$linpred_male_jc$mean)
inflation_ratio_jc[!is.finite(inflation_ratio_jc)] <- NA_real_
area_weighted_mean_inflation_jc <- stats::weighted.mean(
	inflation_ratio_jc,
	w = area_weights_jc,
	na.rm = TRUE
)
linpred_sd_male_jc <- posterior_predictions_jc$linpred_male_jc$sd
valid_correlation_rows_jc <- is.finite(inflation_ratio_jc) &
	is.finite(linpred_sd_male_jc)
if (sum(valid_correlation_rows_jc) < 2L) {
	stop("Too few finite locations to calculate the inflation/SD correlation.")
}
inflation_sd_correlation_jc <- stats::cor(
	inflation_ratio_jc[valid_correlation_rows_jc],
	linpred_sd_male_jc[valid_correlation_rows_jc]
)
cat(
	"\nArea-weighted mean male inflation ratio E[exp(eta)] / exp(E[eta]):",
	area_weighted_mean_inflation_jc, "\n"
)
cat(
	"Correlation of male inflation ratio with posterior SD of linear predictor:",
	inflation_sd_correlation_jc, "\n"
)

integration_points_jc$inflation_ratio_jc <- inflation_ratio_jc
observation_locations_jc <- sf::st_as_sf(
	sex_counts_jc,
	coords = c("easting", "northing"),
	crs = study_crs_jc
)
jensen_inflation_map_jc <- ggplot2::ggplot() +
	ggplot2::geom_sf(
		data = integration_points_jc,
		ggplot2::aes(color = inflation_ratio_jc),
		size = 1.2
	) +
	ggplot2::geom_sf(
		data = study_boundary_jc,
		fill = NA,
		color = "black",
		linewidth = 0.5
	) +
	ggplot2::geom_sf(
		data = observation_locations_jc,
		color = "black",
		size = 0.35,
		alpha = 0.35
	) +
	ggplot2::scale_color_gradient(
		low = "#fff7bc",
		high = "#d7301f",
		trans = "log10",
		name = "E[exp(eta)] / exp(E[eta])",
		na.value = "transparent"
	) +
	ggplot2::labs(
		title = "Posterior Jensen inflation across the study area",
		subtitle = "Male intensity: posterior mean / exponentiated posterior mean log intensity",
		x = "Easting (m)",
		y = "Northing (m)"
	) +
	ggplot2::theme_minimal()
jensen_inflation_map_path_jc <- here::here(
	"output",
	"figures",
	"ssm_jensen_inflation_map_jc.png"
)
ggplot2::ggsave(
	jensen_inflation_map_path_jc,
	jensen_inflation_map_jc,
	width = 9,
	height = 8,
	dpi = 250,
	bg = "white"
)
cat("Jensen inflation map:", jensen_inflation_map_path_jc, "\n")

# ==========================================================
# Learner-oriented verdict and manuscript summaries
# ==========================================================
# Jensen's inequality says E[exp(eta)] >= exp(E[eta]) because exp() is convex.
# Uncertainty in eta therefore lifts the posterior mean intensity above the
# exponentiated mean log intensity; the effect is largest where posterior
# uncertainty is high, often in sparsely observed parts of the domain. Since
# w_shared_v2 enters both sex predictors in exactly the same way, its
# uncertainty can inflate both integrated mean counts similarly, explaining
# the symmetric overshoot without requiring a sex-specific effect. This
# common-mode Jensen gap does not itself bias delta_v2(s), the within-location
# sex contrast, or rho_v2, the global sex ratio; those are estimated from the
# relative sex patterns.
#
# For absolute intensity maps, show the post`erior median intensity: it depicts
# a typical latent intensity and is less dominated by a few large draws in
# uncertain regions. For count-calibration reporting, use the integrated
# posterior mean intensity: it is the posterior expected event count, and
# report its gap from observed counts rather than replacing it with a median.
#
# With seed 20261105, exp(E[eta]) was 107.4% of observed male and 96.4% of
# observed female counts, while E[exp(eta)] was 141.7% and 145.6%, respectively.
# The area-weighted male inflation ratio was 1.684 and its correlation with
# posterior linear-predictor SD was 0.964. This supports a substantial
# uncertainty/Jensen contribution to the symmetric overshoot; it does not make
# the posterior mean expected count interchangeable with the geometric mean.
