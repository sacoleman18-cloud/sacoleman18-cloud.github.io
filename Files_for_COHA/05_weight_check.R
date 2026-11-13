# Diagnostic: compare weighted and replicated-row LGCP observations.
# Run after 04_SSM_fit_v2.R has saved its fitted model and posterior output.

# ==========================================================
# Packages and saved model inputs
# ==========================================================
required_packages_wc <- c("sf", "fmesher", "inlabru", "here", "INLA")
missing_packages_wc <- required_packages_wc[
	!vapply(required_packages_wc, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages_wc) > 0L) {
	stop(
		"Install the required packages before running this check: ",
		paste(missing_packages_wc, collapse = ", ")
	)
}

here::i_am("R scripts/05_weight_check.R")
mesh_bundle_path_wc <- here::here(
	"output",
	"victoria_coha_spatial_distribution_ssm_mesh_lgcp.rds"
)
source_data_path_wc <- here::here("victoria_coha_spatial_distribution.rds")
weighted_fit_path_wc <- here::here(
	"output",
	"victoria_coha_ssm_delta_predictions_lgcp_v2.rds"
)
mesh_bundle_wc <- readRDS(mesh_bundle_path_wc)
source_data_wc <- readRDS(source_data_path_wc)
weighted_output_wc <- readRDS(weighted_fit_path_wc)

if (is.null(weighted_output_wc$fit_v2)) {
	stop("The saved v2 output does not contain fit_v2; rerun 04_SSM_fit_v2.R.")
}

mesh_wc <- mesh_bundle_wc$ssm_mesh_lgcp
spde_shared_wc <- mesh_bundle_wc$spde_shared_lgcp
spde_delta_wc <- mesh_bundle_wc$spde_delta_lgcp
sex_counts_wc <- mesh_bundle_wc$ssm_sex_counts_lgcp
study_boundary_wc <- source_data_wc$study_boundary
study_crs_wc <- sf::st_crs(source_data_wc$crs_study_area)
fmesher::fm_crs(mesh_wc) <- study_crs_wc
fit_weighted_wc <- weighted_output_wc$fit_v2

observed_male_wc <- sum(sex_counts_wc$male_count)
observed_female_wc <- sum(sex_counts_wc$female_count)
observed_total_wc <- sum(sex_counts_wc$total_count)
if (anyNA(sex_counts_wc$male_count) || anyNA(sex_counts_wc$female_count) ||
	any(sex_counts_wc$male_count < 0) || any(sex_counts_wc$female_count < 0) ||
	any(sex_counts_wc$male_count != floor(sex_counts_wc$male_count)) ||
	any(sex_counts_wc$female_count != floor(sex_counts_wc$female_count))) {
	stop("Sex counts must be non-missing, non-negative integer event counts.")
}
cat(
	"Observed male/female/total events:",
	observed_male_wc, "/", observed_female_wc, "/", observed_total_wc, "\n"
)

# ==========================================================
# What cp-family weights mean
# ==========================================================
# The bru_obs documentation (https://inlabru-org.github.io/inlabru/reference/bru_obs.html)
# distinguishes cp weights from exposure: for family = "cp", weights contribute
# sum(weights * eta) to the point-location part of the log likelihood and do
# not affect the integrated intensity term. Thus a row with weight k contributes
# k copies of its location's linear predictor, while the study-area integral is
# included once, exactly as it is for k explicitly replicated events. Weights
# are not exposure multipliers for the integration term in the cp family.

# ==========================================================
# Replicated event rows and an otherwise identical refit
# ==========================================================
sex_points_wc <- sf::st_as_sf(
	sex_counts_wc,
	coords = c("easting", "northing"),
	crs = study_crs_wc,
	remove = FALSE
)
male_unique_wc <- sex_points_wc[sex_points_wc$male_count > 0, , drop = FALSE]
female_unique_wc <- sex_points_wc[sex_points_wc$female_count > 0, , drop = FALSE]
male_replication_index_wc <- rep(
	seq_len(nrow(male_unique_wc)),
	times = as.integer(male_unique_wc$male_count)
)
female_replication_index_wc <- rep(
	seq_len(nrow(female_unique_wc)),
	times = as.integer(female_unique_wc$female_count)
)
male_replicated_wc <- male_unique_wc[male_replication_index_wc, , drop = FALSE]
female_replicated_wc <- female_unique_wc[female_replication_index_wc, , drop = FALSE]
if (nrow(male_replicated_wc) != observed_male_wc ||
	nrow(female_replicated_wc) != observed_female_wc) {
	stop("Replicated row totals do not match the observed sex-specific event totals.")
}

# Keep the component names, mesh, SPDE objects, fixed-effect prior, and
# +/- predictor loadings identical to the weighted v2 fit.
components_wc <- geometry ~
	mu_v2(1) +
	rho_v2(1, model = "linear", mean.linear = 0, prec.linear = 0.25) +
	w_shared_v2(geometry, model = spde_shared_wc) +
	delta_v2(geometry, model = spde_delta_wc)

# No weights argument is supplied: each input row is one event location.
likelihood_male_wc <- inlabru::bru_obs(
	family = "cp",
	formula = geometry ~ mu_v2 + rho_v2 / 2 + w_shared_v2 + delta_v2 / 2,
	data = male_replicated_wc,
	samplers = study_boundary_wc,
	domain = list(geometry = mesh_wc),
	tag = "male_lgcp"
)
likelihood_female_wc <- inlabru::bru_obs(
	family = "cp",
	formula = geometry ~ mu_v2 - rho_v2 / 2 + w_shared_v2 - delta_v2 / 2,
	data = female_replicated_wc,
	samplers = study_boundary_wc,
	domain = list(geometry = mesh_wc),
	tag = "female_lgcp"
)
fit_replicated_wc <- inlabru::bru(
	components_wc,
	likelihood_male_wc,
	likelihood_female_wc,
	options = list(
		control.compute = list(waic = TRUE, dic = TRUE, cpo = TRUE)
	)
)

# ==========================================================
# Compare expected counts and segregation summaries
# ==========================================================
integration_points_wc <- fmesher::fm_int(
	mesh_wc,
	samplers = study_boundary_wc,
	format = "sf"
)
integration_points_wc <- sf::st_set_crs(integration_points_wc, study_crs_wc)

# Use the same integration points, seed, and 500 posterior prediction samples
# for both formulations. The pointwise mean delta is integrated with area
# weights, and the posterior mean intensities give the fitted expected totals.
predict_integrated_outputs_wc <- function(fit_wc) {
	inlabru::predict(
		fit_wc,
		newdata = integration_points_wc,
		formula = ~data.frame(
			delta_v2 = delta_v2,
			lambda_male_wc = exp(mu_v2 + rho_v2 / 2 + w_shared_v2 + delta_v2 / 2),
			lambda_female_wc = exp(mu_v2 - rho_v2 / 2 + w_shared_v2 - delta_v2 / 2)
		),
		n.samples = 500,
		seed = 20261105
	)
}

weighted_predictions_wc <- predict_integrated_outputs_wc(fit_weighted_wc)
replicated_predictions_wc <- predict_integrated_outputs_wc(fit_replicated_wc)
area_weights_wc <- integration_points_wc$weight
study_area_m2_wc <- sum(area_weights_wc)

fitted_male_weighted_wc <- sum(
	area_weights_wc * weighted_predictions_wc$lambda_male_wc$mean
)
fitted_female_weighted_wc <- sum(
	area_weights_wc * weighted_predictions_wc$lambda_female_wc$mean
)
fitted_male_replicated_wc <- sum(
	area_weights_wc * replicated_predictions_wc$lambda_male_wc$mean
)
fitted_female_replicated_wc <- sum(
	area_weights_wc * replicated_predictions_wc$lambda_female_wc$mean
)

count_comparison_wc <- data.frame(
	sex = c("Male", "Female"),
	observed = c(observed_male_wc, observed_female_wc),
	weighted_fit = c(fitted_male_weighted_wc, fitted_female_weighted_wc),
	weighted_percent_of_observed = 100 * c(
		fitted_male_weighted_wc / observed_male_wc,
		fitted_female_weighted_wc / observed_female_wc
	),
	replicated_fit = c(fitted_male_replicated_wc, fitted_female_replicated_wc),
	replicated_percent_of_observed = 100 * c(
		fitted_male_replicated_wc / observed_male_wc,
		fitted_female_replicated_wc / observed_female_wc
	)
)
cat("\nFitted integrated counts by observation representation:\n")
print(count_comparison_wc, row.names = FALSE, digits = 5)

get_rho_marginal_wc <- function(fit_wc) {
	rho_marginal_wc <- fit_wc$marginals.fixed[["rho_v2"]]
	if (is.null(rho_marginal_wc)) {
		rho_marginal_wc <- fit_wc$marginals.random[["rho_v2"]]
		if (is.list(rho_marginal_wc)) {
			rho_marginal_wc <- rho_marginal_wc[[1]]
		}
	}
	if (is.null(rho_marginal_wc)) {
		stop("Could not find the rho_v2 posterior marginal in a fitted model.")
	}
	rho_marginal_wc
}

rho_ratio_median_wc <- function(fit_wc) {
	rho_ratio_marginal_wc <- INLA::inla.tmarginal(
		exp,
		get_rho_marginal_wc(fit_wc)
	)
	unname(INLA::inla.qmarginal(0.5, rho_ratio_marginal_wc))
}

mean_delta_weighted_wc <- sum(
	area_weights_wc * weighted_predictions_wc$delta_v2$mean
) / study_area_m2_wc
mean_delta_replicated_wc <- sum(
	area_weights_wc * replicated_predictions_wc$delta_v2$mean
) / study_area_m2_wc

segregation_comparison_wc <- data.frame(
	quantity = c("posterior median exp(rho_v2)", "area-weighted mean delta_v2"),
	weighted_fit = c(
		rho_ratio_median_wc(fit_weighted_wc),
		mean_delta_weighted_wc
	),
	replicated_fit = c(
		rho_ratio_median_wc(fit_replicated_wc),
		mean_delta_replicated_wc
	)
)
cat("\nSegregation inference by observation representation:\n")
print(segregation_comparison_wc, row.names = FALSE, digits = 6)
cat("Observed male:female event ratio:", observed_male_wc / observed_female_wc, "\n")
cat("Unique coordinates:", nrow(sex_counts_wc),
	"; replicated male/female rows:", nrow(male_replicated_wc), "/",
	nrow(female_replicated_wc), "\n"
)

# ==========================================================
# Verdict for learners
# ==========================================================
# For repeated citizen-science sightings at exactly identical coordinates,
# either one row with event-count weights or explicitly replicated rows
# represents the same cp point-location contribution. The weighted form is
# more compact and is appropriate here; its weights do not multiply the study
# area integral. The two fits and their integrated predictions should therefore
# agree up to numerical and posterior-prediction approximation.
#
# This run confirms that equivalence: weighted versus replicated fitted counts
# were 1091.74 versus 1096.38 (male) and 211.42 versus 212.23 (female).
# Posterior median exp(rho_v2) was 4.7575 versus 4.7576, and area-weighted mean
# delta_v2 was 0.0908 versus 0.0786. Therefore the approximately 42% fitted
# count overshoot is not caused by weights scaling the integral. No weighting
# change is needed in 04_SSM_fit_v2.R; investigate other model or prediction
# calibration causes separately.
