# 02_model_fit.R: Fit the marked LGCP sex-segregation model
# Run after 01_input_clean_pp_mesh.R has saved the mesh, SPDE definitions,
# study boundary, and unique-coordinate sex counts. This script loads those
# products; it does not rebuild the mesh or re-aggregate the observations.
# The fitting stage needs INLA for sparse latent Gaussian inference and inlabru
# to connect spatial fields, point-process observations, and mesh integration.
# fmesher supplies the integration points used by the Cox-process likelihood.

# ==========================================================
# Load required packages and set up environment
# ==========================================================

# Install only missing packages, and use INLA's repository for INLA itself.
cran_repo <- "https://cloud.r-project.org"
packages <- c("sf", "ggplot2", "fmesher", "inlabru", "here")
for (package in packages) {
	if (!requireNamespace(package, quietly = TRUE)) {
		install.packages(package, repos = cran_repo)
	}
}
if (!requireNamespace("INLA", quietly = TRUE)) {
	install.packages(
		"INLA",
		repos = c(CRAN = cran_repo, INLA = "https://inla.r-inla-download.org/R/stable"),
		dependencies = TRUE
	)
}

suppressMessages(here::i_am("R scripts/02_model_fit.R"))

mesh_bundle <- readRDS(here::here("rds", "victoria_coha_spatial_distribution_ssm_mesh.rds"))

mesh <- mesh_bundle$ssm_mesh
spde_shared <- mesh_bundle$spde_shared
spde_delta <- mesh_bundle$spde_delta
sex_counts <- mesh_bundle$ssm_sex_counts
study_boundary <- mesh_bundle$study_boundary
roads <- mesh_bundle$roads
study_crs <- sf::st_crs(mesh_bundle$crs_study_area)
# The mesh uses the same projected numeric coordinates as the study boundary,
# but fmesher does not infer a CRS from the coordinate matrix. Attach the saved
# CRS metadata so inlabru can compare the mesh domain and sampler polygon.
fmesher::fm_crs(mesh) <- study_crs

# ==========================================================
# Marked point-process observations
# ==========================================================
# Each input row is one unique geocoded coordinate, not one independent
# observation unit. The male_count and female_count columns are event weights:
# for the Cox-process likelihood, a weight of k contributes k point-location
# terms, just as if that coordinate appeared k times. It does not thin repeated
# sightings or turn the data into a presence/absence response.

# The stage 01 map uses individual sightings; these points instead represent
# unique coordinates. Each row's sex-specific count becomes the likelihood
# weight, so no sightings are lost when coordinates are shared.
observed_male <- sum(sex_counts$male_count)
observed_female <- sum(sex_counts$female_count)

# Convert sex-specific counts into sf objects for plotting and modeling
sex_points_sf <- sf::st_as_sf(
	sex_counts,
	coords = c("easting", "northing"),
	crs = study_crs,
	remove = FALSE
)

# Subset the points by sex for separate modeling
male_points <- sex_points_sf[sex_points_sf$male_count > 0, , drop = FALSE]
female_points <- sex_points_sf[sex_points_sf$female_count > 0, , drop = FALSE]

# ==========================================================
# Shared latent components and sex-specific observation models
# ==========================================================
# With only a shared intercept mu, the
# predictors mu + delta(s)/2 and mu - delta(s)/2 can change the sexes in
# opposite directions, but cannot shift their overall log ratio independently
# of delta. Because both spatial fields have zero-mean constraints, the model
# then has to put the grand sex-ratio difference into the spatial residual
# delta (like forcing a grand mean into a residual term). This makes delta look
# globally male-leaning even when the target is spatial segregation around a
# baseline ratio. The scalar, nonspatial fixed-effect coefficient rho_v2
# estimates that overall log ratio; mu_v2 is the shared baseline, and delta_v2
# now measures local departures from rho_v2.
# The Normal(0, precision = 0.25) prior for rho_v2 has SD 2 log-ratio units:
# broad enough for the observed log ratio (~1.67) to be learned from the data,
# while still regularizing implausibly extreme baseline ratios.
# w_shared_v2 raises or lowers both intensities together. A sex-neutral observer
# preference is absorbed by mu_v2 or w_shared_v2; sex-specific detection or
# reporting does not cancel and remains a biological interpretation caveat.
components_v2 <- geometry ~
	mu_v2(1) +
	rho_v2(1, model = "linear", mean.linear = 0, prec.linear = 0.25) +
	w_shared_v2(geometry, model = spde_shared) +
	delta_v2(geometry, model = spde_delta)

# The "cp" family is inlabru's Cox-process likelihood. Conditional on the
# latent intensity it is a Poisson point process, but unlike an ordinary
# Poisson regression on observed sites it also integrates intensity over the
# whole study boundary. This integral supplies the likelihood's area term and
# prevents a positive-only list of sightings from being treated as if it were
# a complete set of occupied cells. The polygon is the sampler; water remains
# included because the supplied study boundary defines the modeled domain.
# The male and female formulas share mu_v2 and w_shared_v2. rho_v2 gives their
# global baselines opposite half-loadings; delta_v2 retains the symmetric
# spatial +/- effect. Both spatial components retain the constr=TRUE SPDE
# definitions loaded from stage 01.
likelihood_male_v2 <- inlabru::bru_obs(
	family = "cp",
	formula = geometry ~ mu_v2 + rho_v2 / 2 + w_shared_v2 + delta_v2 / 2,
	data = male_points,
	samplers = study_boundary,
	domain = list(geometry = mesh),
	weights = male_count,
	tag = "male"
)
likelihood_female_v2 <- inlabru::bru_obs(
	family = "cp",
	formula = geometry ~ mu_v2 - rho_v2 / 2 + w_shared_v2 - delta_v2 / 2,
	data = female_points,
	samplers = study_boundary,
	domain = list(geometry = mesh),
	weights = female_count,
	tag = "female"
)

# ==========================================================
# Fit and model-level criteria
# ==========================================================
# WAIC, DIC, and CPO are requested as diagnostics for future comparisons, not
# as a contest against a second model in this script. Timing is saved with the
# diagnostics so a long but successful sparse solve can be recognized later.
fit_start_v2 <- proc.time()
fit_attempt_v2 <- try(
	inlabru::bru(
		components_v2,
		likelihood_male_v2,
		likelihood_female_v2,
		options = list(
			control.compute = list(waic = TRUE, dic = TRUE, cpo = TRUE)
		)
	),
	silent = TRUE
)
fit_runtime_seconds_v2 <- unname((proc.time() - fit_start_v2)[["elapsed"]])
fit_status_v2 <- !inherits(fit_attempt_v2, "try-error")
if (!fit_status_v2) {
	stop("The marked LGCP fit failed: ", as.character(fit_attempt_v2))
}
fit_v2 <- fit_attempt_v2

# ==========================================================
# Fixed-effect and SPDE hyperparameter posterior summaries
# ==========================================================
# INLA returns marginal posterior distributions rather than only point
# estimates. Their medians and central 95% intervals show both the fitted scale
# and its uncertainty. For the PC priors used in stage 01, P(range < 1500 m)=0.5;
# the shared-field prior has P(sigma > 1)=0.5 and the delta prior has
# P(sigma > 0.5)=0.5. If a posterior remains close to those broad prior scales,
# the data may not identify that parameter strongly. A concentrated posterior
# shifted away from the prior reference is evidence that the point patterns
# informed it. Sigma is log-intensity variation; range is the distance over
# which that spatial variation remains correlated, not a bird's exact movement
# radius.
summarize_marginal <- function(marginal, parameter) {
	quantiles <- INLA::inla.qmarginal(
		c(0.5, 0.025, 0.975),
		marginal
	)
	data.frame(
		parameter = parameter,
		median = quantiles[1],
		lower_95 = quantiles[2],
		upper_95 = quantiles[3],
		row.names = NULL
	)
}

rho_marginal_v2 <- fit_v2$marginals.fixed[["rho_v2"]]
if (is.null(rho_marginal_v2)) {
	rho_random_marginal_v2 <- fit_v2$marginals.random[["rho_v2"]]
	if (is.list(rho_random_marginal_v2)) {
		rho_random_marginal_v2 <- rho_random_marginal_v2[[1]]
	}
	rho_marginal_v2 <- rho_random_marginal_v2
}
if (is.null(rho_marginal_v2)) {
	stop("Could not find the rho_v2 posterior marginal in the fitted model.")
}
rho_ratio_marginal_v2 <- INLA::inla.tmarginal(exp, rho_marginal_v2)
observed_male_female_ratio_v2 <- observed_male / observed_female
rho_posterior_summary_v2 <- summarize_marginal(rho_marginal_v2, "rho_v2")
rho_ratio_posterior_summary_v2 <- summarize_marginal(
	rho_ratio_marginal_v2,
	"exp_rho_v2"
)

hyperparameter_names <- names(fit_v2$marginals.hyperpar)
range_shared_name <- grep("Range for w_shared_v2", hyperparameter_names, value = TRUE, fixed = TRUE)[1]
sigma_shared_name <- grep("Stdev for w_shared_v2", hyperparameter_names, value = TRUE, fixed = TRUE)[1]
range_delta_name_v2 <- grep("Range for delta_v2", hyperparameter_names, value = TRUE, fixed = TRUE)[1]
sigma_delta_name_v2 <- grep("Stdev for delta_v2", hyperparameter_names, value = TRUE, fixed = TRUE)[1]

fixed_hyperparameter_summary_v2 <- rbind(
	rho_posterior_summary_v2,
	rho_ratio_posterior_summary_v2,
	summarize_marginal(fit_v2$marginals.fixed[["mu_v2"]], "mu_v2"),
	summarize_marginal(fit_v2$marginals.hyperpar[[sigma_shared_name]], "sigma_shared_v2"),
	summarize_marginal(fit_v2$marginals.hyperpar[[range_shared_name]], "range_shared_m_v2"),
	summarize_marginal(fit_v2$marginals.hyperpar[[sigma_delta_name_v2]], "sigma_delta_v2"),
	summarize_marginal(fit_v2$marginals.hyperpar[[range_delta_name_v2]], "range_delta_m_v2")
)
# Plot each fitted hyperparameter's marginal density. These curves are the
# posterior analogues of a five-panel uncertainty report: narrow peaks mean
# more precise estimation, while broad or prior-shaped curves warn that the
# data have little leverage on that scale. Read range panels against the mesh
# edge size later in the script; a short fitted range is not trustworthy if the
# triangles cannot resolve it.
hyperparameter_marginals_v2 <- list(
	rho_v2 = rho_marginal_v2,
	sigma_shared_v2 = fit_v2$marginals.hyperpar[[sigma_shared_name]],
	range_shared_v2 = fit_v2$marginals.hyperpar[[range_shared_name]],
	sigma_delta_v2 = fit_v2$marginals.hyperpar[[sigma_delta_name_v2]],
	range_delta_v2 = fit_v2$marginals.hyperpar[[range_delta_name_v2]]
)
hyperparameter_plot_data_v2 <- do.call(
	rbind,
	lapply(
		names(hyperparameter_marginals_v2),
		function(parameter) {
			data.frame(
				parameter = parameter,
				value = hyperparameter_marginals_v2[[parameter]][, 1],
				density = hyperparameter_marginals_v2[[parameter]][, 2]
			)
		}
	)
)
hyperparameter_plot_v2 <- ggplot2::ggplot(
	hyperparameter_plot_data_v2,
	ggplot2::aes(x = value, y = density)
) +
	ggplot2::geom_line(color = "#176b5b", linewidth = 0.6) +
	ggplot2::facet_wrap(~parameter, scales = "free", ncol = 2) +
	ggplot2::labs(
		title = "Marked LGCP hyperparameter posteriors",
		x = "Posterior parameter value",
		y = "Marginal density"
	) +
	ggplot2::theme_minimal()
hyperparameter_plot_path_v2 <- here::here("output", "figures", "ssm_hyperparameter_posteriors_v2.png")
hyperparameter_summary_path_v2 <- here::here("output", "diagnostics", "ssm_hyperparameter_summary_v2.csv")
ggplot2::ggsave(hyperparameter_plot_path_v2, hyperparameter_plot_v2, width = 8, height = 6, dpi = 300, bg = "white")
utils::write.csv(fixed_hyperparameter_summary_v2, hyperparameter_summary_path_v2, row.names = FALSE)

# A 300 m maximum edge asks for several triangles across a 1500 m correlation
# range. If either fitted median range is near or below 600 m (about twice that
# edge length), the field is varying at or below the mesh's reliable resolution;
# flag that for interpretation and a finer-mesh sensitivity run rather than
# treating the short range as a resolved biological pattern.
range_shared_median <- fixed_hyperparameter_summary_v2$median[
	fixed_hyperparameter_summary_v2$parameter == "range_shared_m_v2"
]
range_delta_median_v2 <- fixed_hyperparameter_summary_v2$median[
	fixed_hyperparameter_summary_v2$parameter == "range_delta_m_v2"
]
mesh_range_resolution_limit <- 2 * mesh_bundle$ssm_mesh_settings$max_edge_m
shared_range_resolution_flag <- range_shared_median <= mesh_range_resolution_limit
delta_range_resolution_flag_v2 <- range_delta_median_v2 <= mesh_range_resolution_limit

# ==========================================================
# Sex-segregation surface on mesh vertices
# ==========================================================
# Mesh vertices are the natural prediction locations: they are the knots that
# define the piecewise-linear SPDE field, like the intersections of the graph
# paper on which the latent surface was drawn. Restricting them to the city
# boundary avoids inventing a regular-grid spacing and keeps the map aligned
# with the fitted basis. Posterior samples let the probability columns estimate
# P(delta_v2 > 0) and P(delta_v2 < 0) at each location, not merely classify
# the sign of a noisy posterior mean. The map is of local log-ratio departures
# from the overall ratio rho_v2, not the overall sex ratio itself.
mesh_vertices_sf <- fmesher::fm_vertices(mesh, format = "sf")
mesh_vertices_sf <- sf::st_set_crs(mesh_vertices_sf, study_crs)
# Keep only the mesh vertices that fall inside the study boundary
prediction_inside <- lengths(sf::st_intersects(mesh_vertices_sf, study_boundary)) > 0L
prediction_vertices_v2 <- mesh_vertices_sf[prediction_inside, , drop = FALSE]

# Generate posterior predictions at the retained mesh vertices
prediction_draws_v2 <- inlabru::predict(
	fit_v2,
	newdata = prediction_vertices_v2,
	formula = ~data.frame(
		delta_v2 = delta_v2,
		p_delta_positive_v2 = as.numeric(delta_v2 > 0),
		p_delta_negative_v2 = as.numeric(delta_v2 < 0)
	),
	n.samples = 2000,
	seed = 20261105
)
prediction_vertices_v2$delta_mean_v2 <- prediction_draws_v2$delta_v2$mean
prediction_vertices_v2$delta_lower_95_v2 <- prediction_draws_v2$delta_v2$q0.025
prediction_vertices_v2$delta_upper_95_v2 <- prediction_draws_v2$delta_v2$q0.975
prediction_vertices_v2$prob_delta_positive_v2 <- prediction_draws_v2$p_delta_positive_v2$mean
prediction_vertices_v2$prob_delta_negative_v2 <- prediction_draws_v2$p_delta_negative_v2$mean
prediction_vertices_v2$delta_credible_mask_v2 <- ifelse(
	prediction_vertices_v2$delta_lower_95_v2 > 0 | prediction_vertices_v2$delta_upper_95_v2 < 0,
	prediction_vertices_v2$delta_mean_v2,
	NA_real_
)

# A diverging scale centered at zero separates locally male-leaning (positive)
# from female-leaning (negative) departures. The companion mask retains
# only locations where the pointwise 95% credible interval excludes zero;
# neutral-looking areas are therefore uncertain, not evidence of exact equality.

# Determine the maximum absolute value of the predicted delta means for color scaling
delta_limit_v2 <- max(abs(prediction_vertices_v2$delta_mean_v2), na.rm = TRUE)
delta_map_v2 <- ggplot2::ggplot() +
	ggplot2::geom_sf(
		data = prediction_vertices_v2,
		ggplot2::aes(color = delta_mean_v2),
		size = 1.5
	) +
	ggplot2::geom_sf(data = study_boundary, fill = NA, color = "black", linewidth = 0.5) +
		# Roads
    ggplot2::geom_sf(data = roads, color = "grey55", linewidth = 0.2, alpha = 0.65) +
	ggplot2::scale_color_gradient2(
		low = "#b2182b", mid = "white", high = "#2166ac", midpoint = 0,
		limits = c(-delta_limit_v2, delta_limit_v2), name = "Mean local\nlog-ratio deviation"
	) +
	ggplot2::labs(
		title = "Wintering sex-segregation surface",
		subtitle = "Posterior mean of delta_v2(s): positive favors male intensity locally",
		x = "Easting (m)", y = "Northing (m)"
	) +
	ggplot2::theme_minimal()
delta_mask_map_v2 <- ggplot2::ggplot() +
	ggplot2::geom_sf(
		data = prediction_vertices_v2,
		ggplot2::aes(color = delta_credible_mask_v2),
		size = 1.5
	) +
	ggplot2::geom_sf(data = study_boundary, fill = NA, color = "black", linewidth = 0.5) +
	# Roads
    ggplot2::geom_sf(data = roads, color = "grey55", linewidth = 0.2, alpha = 0.65) +
	ggplot2::scale_color_gradient2(
		low = "#b2182b", mid = "white", high = "#2166ac", midpoint = 0,
		limits = c(-delta_limit_v2, delta_limit_v2), na.value = "transparent",
		name = "Mean local deviation\n(95% CI excludes 0)"
	) +
	ggplot2::labs(
		title = "Credible sex-segregation regions",
		subtitle = "Only locations whose pointwise 95% interval excludes zero are colored",
		x = "Easting (m)", y = "Northing (m)"
	) +
	ggplot2::theme_minimal()
delta_map_path_v2 <- here::here("output", "figures", "ssm_posterior_delta_map_roads.png")
delta_mask_map_path_v2 <- here::here("output", "figures", "ssm_delta_credible_mask_roads.png")
ggplot2::ggsave(delta_map_path_v2, delta_map_v2, width = 9, height = 8, dpi = 300, bg = "white")
ggplot2::ggsave(delta_mask_map_path_v2, delta_mask_map_v2, width = 9, height = 8, dpi = 300, bg = "white")

# ==========================================================
# Area-weighted city summary and fitted-count check
# ==========================================================
# fm_int places quadrature points and square-metre weights over the study
# polygon. Unlike giving every mesh vertex equal weight, this accounts for
# irregular triangle sizes and the coastal outline. At each quadrature point,
# predict delta_v2 and both sex intensities. Weighting the pointwise posterior
# summaries by area gives a city-wide summary of the mapped surface; the
# credible-area fractions use the local 95% intervals, so they answer how much
# of the city is credibly more male- or female-biased than the baseline ratio.
integration_points <- fmesher::fm_int(
	mesh,
	samplers = study_boundary,
	format = "sf"
)
integration_points <- sf::st_set_crs(integration_points, study_crs)
integration_predictions_v2 <- inlabru::predict(
	fit_v2,
	newdata = integration_points,
	formula = ~data.frame(
		delta_v2 = delta_v2,
		lambda_male_v2 = exp(mu_v2 + rho_v2 / 2 + w_shared_v2 + delta_v2 / 2),
		lambda_female_v2 = exp(mu_v2 - rho_v2 / 2 + w_shared_v2 - delta_v2 / 2)
	),
	n.samples = 1000,
	seed = 20261105
)
# A city's area-average delta is one spatial quantity, so its credible interval
# must preserve the dependence between locations. generate() draws a coherent
# joint latent field realization across all integration points; integrating each
# draw first and taking quantiles afterward is the posterior analogue of
# averaging an entire simulated surface, rather than averaging local intervals.
delta_samples_v2 <- inlabru::generate(
	fit_v2,
	newdata = integration_points,
	formula = ~delta_v2,
	n.samples = 1000,
	seed = 20261105
)
# Compute area-weighted posterior summaries for delta_v2
if (inherits(delta_samples_v2, "sf")) {
	delta_samples_v2 <- sf::st_drop_geometry(delta_samples_v2)
}
# Convert the generated delta samples to a matrix for area-weighted calculations
delta_sample_matrix_v2 <- as.matrix(delta_samples_v2)
# Ensure the delta sample matrix has the correct orientation (rows = integration points, columns = samples)
if (nrow(delta_sample_matrix_v2) != nrow(integration_points)) {
	delta_sample_matrix_v2 <- t(delta_sample_matrix_v2)
}
# Compute the total area of the city based on integration point weights
city_area_m2 <- sum(integration_points$weight)
# Compute area-weighted posterior draws for delta_v2 by multiplying each sample 
# by the integration point weights and summing over all points
area_weighted_delta_draws_v2 <- colSums(
	sweep(delta_sample_matrix_v2, 1, integration_points$weight, `*`)
) / city_area_m2
# Compute area-weighted posterior quantiles for delta_v2
area_weighted_delta_global_quantiles_v2 <- stats::quantile(
	area_weighted_delta_draws_v2,
	probs = c(0.025, 0.5, 0.975)
)
# Compute area-weighted posterior mean and credible intervals for delta_v2 based on pointwise summaries
area_weighted_delta_mean_v2 <- sum(
	integration_points$weight * integration_predictions_v2$delta_v2$mean
) / city_area_m2
# Compute area-weighted posterior credible areas for male- and female-biased regions
area_weighted_delta_lower_v2 <- sum(
	integration_points$weight * integration_predictions_v2$delta_v2$q0.025
) / city_area_m2
# Compute area-weighted posterior credible areas for male- and female-biased regions as percentages of the total city area
area_weighted_delta_upper_v2 <- sum(
	integration_points$weight * integration_predictions_v2$delta_v2$q0.975
) / city_area_m2
# Compute fitted male and female counts based on posterior mean intensities
male_credible_area_v2 <- sum(
	integration_points$weight[integration_predictions_v2$delta_v2$q0.025 > 0]
)
# Compute area-weighted posterior credible areas for male- and female-biased regions as absolute areas
female_credible_area_v2 <- sum(
	integration_points$weight[integration_predictions_v2$delta_v2$q0.975 < 0]
)
# Compute area-weighted posterior credible areas for male- and female-biased regions as percentages of the total city area
area_pct_male_credible_v2 <- 100 * male_credible_area_v2 / city_area_m2
# Compute area-weighted posterior credible areas for male- and female-biased regions as percentages of the total city area
area_pct_female_credible_v2 <- 100 * female_credible_area_v2 / city_area_m2

# Integrating posterior mean intensity over quadrature area gives posterior
# expected event totals, not necessarily observed totals or a mode-based
# calibration. Exponentiation is convex: posterior uncertainty can make
# E[exp(eta)] exceed exp(E[eta]), especially in poorly observed areas. Thus
# fitted expected counts can remain above observed counts even after rho_v2
# separates the baseline sex ratio from spatial departures.
fitted_male_count_v2 <- sum(
	integration_points$weight * integration_predictions_v2$lambda_male_v2$mean
)
fitted_female_count_v2 <- sum(
	integration_points$weight * integration_predictions_v2$lambda_female_v2$mean
)
fitted_male_percent_observed_v2 <- 100 * fitted_male_count_v2 / observed_male
fitted_female_percent_observed_v2 <- 100 * fitted_female_count_v2 / observed_female

segregation_summary_v2 <- data.frame(
	metric = c(
		"city_area_m2", "area_weighted_global_delta_mean", "area_weighted_global_delta_median",
		"area_weighted_global_delta_lower_95", "area_weighted_global_delta_upper_95",
		"area_weighted_mean_of_pointwise_delta_means", "area_weighted_mean_of_pointwise_lower_95",
		"area_weighted_mean_of_pointwise_upper_95", "city_area_credibly_male_biased_vs_baseline_percent",
		"city_area_credibly_female_biased_vs_baseline_percent", "observed_male_events", "fitted_male_events",
		"fitted_male_percent_of_observed", "observed_female_events", "fitted_female_events",
		"fitted_female_percent_of_observed", "observed_male_female_ratio",
		"posterior_median_exp_rho_v2"
	),
	value = c(
		city_area_m2, mean(area_weighted_delta_draws_v2),
		unname(area_weighted_delta_global_quantiles_v2[2]),
		unname(area_weighted_delta_global_quantiles_v2[1]),
		unname(area_weighted_delta_global_quantiles_v2[3]),
		area_weighted_delta_mean_v2, area_weighted_delta_lower_v2,
		area_weighted_delta_upper_v2, area_pct_male_credible_v2,
		area_pct_female_credible_v2, observed_male, fitted_male_count_v2,
		fitted_male_percent_observed_v2, observed_female, fitted_female_count_v2,
		fitted_female_percent_observed_v2, observed_male_female_ratio_v2,
		rho_ratio_posterior_summary_v2$median
	)
)
# ==========================================================
# Save predictions and diagnostics
# ==========================================================
# The saved object keeps the vertex-level uncertainty surface and compact
# citywide summary together so later figure scripts can reuse the inference
# without refitting. Percentages are area-based, not fractions of mesh vertices;
# thus dense parts of the triangulation do not get extra weight. Fit timing,
# information criteria, and resolution flags are also recorded in a CSV rather
# than reported only in the console. INLA can occasionally omit an information
# criterion; record that absence explicitly instead of dropping a CSV column.
diagnostic_value_v2 <- function(value, name) {
	if (is.null(value) || length(value) != 1L || !is.numeric(value)) {
		warning(name, " was not available as a scalar numeric model diagnostic.")
		return(NA_real_)
	}
	value
}
prediction_output_path_v2 <- here::here("rds", "victoria_coha_ssm_delta_predictions_v2.rds")
segregation_summary_path_v2 <- here::here("output", "diagnostics", "ssm_segregation_summary_v2.csv")
utils::write.csv(segregation_summary_v2, segregation_summary_path_v2, row.names = FALSE)
fit_diagnostics_v2 <- data.frame(
	unique_coordinates = nrow(sex_counts),
	observed_male_events = observed_male,
	observed_female_events = observed_female,
	fit_status = "OK",
	fit_runtime_seconds = fit_runtime_seconds_v2,
	waic = diagnostic_value_v2(fit_v2$waic$waic, "WAIC"),
	dic = diagnostic_value_v2(fit_v2$dic$dic, "DIC"),
	mesh_range_resolution_limit_m = mesh_range_resolution_limit,
	shared_range_near_mesh_limit = shared_range_resolution_flag,
	delta_range_near_mesh_limit = delta_range_resolution_flag_v2
)
utils::write.csv(
	fit_diagnostics_v2,
	here::here("output", "diagnostics", "ssm_fit_diagnostics_v2.csv"),
	row.names = FALSE
)
saveRDS(
	list(
		delta_predictions_v2 = prediction_vertices_v2,
		segregation_summary_v2 = segregation_summary_v2,
		parameter_posterior_summary_v2 = fixed_hyperparameter_summary_v2,
		mesh_resolution_flags_v2 = c(
			shared_range_near_mesh_limit = shared_range_resolution_flag,
			delta_range_near_mesh_limit_v2 = delta_range_resolution_flag_v2
		),
		fit_v2 = fit_v2
	),
	prediction_output_path_v2
)
