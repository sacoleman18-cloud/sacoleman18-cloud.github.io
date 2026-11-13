# 09_component_figures.R: Figures that show what each model component does.
# Run after 02_model_fit.R (needs the saved fit in rds/). Produces:
#   1. component decomposition maps (shared field, delta, male and female intensity)
#   2. observed points over the fitted male and female intensity surfaces
#   3. delta exceedance-probability map, P(delta > 0)
#   4. hyperparameter posteriors against their priors
#   5. observed versus fitted event counts on a regular grid (calibration)

required_pkgs <- c("sf", "ggplot2", "patchwork", "fmesher", "inlabru", "INLA", "here")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0L) {
	stop("Install the required packages first: ", paste(missing_pkgs, collapse = ", "))
}

suppressMessages(here::i_am("R scripts/09_component_figures.R"))

mesh_bundle <- readRDS(here::here("rds", "victoria_coha_spatial_distribution_ssm_mesh.rds"))
fit_output <- readRDS(here::here("rds", "victoria_coha_ssm_delta_predictions_v2.rds"))
fit_v2 <- fit_output$fit_v2
mesh <- mesh_bundle$ssm_mesh
sex_counts <- mesh_bundle$ssm_sex_counts
study_boundary <- mesh_bundle$study_boundary
roads <- mesh_bundle$roads
study_crs <- sf::st_crs(mesh_bundle$crs_study_area)
fmesher::fm_crs(mesh) <- study_crs

figure_dir <- here::here("output", "figures")
diagnostic_dir <- here::here("output", "diagnostics")
sex_points_sf <- sf::st_as_sf(sex_counts, coords = c("easting", "northing"), crs = study_crs, remove = FALSE)

# ==========================================================
# Posterior summaries at the quadrature points
# ==========================================================
# Quadrature points cover the study polygon, and their weights (m^2) let the
# same predictions feed both the maps and the area-based count check.
# Intensities are converted from events per m^2 to events per km^2.
integration_points <- fmesher::fm_int(mesh, samplers = study_boundary, format = "sf")
integration_points <- sf::st_set_crs(integration_points, study_crs)
posterior <- inlabru::predict(
	fit_v2,
	newdata = integration_points,
	formula = ~data.frame(
		w_shared = w_shared_v2,
		delta = delta_v2,
		male = 1e6 * exp(mu_v2 + rho_v2 / 2 + w_shared_v2 + delta_v2 / 2),
		female = 1e6 * exp(mu_v2 - rho_v2 / 2 + w_shared_v2 - delta_v2 / 2),
		male_events_m2 = exp(mu_v2 + rho_v2 / 2 + w_shared_v2 + delta_v2 / 2),
		female_events_m2 = exp(mu_v2 - rho_v2 / 2 + w_shared_v2 - delta_v2 / 2),
		p_delta_positive = as.numeric(delta_v2 > 0)
	),
	n.samples = 1000,
	seed = 20261105
)
integration_points$w_shared_mean <- posterior$w_shared$mean
integration_points$delta_mean <- posterior$delta$mean
integration_points$male_median <- posterior$male$q0.5
integration_points$female_median <- posterior$female$q0.5
integration_points$p_delta_positive <- posterior$p_delta_positive$mean
integration_points$male_events_m2 <- posterior$male_events_m2$mean
integration_points$female_events_m2 <- posterior$female_events_m2$mean

base_layers <- function() {
	list(
		ggplot2::geom_sf(data = roads, color = "grey55", linewidth = 0.2, alpha = 0.65),
		ggplot2::geom_sf(data = study_boundary, fill = NA, color = "black", linewidth = 0.4),
		ggplot2::theme_minimal(base_size = 10),
		ggplot2::theme(axis.text = ggplot2::element_blank(), axis.title = ggplot2::element_blank())
	)
}
point_layer <- function(column) {
	ggplot2::geom_sf(data = integration_points, ggplot2::aes(color = .data[[column]]), size = 1.2)
}
save_figure <- function(plot, name, width, height) {
	ggplot2::ggsave(file.path(figure_dir, name), plot, width = width, height = height, dpi = 300, bg = "white")
}

# ==========================================================
# 1. Component decomposition maps
# ==========================================================
# Intensities use the posterior median, a typical value that is not dominated
# by a few large draws in poorly observed areas (see 06_jensen_check.R).
delta_limit <- max(abs(integration_points$delta_mean), na.rm = TRUE)
shared_limit <- max(abs(integration_points$w_shared_mean), na.rm = TRUE)
intensity_limits <- range(c(integration_points$male_median, integration_points$female_median), na.rm = TRUE)
intensity_scale <- ggplot2::scale_color_viridis_c(
	option = "magma", trans = "log10", limits = intensity_limits, name = "Events / km\u00b2"
)

panel_shared <- ggplot2::ggplot() + point_layer("w_shared_mean") + base_layers() +
	ggplot2::scale_color_gradient2(
		low = "#762a83", mid = "white", high = "#1b7837", midpoint = 0,
		limits = c(-shared_limit, shared_limit), name = "w_shared"
	) +
	ggplot2::labs(title = "Shared field: where birds are, both sexes", subtitle = "Posterior mean of w_shared")
panel_delta <- ggplot2::ggplot() + point_layer("delta_mean") + base_layers() +
	ggplot2::scale_color_gradient2(
		low = "#b2182b", mid = "white", high = "#2166ac", midpoint = 0,
		limits = c(-delta_limit, delta_limit), name = "delta"
	) +
	ggplot2::labs(title = "Contrast field: where the sexes diverge", subtitle = "Posterior mean of delta (blue = male-leaning)")
panel_male <- ggplot2::ggplot() + point_layer("male_median") + base_layers() + intensity_scale +
	ggplot2::labs(title = "Male intensity", subtitle = "mu + rho/2 + w_shared + delta/2, posterior median")
panel_female <- ggplot2::ggplot() + point_layer("female_median") + base_layers() + intensity_scale +
	ggplot2::labs(title = "Female intensity", subtitle = "mu - rho/2 + w_shared - delta/2, posterior median")

decomposition <- (panel_shared | panel_delta) / (panel_male | panel_female) +
	patchwork::plot_annotation(title = "What each model component contributes")
save_figure(decomposition, "ssm_component_decomposition.png", 14, 12)

# ==========================================================
# 2. Observed points over fitted intensity
# ==========================================================
observed_panel <- function(column, count_column, title, point_color) {
	data <- sex_points_sf[sex_points_sf[[count_column]] > 0, , drop = FALSE]
	ggplot2::ggplot() + point_layer(column) + base_layers() + intensity_scale +
		ggplot2::geom_sf(
			data = data, ggplot2::aes(size = .data[[count_column]]),
			shape = 21, fill = NA, color = point_color, stroke = 0.4
		) +
		ggplot2::scale_size_area(max_size = 4, name = "Observed\ncount") +
		ggplot2::labs(title = title)
}
observed_overlay <- observed_panel("male_median", "male_count", "Male: observed vs fitted", "#2166ac") |
	observed_panel("female_median", "female_count", "Female: observed vs fitted", "#1b7837")
save_figure(observed_overlay, "ssm_observed_on_fitted_intensity.png", 14, 6.5)

# ==========================================================
# 3. Delta exceedance probability
# ==========================================================
# P(delta > 0) near 0.5 means no evidence for a local sex bias; values above
# 0.95 or below 0.05 mark locations where the sign of delta is well determined.
exceedance_map <- ggplot2::ggplot() + point_layer("p_delta_positive") + base_layers() +
	ggplot2::scale_color_gradient2(
		low = "#b2182b", mid = "white", high = "#2166ac", midpoint = 0.5,
		limits = c(0, 1), name = "P(delta > 0)"
	) +
	ggplot2::labs(
		title = "Posterior probability of male-leaning local bias",
		subtitle = "Values near 1 = likely male-leaning; near 0 = likely female-leaning; 0.5 = uncertain"
	)
save_figure(exceedance_map, "ssm_delta_exceedance_probability.png", 9, 8)

# ==========================================================
# 4. Hyperparameter posteriors against priors
# ==========================================================
# PC-prior densities for a 2-D Matern field, matching stage 01:
#   range: P(range < r0) = a  ->  density lambda * r^-2 * exp(-lambda / r), lambda = -log(a) * r0
#   sigma: P(sigma > s0) = a  ->  exponential with rate -log(a) / s0
# The rho prior is Normal(0, precision 0.25), i.e. SD 2.
marginal_names <- names(fit_v2$marginals.hyperpar)
find_marginal <- function(pattern) {
	fit_v2$marginals.hyperpar[[grep(pattern, marginal_names, fixed = TRUE, value = TRUE)[1]]]
}
pc_range_density <- function(x, r0, a) {
	lambda <- -log(a) * r0
	lambda * x^-2 * exp(-lambda / x)
}
pc_sigma_density <- function(x, s0, a) dexp(x, rate = -log(a) / s0)

parameter_specs <- list(
	list(label = "rho (log sex ratio)", marginal = fit_v2$marginals.fixed[["rho_v2"]],
		prior = function(x) dnorm(x, 0, 2)),
	list(label = "sigma shared (log-intensity SD)", marginal = find_marginal("Stdev for w_shared_v2"),
		prior = function(x) pc_sigma_density(x, 1, 0.5)),
	list(label = "range shared (m)", marginal = find_marginal("Range for w_shared_v2"),
		prior = function(x) pc_range_density(x, 1500, 0.5)),
	list(label = "sigma delta (log-intensity SD)", marginal = find_marginal("Stdev for delta_v2"),
		prior = function(x) pc_sigma_density(x, 0.5, 0.5)),
	list(label = "range delta (m)", marginal = find_marginal("Range for delta_v2"),
		prior = function(x) pc_range_density(x, 1500, 0.5))
)
prior_posterior <- do.call(rbind, lapply(parameter_specs, function(spec) {
	x <- spec$marginal[, 1]
	rbind(
		data.frame(parameter = spec$label, source = "Posterior", x = x, density = spec$marginal[, 2]),
		data.frame(parameter = spec$label, source = "Prior", x = x, density = spec$prior(x))
	)
}))
prior_posterior$parameter <- factor(prior_posterior$parameter, levels = vapply(parameter_specs, `[[`, "", "label"))
prior_plot <- ggplot2::ggplot(prior_posterior, ggplot2::aes(x, density, color = source, linetype = source)) +
	ggplot2::geom_line(linewidth = 0.7) +
	ggplot2::facet_wrap(~parameter, scales = "free", ncol = 2) +
	ggplot2::scale_color_manual(values = c(Posterior = "#176b5b", Prior = "grey40"), name = NULL) +
	ggplot2::scale_linetype_manual(values = c(Posterior = "solid", Prior = "dashed"), name = NULL) +
	ggplot2::labs(
		title = "Which parameters do the data identify?",
		subtitle = "Posteriors that depart from the prior are informed by the data",
		x = "Parameter value", y = "Density"
	) +
	ggplot2::theme_minimal(base_size = 10) +
	ggplot2::theme(legend.position = "bottom")
save_figure(prior_plot, "ssm_hyperparameters_vs_priors.png", 9, 8)

# ==========================================================
# 5. Observed vs fitted counts on a regular grid
# ==========================================================
# Fitted counts use the posterior mean intensity (the expected count). Because
# of Jensen's inequality these are expected to exceed observed totals overall
# (about 142-146%); the useful check here is whether the *spatial pattern*
# agrees, i.e. cells with more observed events also have more fitted events.
grid_size_m <- 600
grid <- sf::st_make_grid(study_boundary, cellsize = grid_size_m)
grid <- sf::st_sf(cell = seq_along(grid), geometry = grid)
cell_of <- function(points) {
	hit <- sf::st_intersects(points, grid)
	vapply(hit, function(i) if (length(i) > 0L) i[1] else NA_integer_, integer(1))
}
integration_points$cell <- cell_of(integration_points)
sex_points_sf$cell <- cell_of(sex_points_sf)

fitted_by_cell <- function(column) {
	keep <- !is.na(integration_points$cell)
	tapply(integration_points$weight[keep] * integration_points[[column]][keep], integration_points$cell[keep], sum)
}
observed_by_cell <- function(column) {
	keep <- !is.na(sex_points_sf$cell)
	tapply(sex_points_sf[[column]][keep], sex_points_sf$cell[keep], sum)
}
calibration <- do.call(rbind, lapply(
	list(
		list(sex = "Male", fitted = "male_events_m2", observed = "male_count"),
		list(sex = "Female", fitted = "female_events_m2", observed = "female_count")
	),
	function(spec) {
		fitted_counts <- fitted_by_cell(spec$fitted)
		observed_counts <- observed_by_cell(spec$observed)
		cells <- as.integer(names(fitted_counts))
		data.frame(
			sex = spec$sex,
			cell = cells,
			fitted = as.numeric(fitted_counts),
			observed = ifelse(as.character(cells) %in% names(observed_counts),
				observed_counts[as.character(cells)], 0)
		)
	}
))
calibration_stats <- do.call(rbind, lapply(split(calibration, calibration$sex), function(d) {
	data.frame(
		sex = d$sex[1],
		cells = nrow(d),
		observed_total = sum(d$observed),
		fitted_total = sum(d$fitted),
		spearman = suppressWarnings(stats::cor(d$observed, d$fitted, method = "spearman"))
	)
}))
utils::write.csv(calibration_stats, file.path(diagnostic_dir, "ssm_calibration_by_grid.csv"), row.names = FALSE)

calibration_plot <- ggplot2::ggplot(calibration, ggplot2::aes(fitted, observed)) +
	ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
	ggplot2::geom_point(alpha = 0.6, color = "#176b5b") +
	ggplot2::facet_wrap(~sex, scales = "free") +
	ggplot2::scale_x_continuous(trans = scales::pseudo_log_trans(base = 10)) +
	ggplot2::scale_y_continuous(trans = scales::pseudo_log_trans(base = 10)) +
	ggplot2::labs(
		title = paste0("Observed vs fitted events per ", grid_size_m, " m grid cell"),
		subtitle = "Dashed line = 1:1. Points left of it are fitted above observed (Jensen inflation)",
		x = "Fitted expected events", y = "Observed events"
	) +
	ggplot2::theme_minimal(base_size = 10)
save_figure(calibration_plot, "ssm_observed_vs_fitted_by_grid.png", 10, 5)

print(calibration_stats)
