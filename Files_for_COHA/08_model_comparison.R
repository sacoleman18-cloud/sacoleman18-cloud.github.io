# 08_model_comparison.R: Test whether the spatial sex-contrast field delta is needed.
# Run after 02_model_fit.R. Fits two nested simpler models on the same mesh,
# data, and Cox-process likelihood, then compares them with the saved full model:
#   M0: no sex difference          mu + w_shared
#   M1: constant sex ratio only    mu + w_shared +/- rho/2
#   M2: full marked LGCP           mu + w_shared +/- rho/2 +/- delta/2 (from 02)
# Fitting takes roughly 10 minutes per model.

suppressMessages(here::i_am("R scripts/08_model_comparison.R"))

mesh_bundle <- readRDS(here::here("rds", "victoria_coha_spatial_distribution_ssm_mesh.rds"))
mesh <- mesh_bundle$ssm_mesh
spde_shared <- mesh_bundle$spde_shared
sex_counts <- mesh_bundle$ssm_sex_counts
study_boundary <- mesh_bundle$study_boundary
study_crs <- sf::st_crs(mesh_bundle$crs_study_area)
fmesher::fm_crs(mesh) <- study_crs

sex_points_sf <- sf::st_as_sf(
	sex_counts,
	coords = c("easting", "northing"),
	crs = study_crs,
	remove = FALSE
)
male_points <- sex_points_sf[sex_points_sf$male_count > 0, , drop = FALSE]
female_points <- sex_points_sf[sex_points_sf$female_count > 0, , drop = FALSE]

make_obs <- function(sex, formula) {
	inlabru::bru_obs(
		family = "cp",
		formula = formula,
		data = if (sex == "male") male_points else female_points,
		samplers = study_boundary,
		domain = list(geometry = mesh),
		weights = if (sex == "male") male_points$male_count else female_points$female_count,
		tag = sex
	)
}

fit_model <- function(components, male_formula, female_formula) {
	start <- proc.time()
	fit <- inlabru::bru(
		components,
		make_obs("male", male_formula),
		make_obs("female", female_formula),
		options = list(control.compute = list(waic = TRUE, dic = TRUE))
	)
	list(fit = fit, seconds = unname((proc.time() - start)[["elapsed"]]))
}

m0 <- fit_model(
	geometry ~ mu(1) + w_shared(geometry, model = spde_shared),
	geometry ~ mu + w_shared,
	geometry ~ mu + w_shared
)
m1 <- fit_model(
	geometry ~ mu(1) +
		rho(1, model = "linear", mean.linear = 0, prec.linear = 0.25) +
		w_shared(geometry, model = spde_shared),
	geometry ~ mu + rho / 2 + w_shared,
	geometry ~ mu - rho / 2 + w_shared
)

# Full model values come from the saved diagnostics written by 02_model_fit.R.
full_diag <- utils::read.csv(here::here("output", "diagnostics", "ssm_fit_diagnostics_v2.csv"))

criteria <- function(name, description, fit, seconds) {
	data.frame(
		model = name,
		description = description,
		waic = fit$waic$waic,
		dic = fit$dic$dic,
		runtime_seconds = seconds,
		row.names = NULL
	)
}
comparison <- rbind(
	criteria("M0", "No sex difference (shared field only)", m0$fit, m0$seconds),
	criteria("M1", "Constant sex ratio (rho), no spatial delta", m1$fit, m1$seconds),
	data.frame(
		model = "M2",
		description = "Full marked LGCP (rho + delta)",
		waic = full_diag$waic,
		dic = full_diag$dic,
		runtime_seconds = full_diag$fit_runtime_seconds
	)
)
comparison$delta_dic_vs_best <- comparison$dic - min(comparison$dic)
comparison$delta_waic_vs_best <- comparison$waic - min(comparison$waic)

# For "cp" fits WAIC/DIC are computed from the integration-point pseudo
# observations, so treat them as relative comparisons between models that share
# the same mesh and likelihood, not as absolute predictive scores. A DIC drop
# of more than about 10 for M2 versus M1 is strong support for spatial delta.
print(comparison, digits = 8)
utils::write.csv(
	comparison,
	here::here("output", "diagnostics", "ssm_model_comparison.csv"),
	row.names = FALSE
)
