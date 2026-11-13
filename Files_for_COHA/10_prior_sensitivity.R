# 10_prior_sensitivity.R: Check how much the PC-prior choices drive the results.
# Run after 02_model_fit.R. Refits the full marked LGCP on the same mesh with
# tighter and looser PC priors for both spatial fields, then compares the key
# posteriors and the fitted delta surface with the baseline fit. Each refit
# takes on the order of 10 minutes. Mesh-resolution sensitivity needs a new
# mesh from stage 01 and is not covered here.

suppressMessages(here::i_am("R scripts/10_prior_sensitivity.R"))

mesh_bundle <- readRDS(here::here("rds", "victoria_coha_spatial_distribution_ssm_mesh.rds"))
baseline <- readRDS(here::here("rds", "victoria_coha_ssm_delta_predictions_v2.rds"))$fit_v2
mesh <- mesh_bundle$ssm_mesh
sex_counts <- mesh_bundle$ssm_sex_counts
study_boundary <- mesh_bundle$study_boundary
study_crs <- sf::st_crs(mesh_bundle$crs_study_area)
fmesher::fm_crs(mesh) <- study_crs

sex_points_sf <- sf::st_as_sf(sex_counts, coords = c("easting", "northing"), crs = study_crs, remove = FALSE)
male_points <- sex_points_sf[sex_points_sf$male_count > 0, , drop = FALSE]
female_points <- sex_points_sf[sex_points_sf$female_count > 0, , drop = FALSE]

# Baseline priors from stage 01: range P(range < 1500 m) = 0.5; sigma_shared
# P(sigma > 1) = 0.5; sigma_delta P(sigma > 0.5) = 0.5.
scenarios <- list(
	tight = list(range = 750, sigma_shared = 0.5, sigma_delta = 0.25),
	loose = list(range = 3000, sigma_shared = 2, sigma_delta = 1)
)

fit_scenario <- function(s) {
	spde_shared <- INLA::inla.spde2.pcmatern(
		mesh = mesh, alpha = 2, constr = TRUE,
		prior.range = c(s$range, 0.5), prior.sigma = c(s$sigma_shared, 0.5)
	)
	spde_delta <- INLA::inla.spde2.pcmatern(
		mesh = mesh, alpha = 2, constr = TRUE,
		prior.range = c(s$range, 0.5), prior.sigma = c(s$sigma_delta, 0.5)
	)
	components <- geometry ~
		mu_v2(1) +
		rho_v2(1, model = "linear", mean.linear = 0, prec.linear = 0.25) +
		w_shared_v2(geometry, model = spde_shared) +
		delta_v2(geometry, model = spde_delta)
	obs_male <- inlabru::bru_obs(
		family = "cp", formula = geometry ~ mu_v2 + rho_v2 / 2 + w_shared_v2 + delta_v2 / 2,
		data = male_points, samplers = study_boundary, domain = list(geometry = mesh),
		weights = male_count, tag = "male"
	)
	obs_female <- inlabru::bru_obs(
		family = "cp", formula = geometry ~ mu_v2 - rho_v2 / 2 + w_shared_v2 - delta_v2 / 2,
		data = female_points, samplers = study_boundary, domain = list(geometry = mesh),
		weights = female_count, tag = "female"
	)
	inlabru::bru(
		components, obs_male, obs_female,
		options = list(control.compute = list(waic = TRUE, dic = TRUE))
	)
}

summarize_fit <- function(name, fit) {
	hyper <- fit$marginals.hyperpar
	q <- function(marginal) INLA::inla.qmarginal(c(0.5, 0.025, 0.975), marginal)
	pick <- function(pattern) hyper[[grep(pattern, names(hyper), fixed = TRUE, value = TRUE)[1]]]
	rows <- list(
		exp_rho = INLA::inla.tmarginal(exp, fit$marginals.fixed[["rho_v2"]]),
		sigma_shared = pick("Stdev for w_shared_v2"),
		range_shared_m = pick("Range for w_shared_v2"),
		sigma_delta = pick("Stdev for delta_v2"),
		range_delta_m = pick("Range for delta_v2")
	)
	out <- do.call(rbind, lapply(names(rows), function(p) {
		v <- q(rows[[p]])
		data.frame(scenario = name, parameter = p, median = v[1], lower_95 = v[2], upper_95 = v[3])
	}))
	rbind(out, data.frame(scenario = name, parameter = "dic",
		median = fit$dic$dic, lower_95 = NA_real_, upper_95 = NA_real_))
}

fits <- c(list(baseline = baseline), lapply(scenarios, fit_scenario))
summary_table <- do.call(rbind, Map(summarize_fit, names(fits), fits))
rownames(summary_table) <- NULL

# Both fits use the same mesh, so node-level delta means line up. A correlation
# near 1 means the mapped segregation pattern is insensitive to the prior.
baseline_delta <- baseline$summary.random$delta_v2$mean
delta_agreement <- data.frame(
	scenario = names(scenarios),
	delta_mean_correlation_with_baseline = vapply(
		fits[names(scenarios)],
		function(f) stats::cor(baseline_delta, f$summary.random$delta_v2$mean),
		numeric(1)
	),
	row.names = NULL
)

print(summary_table, digits = 4)
print(delta_agreement, digits = 4)
utils::write.csv(summary_table, here::here("output", "diagnostics", "ssm_prior_sensitivity.csv"), row.names = FALSE)
utils::write.csv(delta_agreement, here::here("output", "diagnostics", "ssm_prior_sensitivity_delta_agreement.csv"), row.names = FALSE)
