# 11_spatial_cv.R: Spatial block cross-validation of the sex-contrast field.
# Run after 02_model_fit.R. Unique coordinates are split into contiguous spatial
# blocks (k-means on coordinates). For each block, both the full model (rho +
# delta) and the ratio-only model (rho) are refit without that block's events,
# but the Cox-process integral still covers the whole study area. The held-out
# score is the log probability of each event's observed sex given its location:
#   P(male | s) = plogis(rho + delta(s))   full model
#   P(male)     = plogis(rho)              ratio-only model
# A higher full-model score on held-out blocks means delta carries predictive
# information that transfers across space, not just a fit to the training data.
# Expect about 12 minutes per full-model fit, so roughly an hour for 5 folds.

suppressMessages(here::i_am("R scripts/11_spatial_cv.R"))

n_folds <- 5L
set.seed(20261105)

mesh_bundle <- readRDS(here::here("rds", "victoria_coha_spatial_distribution_ssm_mesh.rds"))
mesh <- mesh_bundle$ssm_mesh
spde_shared <- mesh_bundle$spde_shared
spde_delta <- mesh_bundle$spde_delta
sex_counts <- mesh_bundle$ssm_sex_counts
study_boundary <- mesh_bundle$study_boundary
study_crs <- sf::st_crs(mesh_bundle$crs_study_area)
fmesher::fm_crs(mesh) <- study_crs

sex_counts$fold <- stats::kmeans(sex_counts[, c("easting", "northing")], centers = n_folds, nstart = 20)$cluster
sex_points_sf <- sf::st_as_sf(sex_counts, coords = c("easting", "northing"), crs = study_crs, remove = FALSE)

fit_on <- function(train, with_delta) {
	male <- train[train$male_count > 0, , drop = FALSE]
	female <- train[train$female_count > 0, , drop = FALSE]
	delta_term <- if (with_delta) " + delta_v2 / 2" else ""
	delta_term_f <- if (with_delta) " - delta_v2 / 2" else ""
	components <- if (with_delta) {
		geometry ~ mu_v2(1) +
			rho_v2(1, model = "linear", mean.linear = 0, prec.linear = 0.25) +
			w_shared_v2(geometry, model = spde_shared) +
			delta_v2(geometry, model = spde_delta)
	} else {
		geometry ~ mu_v2(1) +
			rho_v2(1, model = "linear", mean.linear = 0, prec.linear = 0.25) +
			w_shared_v2(geometry, model = spde_shared)
	}
	obs_male <- inlabru::bru_obs(
		family = "cp",
		formula = stats::as.formula(paste0("geometry ~ mu_v2 + rho_v2 / 2 + w_shared_v2", delta_term)),
		data = male, samplers = study_boundary, domain = list(geometry = mesh),
		weights = male_count, tag = "male"
	)
	obs_female <- inlabru::bru_obs(
		family = "cp",
		formula = stats::as.formula(paste0("geometry ~ mu_v2 - rho_v2 / 2 + w_shared_v2", delta_term_f)),
		data = female, samplers = study_boundary, domain = list(geometry = mesh),
		weights = female_count, tag = "female"
	)
	inlabru::bru(components, obs_male, obs_female)
}

heldout_log_score <- function(fit, test, with_delta) {
	formula <- if (with_delta) ~ plogis(rho_v2 + delta_v2) else ~ plogis(rho_v2)
	p_male <- inlabru::predict(fit, newdata = test, formula = formula, n.samples = 500, seed = 20261105)$mean
	data.frame(
		log_score = test$male_count * log(p_male) + test$female_count * log(1 - p_male),
		events = test$male_count + test$female_count
	)
}

results <- do.call(rbind, lapply(seq_len(n_folds), function(k) {
	train <- sex_points_sf[sex_points_sf$fold != k, , drop = FALSE]
	test <- sex_points_sf[sex_points_sf$fold == k, , drop = FALSE]
	full <- heldout_log_score(fit_on(train, TRUE), test, TRUE)
	ratio_only <- heldout_log_score(fit_on(train, FALSE), test, FALSE)
	row <- data.frame(
		fold = k,
		heldout_events = sum(full$events),
		full_mean_log_score = sum(full$log_score) / sum(full$events),
		ratio_only_mean_log_score = sum(ratio_only$log_score) / sum(ratio_only$events)
	)
	row$full_minus_ratio_only <- row$full_mean_log_score - row$ratio_only_mean_log_score
	print(row)
	row
}))

total <- data.frame(
	fold = "all",
	heldout_events = sum(results$heldout_events),
	full_mean_log_score = stats::weighted.mean(results$full_mean_log_score, results$heldout_events),
	ratio_only_mean_log_score = stats::weighted.mean(results$ratio_only_mean_log_score, results$heldout_events)
)
total$full_minus_ratio_only <- total$full_mean_log_score - total$ratio_only_mean_log_score
results$fold <- as.character(results$fold)
results <- rbind(results, total)
print(results, digits = 4)
utils::write.csv(results, here::here("output", "diagnostics", "ssm_spatial_cv.csv"), row.names = FALSE)
