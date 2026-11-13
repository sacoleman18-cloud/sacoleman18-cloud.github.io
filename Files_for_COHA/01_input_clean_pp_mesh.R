# 01_input_clean_pp_mesh.R
# Run 00_clean_data.R first to prepare the cleaned-data RDS.
# The spatial and mesh RDS output contracts remain available to downstream analyses.

# ==========================================================
# Load required packages and set up environment
# ==========================================================
required_pkgs <- c(
  "dplyr", "here", "sf", "ggplot2", "patchwork", "ggspatial", "scales",
  "svglite", "spatstat.geom", "fmesher", "INLA"
)
missing_pkgs <- setdiff(required_pkgs, rownames(installed.packages()))
if (length(missing_pkgs) > 0) {
  install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
}
suppressPackageStartupMessages(invisible(lapply(
  setdiff(required_pkgs, c("spatstat.geom", "fmesher", "INLA")),
  library, character.only = TRUE
)))
suppressMessages(here::i_am("R scripts/01_input_clean_pp_mesh.R"))
dir.create(here::here("output", "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("output", "diagnostics"), recursive = TRUE, showWarnings = FALSE)

rds <- readRDS(here::here("rds", "victoria_coha_cleaned_data.rds"))

# NAD 1983 UTM Zone 10N, in metres.
crs_study_area <- sf::st_crs(26910)
# ==========================================================
# Prepare the cleaned data for mapping
# ==========================================================
# Assign the cleaned data frame to a variable
obs <- rds$cleaned_export

# Convert the cleaned data frame to an sf object with proper crs
obs_sf <- obs %>%
  dplyr::filter(!is.na(easting) & !is.na(northing)) %>%
  sf::st_as_sf(coords = c("easting", "northing"), 
    crs = crs_study_area, remove = FALSE)

# ==========================================================
# Load and prepare spatial layers for mapping
# ==========================================================
# Function to read and process spatial layers for the study area
read_study_layer <- function(filename) {
  layer <- sf::st_read(here::here("map_layers", filename), quiet = TRUE)
  if (is.na(sf::st_crs(layer))) {
	# Set the CRS to the study area CRS if it is not already defined
    layer <- sf::st_set_crs(layer, crs_study_area)
  }
  # Ensure the layer is valid and transformed to the study area CRS
  sf::st_make_valid(sf::st_transform(layer, crs_study_area))
}

# Reads in and defines the study boundary
study_boundary <- read_study_layer("Study area boundary.shp")
study_boundary <- sf::st_union(study_boundary) # Merge all geometries into a single geometry to simplify the boundary
study_boundary <- sf::st_sf(id = 1L, geometry = study_boundary) # Convert the unioned geometry back to an sf object with an ID column for consistency

# Reads in and clips the roads layer to the study area boundary
roads <- read_study_layer("CentreLine_trans.shp")
roads <- (sf::st_intersection(roads, study_boundary)) # Clip the centreline layer (Victoria, BC roads) to the study area boundary

# Limits observations to study area
keep <- lengths(sf::st_intersects(obs_sf, study_boundary)) > 0 # Keep only the observations that intersect with the study area boundary
obs_sf <- obs_sf[keep, , drop = FALSE] # Subset the observations to keep only those within the study area boundary
obs_xy <- sf::st_coordinates(obs_sf)[, 1:2, drop = FALSE] # Extract the x and y coordinates of the observations as a matrix

# Create a spatstat window object of Victoria, BC
study_window <- spatstat.geom::as.owin(study_boundary)

# These are individual sightings for the two map panels, including repeated
# coordinates. They are not the unique-coordinate, count-weighted points used
# by the likelihood; aggregation for that purpose takes place below.
male_sf <- obs_sf %>% dplyr::filter(sex == "male")
female_sf <- obs_sf %>% dplyr::filter(sex == "female")

# Define color ramps for male and female observations
male_cols <- c("#dbe9f6", "#08519c")
female_cols <- c("#fee0d2", "#cb181d")
year_limits <- range(obs_sf$year, na.rm = TRUE)

# Add the relevant objects to the in-memory RDS structure for future use
rds$obs_sf <- obs_sf
rds$study_boundary <- study_boundary
rds$roads <- roads
rds$study_window <- study_window
rds$year_limits <- year_limits
rds$male_cols <- male_cols
rds$female_cols <- female_cols
rds$crs_study_area <- as.numeric(crs_study_area$epsg)
rds$sex <- obs$sex

# Calculate the padded bounding box for the study area to use in map plotting
bbox_use <- sf::st_bbox(study_boundary) # Get the bounding box of the study area boundary
x_pad <- (bbox_use$xmax - bbox_use$xmin) * 0.01 # Calculate the padding for the x-axis
y_pad <- (bbox_use$ymax - bbox_use$ymin) * 0.01 # Calculate the padding for the y-axis
bbox_use <- sf::st_bbox(
	c(
		xmin = bbox_use$xmin - x_pad,
		ymin = bbox_use$ymin - y_pad,
		xmax = bbox_use$xmax + x_pad,
		ymax = bbox_use$ymax + y_pad
	),
	crs = crs_study_area
)
# Save the padded bounding box into the RDS for future use
rds$bbox_use <- bbox_use

# ==========================================================
# Build the final map figure
# ==========================================================
# Define a base theme for the ggplot maps to ensure consistent styling across the panels
base_theme <- ggplot2::theme_minimal(base_size = 10) +
	ggplot2::theme(
		panel.grid.major = ggplot2::element_blank(),
		panel.grid.minor = ggplot2::element_blank(),
		legend.position = "bottom",
		legend.box = "horizontal",
		legend.title = ggplot2::element_text(size = 8),
		legend.text = ggplot2::element_text(size = 7),
		plot.title = ggplot2::element_text(face = "bold", size = 11),
		axis.title = ggplot2::element_blank(),
		axis.text = ggplot2::element_blank(),
		axis.ticks = ggplot2::element_blank(),
		axis.line = ggplot2::element_blank()
	)
	
# Function that builds a single panel of the map for male/female observations
build_panel <- function(points_sf, title_text, legend_title, ramp) {
  ggplot2::ggplot() +
    # Coordinate system
    ggplot2::coord_sf(
      crs = crs_study_area,
      xlim = c(bbox_use$xmin, bbox_use$xmax),
      ylim = c(bbox_use$ymin, bbox_use$ymax),
      expand = FALSE
    ) +
    # Theme
    base_theme +
    # Roads
    ggplot2::geom_sf(data = roads, color = "grey55", linewidth = 0.2, alpha = 0.65) +
    # Study Boundary
    ggplot2::geom_sf(data = study_boundary, fill = NA, color = "black", linewidth = 0.6) +
    # Observation Points
    ggplot2::geom_sf(
      data = points_sf,
      ggplot2::aes(fill = year),
      shape = 21,
      color = "black",
      stroke = 0.25,
      size = 1.8,
      alpha = 0.8
    ) +
    # Color Scale
    ggplot2::scale_fill_gradientn(
      colors = ramp,
      limits = year_limits,
      breaks = scales::pretty_breaks(5),
      name = legend_title
    ) +
    # Scale Bar
    ggspatial::annotation_scale(
      location = "bl",
      width_hint = 0.22,
      line_width = 0.35,
      text_cex = 0.7
    ) +
    # North Arrow
    ggspatial::annotation_north_arrow(
      location = "tr",
      which_north = "true",
      style = ggspatial::north_arrow_fancy_orienteering(text_size = 7),
      height = grid::unit(0.9, "cm"),
      width = grid::unit(0.9, "cm"),
      pad_x = grid::unit(0.15, "cm"),
      pad_y = grid::unit(0.15, "cm")
    ) +
    # Title
    ggplot2::ggtitle(title_text)
}
# Build the figure for male and female observation points
f1 <- suppressMessages((
	build_panel(male_sf, "A. Male", "Male year", male_cols)
) + (
	build_panel(female_sf, "B. Female", "Female year", female_cols)
) +
	patchwork::plot_layout(ncol = 2, guides = "collect") &
	ggplot2::theme(legend.position = "bottom"))

# ==========================================================
# Save the final figure in multiple formats and save the updated RDS
# ==========================================================

figure_output_dir <- here::here("output", "figures") 

png_out <- here::here(figure_output_dir, "Victoria_COHA_dist_mf.png")
tiff_out <- file.path(figure_output_dir, "Victoria_COHA_dist_mf.tiff")
svg_out <- file.path(figure_output_dir, "Victoria_COHA_dist_mf.svg")

ggplot2::ggsave(png_out, plot = f1, width = 9, height = 6.5, units = "in", dpi = 350, bg = "white")
ggplot2::ggsave(tiff_out, plot = f1, width = 9, height = 6.5, units = "in", dpi = 350, compression = "lzw", bg = "white")
ggplot2::ggsave(svg_out, plot = f1, width = 9, height = 6.5, units = "in", device = svglite::svglite, bg = "white")

saveRDS(rds, here::here("rds","victoria_coha_spatial_distribution.rds"))

# ==========================================================
# Mesh presets
# ==========================================================
range_prior_center <- 1500 # 1500 m based off of 7 km2 home range
max_edge <- range_prior_center / 5 # Maximum edge length for the mesh elements
mesh_offset <- 0.3 * max_edge # Offset distance for buffering the study boundary
mesh_cutoff <- 75 # Minimum allowed distance between mesh nodes, set manually
mesh_min_angle <- c(28, 21) # Minimum angles for the mesh triangles (in degrees)

# ==========================================================
# Construct the mesh domain and boundary segments for the study area
# ==========================================================
# Extract the boundary coordinates from the study area geometry
boundary_xy <- sf::st_coordinates(sf::st_geometry(study_boundary))[, c("X", "Y"), drop = FALSE]
# Use the unique boundary coordinates as the initial mesh seed points
mesh_seed <- unique(boundary_xy)
# Construct the mesh domain by buffering the study boundary with the mesh offset
mesh_domain <- sf::st_sf(
	geometry = sf::st_make_valid(
		sf::st_buffer(sf::st_geometry(study_boundary), dist = mesh_offset)
	)
)
# Extract the coordinates of the buffered mesh domain boundary
boundary_coordinates <- sf::st_coordinates(
	sf::st_cast(sf::st_geometry(mesh_domain), "MULTIPOLYGON")
)
# ==========================================================
# Construct the boundary rings for the mesh
# ==========================================================
ring_groups <- interaction(
	boundary_coordinates[, "L1"],
	boundary_coordinates[, "L2"],
	drop = TRUE
)
# Split the boundary coordinates into separate rings based on the interaction of L1 and L2
ring_rows <- split(seq_len(nrow(boundary_coordinates)), ring_groups)
# Construct the boundary segments for each ring separately
boundary_segments <- lapply(
	ring_rows,
	function(rows) {
		ring_xy <- boundary_coordinates[rows, c("X", "Y"), drop = FALSE]
		if (nrow(ring_xy) > 1L && all(ring_xy[1, ] == ring_xy[nrow(ring_xy), ])) {
			ring_xy <- ring_xy[-nrow(ring_xy), , drop = FALSE]
		}
		# Construct the boundary segment for the current ring using fmesher
		fmesher::fm_segm(loc = ring_xy, is.bnd = TRUE)
	}
)
# Combine all boundary segments into a single mesh boundary object
mesh_boundary <- do.call(fmesher::fm_segm, boundary_segments)
# Construct the 2D mesh using the boundary and seed points
mesh <- fmesher::fm_mesh_2d_inla(
	loc = mesh_seed,
	boundary = list(mesh_boundary),
	offset = NULL,
	max.edge = max_edge,
	min.angle = mesh_min_angle,
	cutoff = mesh_cutoff
)
# ==========================================================
# Check that the mesh has no observation coordinates as vertices
# ==========================================================
mesh_vertices <- mesh$loc[, 1:2, drop = FALSE] # Extract the 2D coordinates of the mesh vertices
mesh_vertex_keys <- sprintf("%.17g:%.17g", mesh_vertices[, 1], mesh_vertices[, 2])
observation_keys <- sprintf("%.17g:%.17g", obs_xy[, 1], obs_xy[, 2])
observation_vertex_overlap <- any(observation_keys %in% mesh_vertex_keys)
stopifnot(!observation_vertex_overlap)
# ==========================================================
# Pool all years and preserve repeated sightings as sex counts per exact coordinate
# ==========================================================
sex_known <- obs_sf$sex %in% c("male", "female")
sex_counts_input <- data.frame(
	easting = obs_xy[sex_known, 1],
	northing = obs_xy[sex_known, 2],
	sex = as.character(obs_sf$sex[sex_known]),
	count = 1L
)
# Each row above contributes one sighting. Summing by exact coordinate and sex
# preserves repeated events as counts instead of discarding them as duplicates.
# The posterior-marginal summarizer in the fitting script is not an aggregation
# function and must not be used here.
sex_counts_long <- stats::aggregate(
	count ~ easting + northing + sex,
	data = sex_counts_input,
	FUN = sum
)
# Reshape the aggregated sex counts into a wide format with separate columns for male and female counts
sex_counts <- stats::reshape(
	sex_counts_long,
	idvar = c("easting", "northing"), # Identifier variables for reshaping
	timevar = "sex", # Variable that defines the time dimension (here used for sex)
	direction = "wide", # Reshape to wide format
	v.names = "count" # Name of the value variable to reshape
)
names(sex_counts)[names(sex_counts) == "count.male"] <- "male_count"
names(sex_counts)[names(sex_counts) == "count.female"] <- "female_count"
sex_counts$male_count[is.na(sex_counts$male_count)] <- 0L
sex_counts$female_count[is.na(sex_counts$female_count)] <- 0L
sex_counts$total_count <- sex_counts$male_count + sex_counts$female_count
# ==========================================================
# Define SPDE models for shared and delta spatial effects
# ==========================================================
# Shared spatial effect SPDE model
spde_shared <- INLA::inla.spde2.pcmatern(
	mesh = mesh,
	alpha = 2, # Smoothness parameter for the Matern covariance function
	constr = TRUE, # Apply sum-to-zero constraint on the spatial effect
	prior.range = c(range_prior_center, 0.5), # Prior for the spatial range parameter
	prior.sigma = c(1, 0.5) # Prior for the marginal standard deviation of the spatial effect
)
# Delta spatial effect SPDE model
spde_delta <- INLA::inla.spde2.pcmatern(
	mesh = mesh,
	alpha = 2,
	constr = TRUE,
	prior.range = c(range_prior_center, 0.5),
	prior.sigma = c(0.5, 0.5) # Prior set to 0.5 for delta
)
# ==========================================================
# Compute triangle centers and inner edges for the mesh
# ==========================================================
# Later inlabru components attach these fields as w_shared(s) and delta(s)/2:
# log(lambda_male) = mu + w_shared + delta/2
# log(lambda_female) = mu + w_shared - delta/2
triangles <- mesh$graph$tv # Triangle vertex indices for the mesh
mesh_xy <- mesh$loc[, 1:2, drop = FALSE] # Extract the x and y coordinates of the mesh vertices
# Compute the coordinates of the triangle centers
triangle_centers <- cbind(
	(mesh_xy[triangles[, 1], 1] + mesh_xy[triangles[, 2], 1] +
		mesh_xy[triangles[, 3], 1]) / 3,
	(mesh_xy[triangles[, 1], 2] + mesh_xy[triangles[, 2], 2] +
		mesh_xy[triangles[, 3], 2]) / 3
)
# Convert triangle centers to an sf object for spatial operations
triangle_centers_sf <- sf::st_as_sf(
	data.frame(
		easting = triangle_centers[, 1],
		northing = triangle_centers[, 2]
	),
	coords = c("easting", "northing"),
	crs = crs_study_area
)
# Identify triangles whose centers are inside the study boundary
inner_triangle <- lengths(sf::st_intersects(triangle_centers_sf, study_boundary)) > 0L
# Extract the triangles that are fully inside the study boundary
inner_triangles <- triangles[inner_triangle, 1:3, drop = FALSE]
# Compute the inner edges of the triangles that are fully inside the study boundary
inner_edge_index <- rbind(
	inner_triangles[, c(1, 2), drop = FALSE],
	inner_triangles[, c(2, 3), drop = FALSE],
	inner_triangles[, c(3, 1), drop = FALSE]
)
# Remove duplicate edges and ensure consistent ordering of vertex indices
inner_edge_index <- unique(cbind(
	pmin(inner_edge_index[, 1], inner_edge_index[, 2]),
	pmax(inner_edge_index[, 1], inner_edge_index[, 2])
))
# Compute the lengths of the inner edges
inner_edge_lengths <- sqrt(rowSums(
	(mesh_xy[inner_edge_index[, 1], , drop = FALSE] -
		mesh_xy[inner_edge_index[, 2], , drop = FALSE])^2
))
# Compute the lengths of the sides of the inner triangles
inner_side_a <- sqrt(rowSums((mesh_xy[inner_triangles[, 2], , drop = FALSE] -
	mesh_xy[inner_triangles[, 3], , drop = FALSE])^2))
inner_side_b <- sqrt(rowSums((mesh_xy[inner_triangles[, 1], , drop = FALSE] -
	mesh_xy[inner_triangles[, 3], , drop = FALSE])^2))
inner_side_c <- sqrt(rowSums((mesh_xy[inner_triangles[, 1], , drop = FALSE] -
	mesh_xy[inner_triangles[, 2], , drop = FALSE])^2))
# Compute the angles of the inner triangles using the law of cosines
inner_triangle_angles <- cbind(
	acos(pmax(-1, pmin(1, (inner_side_b^2 + inner_side_c^2 - inner_side_a^2) /
		(2 * inner_side_b * inner_side_c)))),
	acos(pmax(-1, pmin(1, (inner_side_a^2 + inner_side_c^2 - inner_side_b^2) /
		(2 * inner_side_a * inner_side_c)))),
	acos(pmax(-1, pmin(1, (inner_side_a^2 + inner_side_b^2 - inner_side_c^2) /
		(2 * inner_side_a * inner_side_b))))
) * 180 / pi
# Further compute summary statistics for the inner triangles and edges
minimum_triangle_angle <- min(inner_triangle_angles)
inner_edge_median <- stats::median(inner_edge_lengths)
inner_edge_max <- max(inner_edge_lengths)
inner_edge_uniformity_ratio <- inner_edge_max / inner_edge_median
inner_edge_over_2x <- any(inner_edge_lengths > 2 * max_edge)
stopifnot(inner_edge_median <= range_prior_center / 5)

# ==========================================================
# Store mesh settings and diagnostics
# ==========================================================
mesh_settings <- list(
	crs = crs_study_area,
	mesh_seed_source = "study_boundary polygon vertices",
	mesh_offset_m = mesh_offset,
	max_edge_m = max_edge,
	cutoff_m = mesh_cutoff,
	min_angle = mesh_min_angle,
	shared_prior_range = c(range_prior_center, 0.5),
	shared_prior_sigma = c(1, 0.5),
	delta_prior_range = c(range_prior_center, 0.5),
	delta_prior_sigma = c(0.5, 0.5)
)
mesh_diagnostics <- data.frame(
	metric = c(
		"observation_count", "unique_coordinate_count", "mesh_vertex_count", "mesh_triangle_count",
		"inner_triangle_count", "outer_extension_m", "max_edge_m", "cutoff_m",
		"minimum_inner_triangle_angle_deg", "inner_edge_min_m", "inner_edge_median_m",
		"inner_edge_95th_percentile_m", "inner_edge_max_m", "inner_edge_max_to_median_ratio",
		"inner_edge_exceeds_2x_max_edge", "observation_coincides_with_mesh_vertex"
	),
	value = c(
		nrow(obs_xy), nrow(sex_counts), nrow(mesh$loc), nrow(triangles),
		sum(inner_triangle), mesh_offset, max_edge, mesh_cutoff,
		minimum_triangle_angle, min(inner_edge_lengths), inner_edge_median,
		unname(stats::quantile(inner_edge_lengths, 0.95)), inner_edge_max,
		inner_edge_uniformity_ratio, inner_edge_over_2x, observation_vertex_overlap
	)
)
# ==========================================================
# Compute mesh edges and create spatial representation
# ==========================================================
# Identify unique edges of the mesh triangles
mesh_edges <- unique(cbind(
	pmin(
		c(triangles[, 1], triangles[, 2], triangles[, 3]),
		c(triangles[, 2], triangles[, 3], triangles[, 1])
	),
	pmax(
		c(triangles[, 1], triangles[, 2], triangles[, 3]),
		c(triangles[, 2], triangles[, 3], triangles[, 1])
	)
))
# Create an sf object representing the mesh edges
mesh_edges_sf <- sf::st_sf(
	geometry = sf::st_sfc(
		lapply(
			seq_len(nrow(mesh_edges)),
			function(edge_index) {
				sf::st_linestring(mesh_xy[mesh_edges[edge_index, ], , drop = FALSE])
			}
		),
		crs = crs_study_area
	)
)
# ==========================================================
# Plot the mesh and overlay the study boundary, mesh domain, and observation points and save
# ==========================================================
mesh_plot <- suppressMessages(ggplot2::ggplot() +
	ggplot2::geom_sf(data = mesh_edges_sf, color = "grey75", linewidth = 0.15) +
	ggplot2::geom_sf(data = mesh_domain, fill = NA, color = "#b8860b", linetype = "dashed", linewidth = 0.5) +
	ggplot2::geom_sf(data = study_boundary, fill = NA, color = "black", linewidth = 0.65) +
	ggplot2::geom_sf(data = obs_sf, color = "#176b5b", size = 0.7, alpha = 0.7) +
	ggplot2::coord_sf(datum = NA) +
	ggplot2::labs(
		title = "Victoria marked-LGCP domain-driven mesh",
		subtitle = paste0("Boundary seeds; 90 m outer extension; max edge ", max_edge, " m"),
		x = "Easting (m)",
		y = "Northing (m)"
	) +
	ggplot2::theme_minimal())

diagnostics_output_dir <- here::here("output", "diagnostics")

mesh_plot_path <- file.path(figure_output_dir, "ssm_mesh_diagnostic.png")
mesh_diagnostics_path <- file.path(diagnostics_output_dir, "ssm_mesh_diagnostics.csv")
mesh_rds_path <- here::here("rds", "victoria_coha_spatial_distribution_ssm_mesh.rds")
ggplot2::ggsave(mesh_plot_path, plot = mesh_plot, width = 9, height = 8, units = "in", dpi = 300, bg = "white")
utils::write.csv(mesh_diagnostics, mesh_diagnostics_path, row.names = FALSE)

rds$ssm_mesh <- mesh
rds$spde_shared <- spde_shared
rds$spde_delta <- spde_delta
rds$ssm_mesh_domain <- mesh_domain
rds$ssm_mesh_settings <- mesh_settings
rds$ssm_sex_counts <- sex_counts
saveRDS(rds, mesh_rds_path)



# Read and clip the centreline exactly as in 01_input_clean_pp_mesh.R
roads <- sf::st_read(here::here("map_layers", "CentreLine_trans.shp"), quiet = TRUE)
if (is.na(sf::st_crs(roads))) roads <- sf::st_set_crs(roads, crs_study_area)
roads <- sf::st_transform(roads, crs_study_area)

# Inspect what's in it
print(head(roads, 10))          # attribute table — look for odd rows
print(summary(sf::st_geometry_type(roads)))

# Plot every line segment, colored uniformly so outliers stand out spatially
p <- ggplot2::ggplot() +
  ggplot2::geom_sf(data = roads, color = "steelblue", linewidth = 0.3) +
  ggplot2::coord_sf(expand = TRUE) +
  ggplot2::labs(title = "CentreLine_trans.shp raw check") +
  ggplot2::theme_minimal()

ggplot2::ggsave(here::here("output", "figures", "roads_check.png"),
                plot = p, width = 9, height = 8, units = "in", dpi = 300, bg = "white")
