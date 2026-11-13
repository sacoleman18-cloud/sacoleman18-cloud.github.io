# 00_clean_data.R
# Clean observations and prepare the RDS used by 01_input_clean_pp_mesh.R.
# Stage 01 cleaner for GeorefCOHA non-breeding sightings_revised 24 Jan 2023 (002).xlsx
# Parses time strings to HH:MM format, trims whitespace, and converts 3 digit numbers to 
# 4 digits from raw start and end times
# Cleans start and end times to total minutes since midnight
# Uses janitor to clean column names to snakecase and normalize missing values
# Trims whitespace from character columns and converts empty strings to NA
# Fills missing dates using year, month, and day components when available
# Flags records for day columns with 0, duplicate record numbers, duplicate coordinates, 
# duplicate coordinates with the same date, and duplicate coordinates with the same date 
# and time_start
# -------------------------------------------------------------------------------------------------------
# Exports cleaned data to GeorefCOHA_main_data_cleaned.csv, integrity summary to 
# output/diagnostics/data_integrity_summary.csv,
# and flagged rows to output/diagnostics/data_integrity_flagged_rows.csv


# ==========================================================
# Load required packages and set up environment
# ==========================================================
required_pkgs <- c(
  "readxl", "dplyr", "janitor", "stringr", "lubridate", "readr", "here"
)
missing_pkgs <- setdiff(required_pkgs, rownames(installed.packages()))
if (length(missing_pkgs) > 0) {
  install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
}
suppressPackageStartupMessages(invisible(lapply(required_pkgs, library, character.only = TRUE)))
suppressMessages(here::i_am("R scripts/00_clean_data.R"))
dir.create(here::here("output", "diagnostics"), recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("output", "diagnostics", "data_integrity"), recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("rds"), recursive = TRUE, showWarnings = FALSE)

# ==========================================================
# Set up file paths for output
# ==========================================================
output_integrity_summary <- here::here("output", "diagnostics", "data_integrity", "data_integrity_summary.csv")
output_integrity_rows <- here::here("output", "diagnostics", "data_integrity", "data_integrity_flagged_rows.csv")
output_rds <- here::here("rds", "victoria_coha_cleaned_data.rds")

# ==========================================================
# Define utility functions for data cleaning and processing
# ==========================================================

# Parse time strings in HH:MM format to standardized HH:MM or NA
parse_hhmm <- function(x) {
  # Convert to character and trim whitespace (handles empty strings too)
  x_chr <- trimws(as.character(x))
  # Identify empty/NA entries and force them to NA
  is_empty <- is.na(x_chr) | x_chr == "" 
  # Pad 3-digit numbers to 4 digits
  len <- nchar(x_chr[!is_empty])
  x_chr[!is_empty][len == 3] <- paste0("0", x_chr[!is_empty][len == 3]) 
  # Format: Insert colon after 2nd digit
  # If length is not 4 (unexpected), return NA to be safe
  x_chr[!is_empty & nchar(x_chr) != 4] <- NA_character_
  # Construct final string
  result <- ifelse(
    is_empty | nchar(x_chr) != 4, 
    NA_character_, 
    sprintf("%s:%s", substr(x_chr, 1, 2), substr(x_chr, 3, 4))
  )
  return(result)
}

# Convert HH:MM time strings to total minutes since midnight, handling NA values
to_minutes <- function(x_hhmm) {
  # Return total minutes since midnight for valid HH:MM strings, otherwise NA
  ifelse(
    is.na(x_hhmm),
    NA_real_,
    as.integer(substr(x_hhmm, 1, 2)) * 60 + as.integer(substr(x_hhmm, 4, 5))
  )
}

# =========================================================
# Load and clean the raw data
# =========================================================
raw_data <- readxl::read_excel(here::here("GeorefCOHA non-breeding sightings_revised 24 Jan 2023 (002).xlsx"), 
                                sheet = "Main data set", 
                                guess_max = 1258) 
# Clean and standardize column names, and normalize missing values in character columns
cleaned_data <- raw_data %>%
  janitor::clean_names(case = "snake") %>%
  dplyr::mutate(
    # Trim whitespace and normalize missing values in all character columns
    dplyr::across(where(is.character), ~ stringr::str_squish(.x)),
    # Convert empty strings to NA in all character columns
    dplyr::across(where(is.character), ~ na_if(.x, ""))
  )

# Standardize and clean key columns in the dataset
cleaned_data <- cleaned_data %>%
dplyr::rename(
    month = mo,
    day = dy,
    year = yr,
    band_color = b_colou
  ) %>%
  dplyr::mutate(
    record_number = suppressWarnings(as.integer(record_number)),
    month = suppressWarnings(as.integer(month)),
    day = suppressWarnings(as.integer(day)),
    year = suppressWarnings(as.integer(year)),
    band_color = toupper(trimws(as.character(band_color))),
    row_index = dplyr::row_number(),
    record_number = suppressWarnings(as.integer(record_number)),
    date_raw = date,
    time_start_raw = time_start,
    time_end_raw = time_end,
    time_start = parse_hhmm(time_start),
    time_end = parse_hhmm(time_end),
    study_area = ifelse(is.na(study_area), NA_character_, toupper(trimws(as.character(study_area)))),
    easting = suppressWarnings(as.numeric(easting)),
    northing = suppressWarnings(as.numeric(northing))
  )

# Parse and standardize the date column using both the raw date and the 
# year/month/day components
cleaned_data$date <- suppressWarnings(as.Date(na_if(trimws(as.character(cleaned_data$date)), ""), format = "%m/%d/%Y"))
date_from_parts <- suppressWarnings(lubridate::make_date(cleaned_data$year, cleaned_data$month, cleaned_data$day))
cleaned_data$date <- dplyr::coalesce(cleaned_data$date, date_from_parts)

# Standardize and clean the band_color column and create the sex column, 
# and shift the sex column to the left of the dataset
cleaned_data <- cleaned_data %>%
  dplyr::mutate(
    sex = dplyr::case_when(
      band_color == "B" ~ "male",
      band_color == "R" ~ "female",
      TRUE ~ NA_character_
    )
  ) %>%
  dplyr::relocate(sex, .after = band_color)

time_start_min <- to_minutes(cleaned_data$time_start)  # Assign total minutes since midnight for time_start
time_end_min <- to_minutes(cleaned_data$time_end) # Assign total minutes since midnight for time_end

# =========================================================
# Data integrity checks and flagging
# =========================================================
flag_records <- list()

# Function to add a flag record for data quality checks
add_flag <- function(idx, check_message) {
  idx <- as.integer(unique(idx)) # Ensure the index is unique and integer
  idx <- idx[is.finite(idx) & idx >= 1 & idx <= nrow(cleaned_data)] # Keep only valid row indices within the range of the cleaned data
  if (length(idx) == 0) {
    return(invisible(NULL))
  }
  # Construct and append the flag record for the specified indices
  flag_records[[length(flag_records) + 1L]] <<- data.frame(
    row_index = cleaned_data$row_index[idx],
    record_number = cleaned_data$record_number[idx],
    band_color = cleaned_data$band_color[idx],
    sex = cleaned_data$sex[idx],
    month = cleaned_data$month[idx],
    day = cleaned_data$day[idx],
    year = cleaned_data$year[idx],
    date = as.character(cleaned_data$date[idx]),
    time_start = cleaned_data$time_start[idx],
    time_end = cleaned_data$time_end[idx],
    location = cleaned_data$location[idx],
    easting = cleaned_data$easting[idx],
    northing = cleaned_data$northing[idx],
    study_area = cleaned_data$study_area[idx],
    observer = cleaned_data$observer[idx],
    check_message = check_message,
    stringsAsFactors = FALSE
  )
}

# Flags inappropriate dates
day_zero_idx <- which(!is.na(cleaned_data$day) & cleaned_data$day == 0)
add_flag(which(!is.na(cleaned_data$day) & cleaned_data$day == 0), "Day is zero.")

# Flags duplicate record numbers
dup_record_idx <- which(!is.na(cleaned_data$record_number) & duplicated(cleaned_data$record_number))
add_flag(dup_record_idx, "Record number appears more than once.")

# Define a logical vector to identify rows with finite coordinates (non-missing easting and northing)
finite_coord <- !is.na(cleaned_data$easting) & !is.na(cleaned_data$northing)

# Flags duplicate coordinates
coord_group <- ifelse(
  finite_coord,
  paste(cleaned_data$easting, cleaned_data$northing, sep = "|"),
  NA_character_
)
coord_dup_idx <- which(!is.na(coord_group) & coord_group %in% coord_group[duplicated(coord_group)])
add_flag(coord_dup_idx, "Point shares EASTING/NORTHING with another record.")

# Flags duplicate coordinates with the same date
coord_date_group <- ifelse(
  finite_coord & !is.na(cleaned_data$date),
  paste(cleaned_data$easting, cleaned_data$northing, cleaned_data$date, sep = "|"),
  NA_character_
)
coord_date_dup_idx <- which(!is.na(coord_date_group) & coord_date_group %in% coord_date_group[duplicated(coord_date_group)])
add_flag(coord_date_dup_idx, "Point shares EASTING/NORTHING and DATE with another record.")

# Flags duplicate coordinates with the same date and time_start
coord_date_time_group <- ifelse(
  finite_coord & !is.na(cleaned_data$date) & !is.na(cleaned_data$time_start),
  paste(cleaned_data$easting, cleaned_data$northing, cleaned_data$date, cleaned_data$time_start, sep = "|"),
  NA_character_
)
coord_date_time_dup_idx <- which(!is.na(coord_date_time_group) & coord_date_time_group %in% coord_date_time_group[duplicated(coord_date_time_group)])
add_flag(coord_date_time_dup_idx, "Point shares EASTING/NORTHING, DATE, and TIME_START with another record.")

# Combine all flagged records into a single data frame
integrity_flagged_rows <- dplyr::bind_rows(flag_records)

# Summarize the integrity flags
integrity_summary <- integrity_flagged_rows %>%
  dplyr::group_by(check_message) %>%
  dplyr::summarise(
    rows_flagged = dplyr::n_distinct(row_index),
    flags_total = dplyr::n(),
    .groups = "drop" # Ungroup the summarized data after counting flags
  ) %>%
  dplyr::arrange(dplyr::desc(rows_flagged))

# Filter out flagged rows and removing intermediate columns
cleaned_export <- cleaned_data %>%
  dplyr::filter(
    !row_index %in% coord_date_dup_idx,
    !row_index %in% day_zero_idx
  ) %>%
  dplyr::select(-date_raw, -time_start_raw, -time_end_raw)

# Re-number row_index after filtering and selecting columns
cleaned_export <- cleaned_export %>%
  dplyr::mutate(row_index = dplyr::row_number())

# =========================================================
# Export cleaned data and integrity summaries to CSV files
# =========================================================

dir.create(here::here("data"), recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("data", "cleaned"), recursive = TRUE, showWarnings = FALSE)

readr::write_csv(cleaned_export, here::here("data", "cleaned", "GeorefCOHA_main_data_cleaned.csv"), na = "")
readr::write_csv(integrity_summary, output_integrity_summary, na = "")
readr::write_csv(integrity_flagged_rows, output_integrity_rows, na = "")

# Collect the cleaned data and integrity summaries for later RDS output.
rds <- list(
  cleaned_export = cleaned_export,
  integrity_summary = integrity_summary,
  integrity_flagged_rows = integrity_flagged_rows
)

saveRDS(rds, here::here("rds", "victoria_coha_cleaned_data.rds"))
