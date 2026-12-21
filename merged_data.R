# =====================================================================
# Merge Flock camera points with Florida census-tract data (ACS 2024)
#
# Inputs (you will be asked to click each one):
#   1. tl_2024_12_tract.zip                      TIGER/Line tract boundaries (Florida)  [leave zipped]
#   2. ACS B03002 CSV                            race/ethnicity, FLORIDA TRACTS
#   3. ACS B19013 CSV                            median household income, FLORIDA TRACTS
#   4. flock-locations.csv                       Individual camera points (lat/lng)
#
# Output:
#   florida_tract_analysis_data.csv   one row per tract: cameras + demographics + income
#   florida_tract_analysis_data.gpkg  same, with tract shapes (opens in QGIS / sf)
#
# Packages (install once):  install.packages(c("sf", "dplyr", "readr", "stringr"))
# =====================================================================

library(sf)
library(dplyr)
library(readr)
library(stringr)

# ---- 0. Settings -------------------------------------------------------
# EASIEST: leave use_file_picker <- TRUE. When you run the script, R opens a pop-up
# window four times and asks you to click each file (in the order listed in the
# console). You do NOT need to set a working directory or type any file names.
# Advanced: set it to FALSE and fill in data_dir + the file names below instead.
use_file_picker <- TRUE

data_dir    <- "."
tract_zip   <- "tl_2024_12_tract.zip"
race_file   <- "ACSDT5Y2024_B03002-Data_048ca8.csv"   # must be the FLORIDA TRACT download
income_file <- "ACSDT5Y2024_B19013-Data_aeef9f.csv"   # must be the FLORIDA TRACT download
points_file <- "flock-locations.csv"
# Unit for land area, population density and camera density in the output:
#   "sqmi" = square miles (default; easiest to read)   "sqkm" = square kilometers
#   "sqm"  = square meters (the unit TIGER's ALAND is stored in; densities become tiny numbers)
# Output column names carry the unit, e.g. land_area, pop_per_sqmi, cams_per_sqmi.
area_unit   <- "sqmi"

out_csv     <- "florida_tract_analysis_data.csv"
out_gpkg    <- "florida_tract_analysis_data.gpkg"

pick <- function(label, default_name) {
  if (use_file_picker) {
    message("A window will open: please select ", label)
    file.choose()
  } else {
    file.path(data_dir, default_name)
  }
}
tract_path  <- pick("the tract boundary ZIP (tl_2024_12_tract.zip)", tract_zip)
race_path   <- pick("the race/ethnicity CSV (B03002)", race_file)
income_path <- pick("the median household income CSV (B19013)", income_file)
points_path <- pick("the camera locations CSV (flock-locations.csv)", points_file)

stopifnot(area_unit %in% c("sqmi", "sqkm", "sqm"))
m2_per_unit <- c(sqmi = 2589988.11, sqkm = 1e6, sqm = 1)[[area_unit]]   # square meters in one unit
crs_fl      <- 3086                    # NAD83 / Florida Albers (meters), good for distances

# ---- 1. TIGER/Line tract boundaries (the geographic reference file) ---
tmp <- tempfile(); dir.create(tmp)
unzip(tract_path, exdir = tmp)
tracts <- st_read(file.path(tmp, "tl_2024_12_tract.shp"), quiet = TRUE) |>
  select(GEOID, COUNTYFP, ALAND) |>
  mutate(land_area = ALAND / m2_per_unit)       # TIGER ALAND is in square meters; converted here

stopifnot(!anyDuplicated(tracts$GEOID))
cat("Tracts loaded:", nrow(tracts), "\n")

# ---- 2. ACS tables (race/ethnicity and income) ------------------------
read_acs <- function(file) {
  d <- read_csv(file, col_types = cols(.default = col_character()), show_col_types = FALSE)
  d <- d[-1, ]                                   # row 2 of a Census download is a label row, not data
  if (!all(str_starts(d$GEO_ID, "1400000US"))) {
    stop(file, " is not a TRACT-level file (GEO_ID should start with 1400000US). ",
         "Re-download from data.census.gov with Geography = Tract, Florida, all tracts.")
  }
  d$GEOID <- str_sub(d$GEO_ID, -11)              # last 11 characters = tract GEOID
  d
}
num <- function(x) suppressWarnings(as.numeric(x))   # text codes like "-" or "250,000+" become NA

race <- read_acs(race_path) |>
  transmute(GEOID,
            population = num(B03002_001E),
            nh_white   = num(B03002_003E),
            nh_black   = num(B03002_004E),
            nh_asian   = num(B03002_006E),
            hispanic   = num(B03002_012E)) |>
  mutate(den       = if_else(population > 0, population, NA_real_),
         pct_white = nh_white / den * 100,
         pct_black = nh_black / den * 100,
         pct_asian = nh_asian / den * 100,
         pct_hispanic  = hispanic / den * 100) |>
  select(-den)

income <- read_acs(income_path) |>
  transmute(GEOID,
            inc_raw = B19013_001E,                # keep the original text to see the Census codes
            inc     = num(B19013_001E),           # median household income ($)
            inc_moe = num(B19013_001M))           # margin of error

cat("Income codes that became missing:\n"); print(table(income$inc_raw[is.na(income$inc)]))
cat("Same tracts in all three files:",
    setequal(tracts$GEOID, race$GEOID) && setequal(tracts$GEOID, income$GEOID), "\n")

# ---- 3. Camera points -> tracts (the spatial join) --------------------
flock <- read_csv(points_path, show_col_types = FALSE) |>
  filter(state == "FL") |>
  mutate(verified_flag = tolower(as.character(verified)) == "true",
         .row = row_number())
cat("Florida camera points:", nrow(flock), "\n")

# Build point geometry from lng/lat, then project both layers so distances are in meters
tracts_m <- st_transform(tracts, crs_fl)
pts <- st_as_sf(flock, coords = c("lng", "lat"), crs = 4326, remove = FALSE) |>
  st_transform(crs_fl)

# Point-in-polygon: which tract polygon contains each camera?
joined <- st_join(pts, tracts_m["GEOID"], join = st_intersects, left = TRUE) |>
  distinct(.row, .keep_all = TRUE) |>             # a point exactly on a shared border can match two tracts; keep one
  arrange(.row)

# Any point outside every polygon (e.g., just offshore) -> nearest tract
miss <- which(is.na(joined$GEOID))
cat("Points outside every tract polygon:", length(miss), "\n")
if (length(miss) > 0) {
  nearest <- st_nearest_feature(joined[miss, ], tracts_m)
  joined$GEOID[miss] <- tracts_m$GEOID[nearest]
}
stopifnot(!anyNA(joined$GEOID), nrow(joined) == nrow(flock))

# Optional duplicate check: merge points within 30 m (same device, or separate devices at one intersection?)
nb <- st_is_within_distance(joined, joined, dist = 30)
cluster <- seq_len(nrow(joined))
repeat {                                          # label propagation = connected components
  new_cluster <- vapply(seq_along(nb), function(i) min(cluster[nb[[i]]]), integer(1))
  if (identical(new_cluster, cluster)) break
  cluster <- new_cluster
}
joined$keep30 <- !duplicated(cluster)
cat("Points:", nrow(joined), "-> after merging points within 30 m:", sum(joined$keep30), "\n")

# ---- 4. Count cameras per tract, then merge everything on GEOID -------
cnt <- function(d, name) d |> st_drop_geometry() |> count(GEOID, name = name)

tract_tbl <- tracts |> st_drop_geometry() |>
  left_join(cnt(joined, "cameras"), by = "GEOID") |>
  left_join(cnt(filter(joined, verified_flag), "cam_verified"), by = "GEOID") |>
  left_join(cnt(filter(joined, keep30), "cam_dedupe"), by = "GEOID") |>
  mutate(across(c(cameras, cam_verified, cam_dedupe), ~ coalesce(.x, 0L)))

# Which camera type(s) are present in each tract? Distinct types, most common first,
# separated by "; ". Tracts with no cameras get NA (blank in the CSV).
tract_types <- joined |>
  st_drop_geometry() |>
  mutate(camera_type = coalesce(camera_type, "Unknown type")) |>
  count(GEOID, camera_type, name = "n") |>
  arrange(GEOID, desc(n), camera_type) |>
  group_by(GEOID) |>
  summarise(camera_types = paste(camera_type, collapse = "; "), .groups = "drop")

tract_tbl <- left_join(tract_tbl, tract_types, by = "GEOID")

# Coarse type code per tract. NOTE: "ALPR" here means the camera was NOT labeled Flock in the
# source data (generic "ALPR Camera", brand unknown, or Motorola). It does not mean "non-Flock".
#   0 = no camera | 1 = ALPR only | 2 = Flock-labeled only | 3 = both ALPR and Flock-labeled
type_codes <- joined |>
  st_drop_geometry() |>
  mutate(is_flock = str_detect(coalesce(camera_type, ""), regex("flock", ignore_case = TRUE))) |>
  group_by(GEOID) |>
  summarise(has_flock = any(is_flock), has_other = any(!is_flock), .groups = "drop") |>
  mutate(cam_type_code = case_when(has_flock & has_other ~ 3L,
                                   has_flock             ~ 2L,
                                   TRUE                  ~ 1L)) |>
  select(GEOID, cam_type_code)

tract_tbl <- tract_tbl |>
  left_join(type_codes, by = "GEOID") |>
  mutate(cam_type_code  = coalesce(cam_type_code, 0L),
         cam_type_label = case_when(cam_type_code == 0L ~ "None",
                                    cam_type_code == 1L ~ "ALPR",
                                    cam_type_code == 2L ~ "Flock",
                                    cam_type_code == 3L ~ "Both"))

full <- tract_tbl |>
  inner_join(race,   by = "GEOID") |>
  inner_join(income, by = "GEOID") |>
  mutate(county      = str_sub(GEOID, 1, 5),
         pop_dens    = population / land_area,     # residents per unit of area
         cam_dens    = cameras / land_area)        # cameras per unit of area

# ---- 5. Build the analysis sample --------------------------------------
analysis <- full |>
  filter(population > 0, land_area > 0, !is.na(inc)) |>
  mutate(anycam = as.integer(cameras > 0),
         linc = log(inc), lpop = log(population),
         lland = log(land_area), lpd = lpop - lland)   # log income, log population density

zero_counties <- analysis |> group_by(county) |> summarise(n = sum(cameras)) |> filter(n == 0) |> pull(county)
analysis <- filter(analysis, !county %in% zero_counties)   # count models with county effects can't use these

sample_steps <- tibble(
  step    = c("All Florida tracts", "Population > 0", "Land area > 0", "Usable income (analysis sample)"),
  tracts  = c(nrow(full), sum(full$population > 0), sum(full$population > 0 & full$land_area > 0), nrow(analysis)),
  cameras = c(sum(full$cameras), sum(full$cameras[full$population > 0]),
              sum(full$cameras[full$population > 0 & full$land_area > 0]), sum(analysis$cameras)))
print(sample_steps)
cat(sprintf("Tracts with zero cameras (full state): %d of %d (%.1f%%)\n",
            sum(full$cameras == 0), nrow(full), mean(full$cameras == 0) * 100))
cat("Income margin of error > 30% of estimate:", sum(analysis$inc_moe / analysis$inc > 0.30, na.rm = TRUE), "tracts\n")

# ---- 6. Save -------------------------------------------------------------
# anycam = 1 exactly when camera_types is filled in
stopifnot(all((analysis$anycam == 1) == !is.na(analysis$camera_types)),
          all((analysis$anycam == 1) == (analysis$cam_type_code > 0)))
cat("\nTracts by camera type code (analysis sample):\n")
print(count(analysis, cam_type_code, cam_type_label))

cols <- c("GEOID", "county", "land_area", "population", "pop_dens",
          "pct_white", "pct_black", "pct_asian", "pct_hispanic", "inc", "inc_moe",
          "cameras", "cam_verified", "cam_dedupe", "cam_dens", "anycam", "camera_types",
          "cam_type_code", "cam_type_label")
# Give the three area-based columns names that carry their unit
unit_names <- c(land_area = paste0("land_", area_unit),
                pop_dens  = paste0("pop_per_", area_unit),
                cam_dens  = paste0("cams_per_", area_unit))
out_tbl <- analysis |> select(all_of(cols)) |> rename(all_of(setNames(names(unit_names), unit_names)))

write_csv(out_tbl, out_csv, na = "")   # NA written as a blank cell

# Same table with the tract shapes attached (for maps)
analysis_sf <- tracts |> select(GEOID) |> inner_join(out_tbl, by = "GEOID")
st_write(analysis_sf, out_gpkg, delete_dsn = TRUE, quiet = TRUE)


cat("Saved", out_csv, "and", out_gpkg, "with", nrow(analysis), "tracts\n")