# Prepare your own data for the app. Edit the settings, then run from the repo root:
#
#   Rscript data-raw/build_candidates.R        (or source() it in RStudio)
#
# You bring: a folder holding covariates.tif (the mask) and records.csv, and one or more
# layers of approximate locations (parishes, facility catchments, villages, ...).
# This writes three files into that same folder, for the app to read:
#
#   candidates.csv        which mask cells each location could be in, and how likely
#   units.csv             one row per location: id, name, layer, cell count, share inside the mask
#   location_units.gpkg   the location outlines, for drawing on the map
#
# A layer can be polygons, or points that each have a size (a radius); see the top of
# R/prepare_data.R for the settings. Weights are uniform within a polygon or disc (DESIGN.md,
# "Converting polygons to cells"). Anything that cannot be converted is printed, never
# dropped silently.

suppressPackageStartupMessages({library(terra); library(sf)})
for (f in c("candidates", "prepare_data")) source(file.path("R", paste0(f, ".R")))

# ---- settings -----------------------------------------------------------------------
data_dir <- "path/to/your/data"        # outside the repo: holds covariates.tif and records.csv
layers <- list(
  # polygons from a vector file
  list(file = "path/to/parishes.gpkg", id_col = "PARISH_ID", name_col = "PARISH_NAME", prefix = "parish"),
  # points from a vector file, each with a catchment radius in a column
  list(file = "path/to/facilities.gpkg", id_col = "FAC_ID", name_col = "FACILITY_NAME", prefix = "facility",
       radius_col = "CATCHMENT_KM", radius_unit = "km"),
  # points in a csv (lon, lat columns), one radius for the whole layer
  list(file = "path/to/villages.csv", id_col = "village_id", name_col = "village", prefix = "village",
       lon_col = "lon", lat_col = "lat", radius = 2, radius_unit = "km")
)

# ---- run ------------------------------------------------------------------------------
if (!dir.exists(data_dir)) stop("Edit `data_dir` and `layers` in data-raw/build_candidates.R first.", call. = FALSE)
prepare_data(data_dir, layers)
