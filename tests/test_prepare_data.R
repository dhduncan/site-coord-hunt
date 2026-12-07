# Run from repo root: Rscript tests/test_prepare_data.R
suppressPackageStartupMessages({library(terra); library(sf)})
source("R/candidates.R"); source("R/prepare_data.R")
chk <- function(cond, msg) if (!isTRUE(cond)) stop(msg, call. = FALSE)
fails <- function(expr, pattern = NULL) {
  e <- tryCatch({ expr; NULL }, error = function(e) e)
  !is.null(e) && (is.null(pattern) || grepl(pattern, conditionMessage(e)))
}
quiet <- function(expr) suppressMessages(suppressWarnings(expr))

# A lon/lat mask near the equator: 20 x 20 cells of 0.01 degrees (about 1.1 km), 30-30.2E, 0-0.2N.
mask <- rast(nrows = 20, ncols = 20, xmin = 30, xmax = 30.2, ymin = 0, ymax = 0.2, crs = "EPSG:4326")
values(mask) <- 1
dir <- tempfile("prep"); dir.create(dir)
writeRaster(mask, file.path(dir, "covariates.tif"))

# ---- a disc is round, the right size, and in the right place ---------------------------
d <- disc_around(30.1, 0.1, 3000)
chk(abs(as.numeric(st_area(st_sfc(d, crs = 4326))) / (pi * 3000^2) - 1) < 0.01, "a 3 km disc has area pi r^2")
chk(all(abs(st_coordinates(st_centroid(st_sfc(d, crs = 4326)))[1, ] - c(30.1, 0.1)) < 1e-4), "the disc is centred on the point")
hi <- disc_around(10, 60, 3000)   # at 60N a degree of longitude is half as wide; the disc must still be round
chk(abs(as.numeric(st_area(st_sfc(hi, crs = 4326))) / (pi * 3000^2) - 1) < 0.01, "area is right at high latitude too")

# ---- points from a csv, one radius for the layer ---------------------------------------
vil <- file.path(dir, "villages.csv")
write.csv(data.frame(village_id = c("007", "008"), village = c("Alpha", "Beta"),
                     lon = c(30.1, 30.05), lat = c(0.1, 0.05)), vil, row.names = FALSE)
spec_v <- list(file = vil, id_col = "village_id", name_col = "village", prefix = "village",
               lon_col = "lon", lat_col = "lat", radius = 3, radius_unit = "km")
v <- read_location_layer(spec_v)
chk(all(st_geometry_type(v) == "POLYGON") && identical(v$village_id, c("007", "008")), "csv points become polygons and keep character ids (leading zeros)")
chk(abs(as.numeric(st_area(v[1, ])) / (pi * 3000^2) - 1) < 0.01, "radius_unit km is honoured")
b <- build_candidates(v, mask, "village_id", "village", "village")
w1 <- b$candidates[b$candidates$unit_id == "village:007", ]
chk(nrow(w1) > 15 && abs(sum(w1$weight) - 1) < 1e-9, "a disc covers many cells and weights sum to 1")
cell_m2 <- as.numeric(cellSize(mask, unit = "m")[w1$cell_id][1, 1])
chk(abs(max(w1$weight) / (cell_m2 / (pi * 3000^2)) - 1) < 0.02,
    "weights are uniform within the disc: a fully covered cell has weight cell area / disc area")
chk(min(w1$weight) < 0.9 * max(w1$weight), "cells the disc only clips have less weight")

# ---- points from a vector file, radius in a column --------------------------------------
fac <- st_sf(FAC_ID = c("F1", "F2"), NAME = c("One", "Two"), KM = c(1, 5),
             geometry = st_sfc(st_point(c(30.1, 0.1)), st_point(c(30.05, 0.05)), crs = 4326))
ff <- file.path(dir, "facilities.gpkg"); st_write(fac, ff, quiet = TRUE)
f <- read_location_layer(list(file = ff, id_col = "FAC_ID", name_col = "NAME", radius_col = "KM", radius_unit = "km"))
a <- as.numeric(st_area(f))
chk(abs(a[1] / (pi * 1000^2) - 1) < 0.01 && abs(a[2] / (pi * 5000^2) - 1) < 0.01, "radius_col gives each point its own size")

# ---- polygons pass through unchanged ----------------------------------------------------
pg <- st_sf(P = "p1", geometry = st_sfc(st_polygon(list(rbind(c(30, 0), c(30.1, 0), c(30.1, 0.1), c(30, 0.1), c(30, 0)))), crs = 4326))
pf <- file.path(dir, "parishes.gpkg"); st_write(pg, pf, quiet = TRUE)
p <- read_location_layer(list(file = pf, id_col = "P"))
chk(nrow(p) == 1 && all(st_is_valid(p)), "a polygon layer is read as it is, and name_col defaults to id_col")

# ---- a missing coordinate system: refused, unless the caller asks to see it ------------------
nc <- st_sf(P = "p1", geometry = st_sfc(st_polygon(list(rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1), c(0, 0))))))
ncf <- file.path(dir, "nocrs.shp"); suppressWarnings(st_write(nc, ncf, quiet = TRUE))
chk(fails(read_location_layer(list(file = ncf, id_col = "P")), "no coordinate system"), "a polygon layer with no CRS is refused by default")
chk(nrow(read_location_layer(list(file = ncf, id_col = "P"), require_crs = FALSE)) == 1, "...but can be read, so check_inputs can report it")

# ---- clear errors for bad settings -------------------------------------------------------
chk(fails(read_location_layer(list(file = ff, id_col = "FAC_ID")), "needs a size"), "points without a size are refused")
chk(fails(read_location_layer(list(file = ff, id_col = "FAC_ID", radius = 1, radius_col = "KM")), "not both"), "radius and radius_col together are refused")
chk(fails(read_location_layer(list(file = ff, id_col = "FAC_ID", radius = -1)), "negative"), "a non-positive radius is refused")
chk(fails(read_location_layer(list(file = ff, id_col = "FAC_ID", radius_col = "NOPE")), "no column 'NOPE'"), "a missing radius column is named")
chk(fails(read_location_layer(list(file = ff, id_col = "NOPE", radius = 1)), "NOPE"), "a missing id column is named")
chk(fails(read_location_layer(list(file = ff, id_col = "FAC_ID", radius = 1, radius_unit = "mi")), "radius_unit"), "an unknown unit is refused")
chk(fails(read_location_layer(list(file = file.path(dir, "nope.gpkg"), id_col = "x")), "not found"), "a missing file is named")
chk(fails(read_location_layer(modifyList(spec_v, list(lat_col = "latitude"))), "latitude"), "a missing lat column is named")
bad <- file.path(dir, "bad.csv"); write.csv(data.frame(village_id = "x", lon = "abc", lat = 1), bad, row.names = FALSE)
chk(fails(read_location_layer(list(file = bad, id_col = "village_id", radius = 1)), "non-numeric"), "non-numeric coordinates are refused")
# problems with a layer are classed errors that carry a version safe to share (no counts or values)
cond <- tryCatch(read_location_layer(list(file = bad, id_col = "village_id", radius = 1)), error = function(e) e)
chk(inherits(cond, "layer_error"), "layer problems are classed errors")
chk(grepl("1 row", conditionMessage(cond)), "the full message keeps the count, for the person running prepare_data()")
chk(!grepl("[0-9]", cond$safe_message) && grepl("some rows", cond$safe_message), "the safe message has no count")
cond <- tryCatch(read_location_layer(list(file = ff, id_col = "FAC_ID", radius = -1)), error = function(e) e)
chk(inherits(cond, "layer_error") && grepl("some points", cond$safe_message) && !grepl("[0-9]", sub(basename(ff), "", cond$safe_message, fixed = TRUE)),
    "the radius message likewise")
chk(!inherits(tryCatch(st_read(file.path(dir, "bad.csv"), quiet = TRUE, query = "bad"), error = function(e) e), "layer_error"),
    "(errors from elsewhere are not classed, so the check withholds them)")
mixed <- st_sf(id = c("a", "b"), geometry = st_sfc(st_point(c(30.1, 0.1)), pg$geometry[[1]], crs = 4326))
mf <- file.path(dir, "mixed.gpkg"); st_write(mixed, mf, quiet = TRUE)
chk(fails(read_location_layer(list(file = mf, id_col = "id", radius = 1)), "mixes points and polygons"), "mixed geometry is refused")

# ---- prepare_data end to end --------------------------------------------------------------
write.csv(data.frame(record_id = c("R1", "R2", "R3", "R4"),
                     admin_name = c("Alpha", "Beta", "Nowhere", NA), lon = NA, lat = NA),
          file.path(dir, "records.csv"), row.names = FALSE, na = "")
msgs <- character()
res <- withCallingHandlers(prepare_data(dir, list(spec_v, list(file = pf, id_col = "P", prefix = "parish"))),
  message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") },
  warning = function(w) invokeRestart("muffleWarning"))
chk(all(file.exists(file.path(dir, c("candidates.csv", "units.csv", "location_units.gpkg")))), "prepare_data writes the three files")
u <- read.csv(file.path(dir, "units.csv"), colClasses = c(unit_id = "character"))
chk(setequal(u$unit_id, c("village:007", "village:008", "parish:p1")), "units from several kinds of layer share one units table")
chk(any(grepl("4 in total; 2 attributed", msgs)), "records are matched by name, and only counts are printed")
chk(!any(grepl("Alpha|Beta|Nowhere|R1", msgs)), "the record summary carries no names or ids")
ol <- st_read(file.path(dir, "location_units.gpkg"), quiet = TRUE)
chk(all(c("unit_id", "unit_name", "layer") %in% names(ol)) && nrow(ol) == 3, "outlines carry unit_id, one per unit")

# ---- guards ---------------------------------------------------------------------------------
chk(fails(prepare_data("data", list(spec_v)), "simulated demo"), "the repo's demo data folder is refused")
chk(fails(prepare_data(file.path(dir, "missing"), list(spec_v)), "not found"), "a missing data folder is refused")
empty <- tempfile("empty"); dir.create(empty)
chk(fails(prepare_data(empty, list(spec_v)), "covariates.tif"), "a folder without the mask is refused")
chk(fails(prepare_data(dir, list()), "at least one"), "no layers is refused")

cat("All prepare_data tests passed\n")
