# Preparing real data for the app.
#
# A user brings: the mask (covariates.tif), their records (records.csv) and one or more
# layers of approximate locations. This file turns the layers into the files the app reads
# (candidates.csv, units.csv, location_units.gpkg). See README.md, "Use your own data".
#
# Each layer is described by a list. Three kinds are understood:
#
#   polygons   a vector file (GeoPackage, shapefile, GeoJSON, ...) of polygons:
#                list(file = "parishes.gpkg", id_col = "PARISH_ID", name_col = "PARISH_NAME",
#                     prefix = "parish")
#   points     a vector file of points, each with a size (a radius):
#                list(file = "facilities.gpkg", id_col = "FAC_ID", name_col = "NAME",
#                     prefix = "facility", radius_col = "CATCHMENT_KM", radius_unit = "km")
#   table      a csv with longitude and latitude columns (WGS84 unless `crs` is given), and a size:
#                list(file = "villages.csv", id_col = "village_id", name_col = "village",
#                     prefix = "village", lon_col = "lon", lat_col = "lat", radius = 2, radius_unit = "km")
#
# `name_col` defaults to `id_col`. A point's size is `radius_col` (a column, one value per
# point) or `radius` (one value for the whole layer); `radius_unit` is "m" (default) or "km".
# A point becomes a disc of that radius, so a point layer is then treated exactly like a
# polygon layer: the chance the true location is in a cell is the share of the disc in it,
# the same everywhere within the disc (DESIGN.md, "Converting polygons to cells").

# A disc of radius `r_m` metres around a longitude/latitude point, as lon/lat vertices. Built in
# a projection centred on the point, so the disc is round whatever the latitude.
disc_around <- function(lon, lat, r_m) {
  aeqd <- sprintf("+proj=aeqd +lat_0=%.10f +lon_0=%.10f +datum=WGS84 +units=m", lat, lon)
  p <- sf::st_sfc(sf::st_point(c(lon, lat)), crs = 4326)
  d <- sf::st_buffer(sf::st_transform(p, aeqd), r_m, nQuadSegs = 32)
  sf::st_geometry(sf::st_transform(d, 4326))[[1]]
}

#' Read one layer of approximate locations and return it as an sf layer of polygons.
#' Points (from a vector file or a csv) are turned into discs using their size.
#' See the top of this file for the settings in `spec`. `require_crs = FALSE` lets a polygon layer
#' with no coordinate system through, so a caller (check_inputs) can report it; points always need one.
# An error about a layer's structure or settings (a column that is missing, a geometry type
# that is not supported). `safe_message` is the version that holds only what comes from the
# user's own settings and the layer's structure (a file name, a column name, a geometry type),
# never a value or a count taken from the data. `check_inputs()` shows `safe_message` and
# withholds every other error, so a report that is shared cannot carry a data value. Direct
# callers see the full message.
layer_error <- function(..., safe = NULL) {
  msg <- paste0(...)
  structure(
    class = c("layer_error", "error", "condition"),
    list(message = msg, call = NULL, safe_message = if (is.null(safe)) msg else safe)
  )
}

read_location_layer <- function(spec, require_crs = TRUE) {
  f <- spec$file
  if (is.null(f) || !file.exists(f))
    stop(layer_error("Layer file not found: ", if (is.null(f)) "(no file given)" else f, safe = "A layer file was not found."))
  if (is.null(spec$id_col)) stop(layer_error("Every layer needs an `id_col`: the column that identifies each location."))
  id_col <- spec$id_col
  name_col <- if (is.null(spec$name_col)) id_col else spec$name_col
  tag <- basename(f)

  if (grepl("\\.(csv|txt)$", f, ignore.case = TRUE)) {
    lon_col <- if (is.null(spec[["lon_col"]])) "lon" else spec[["lon_col"]]
    lat_col <- if (is.null(spec[["lat_col"]])) "lat" else spec[["lat_col"]]
    hdr <- names(utils::read.csv(f, nrows = 0, check.names = FALSE))
    miss <- setdiff(c(id_col, name_col, lon_col, lat_col), hdr)
    if (length(miss)) stop(layer_error(tag, " has no column(s): ", toString(miss),
                                       ". Set `lon_col` and `lat_col` if they are named differently."))
    keys <- unique(c(id_col, name_col))
    cls <- setNames(rep("character", length(keys)), keys)
    tab <- utils::read.csv(f, stringsAsFactors = FALSE, colClasses = cls, check.names = FALSE)
    xy <- suppressWarnings(cbind(as.numeric(tab[[lon_col]]), as.numeric(tab[[lat_col]])))
    bad <- is.na(xy[, 1]) | is.na(xy[, 2])
    if (any(bad)) stop(layer_error(tag, ": ", sum(bad), " row(s) have a missing or non-numeric ", lon_col, "/", lat_col, ".",
                                   safe = paste0(tag, ": some rows have a missing or non-numeric ", lon_col, "/", lat_col, ".")))
    x <- sf::st_as_sf(tab, coords = c(lon_col, lat_col), crs = if (is.null(spec[["crs"]])) 4326 else spec[["crs"]], remove = FALSE)
  } else {
    x <- sf::st_read(f, quiet = TRUE)
    if (!(id_col %in% names(x))) stop(layer_error(tag, " has no id column '", id_col, "'."))
    if (!(name_col %in% names(x))) stop(layer_error(tag, " has no name column '", name_col, "'."))
  }

  gt <- as.character(sf::st_geometry_type(x))
  is_pt <- gt == "POINT"
  is_poly <- gt %in% c("POLYGON", "MULTIPOLYGON")
  if (crs_missing(x) && (require_crs || any(is_pt)))
    stop(layer_error(tag, " has no coordinate system; set it before using the layer."))
  if (!all(is_pt | is_poly))
    stop(layer_error(tag, " has geometry other than points and polygons (", toString(unique(gt[!(is_pt | is_poly)])), ")."))
  if (any(is_pt) && any(is_poly))
    stop(layer_error(tag, " mixes points and polygons; put them in separate layers."))
  if (all(is_poly)) return(x)

  # Points: need a size.
  if (!is.null(spec[["radius_col"]]) && !is.null(spec[["radius"]]))
    stop(layer_error(tag, ": give `radius_col` or `radius`, not both."))
  if (is.null(spec[["radius_col"]]) && is.null(spec[["radius"]]))
    stop(layer_error(tag, " is a layer of points, so it needs a size: `radius_col` (a column) or `radius` (one value for all)."))
  r <- if (!is.null(spec[["radius_col"]])) {
    if (!(spec[["radius_col"]] %in% names(x))) stop(layer_error(tag, " has no column '", spec[["radius_col"]], "'."))
    suppressWarnings(as.numeric(x[[spec[["radius_col"]]]]))
  } else rep(as.numeric(spec[["radius"]]), nrow(x))
  unit <- if (is.null(spec[["radius_unit"]])) "m" else spec[["radius_unit"]]
  if (!(unit %in% c("m", "km"))) stop(layer_error("`radius_unit` must be \"m\" or \"km\"."))
  if (anyNA(r) || any(r <= 0))
    stop(layer_error(tag, ": ", sum(is.na(r) | r <= 0), " point(s) have a missing, zero or negative radius.",
                     safe = paste0(tag, ": some points have a missing, zero or negative radius.")))
  r_m <- if (unit == "km") r * 1000 else r

  ll <- sf::st_coordinates(sf::st_transform(sf::st_geometry(x), 4326))
  discs <- lapply(seq_len(nrow(x)), function(i) disc_around(ll[i, 1], ll[i, 2], r_m[i]))
  geom <- sf::st_sfc(discs, crs = 4326)
  out <- sf::st_set_geometry(x, geom)
  out
}

#' Prepare a data folder for the app.
#'
#' `data_dir`: the folder holding `covariates.tif` (the mask) and `records.csv`. The three
#' files the app needs are written into it, next to them: candidates.csv, units.csv and
#' location_units.gpkg. `layers`: a list of layer settings (see the top of this file).
#'
#' Refuses to write into the repo's own `data/` folder, which holds the simulated demo.
#' Prints what could not be converted, and (counts only) how many records match a unit.
prepare_data <- function(data_dir, layers) {
  if (!dir.exists(data_dir)) stop("Data folder not found: ", data_dir, call. = FALSE)
  demo <- normalizePath(file.path(getwd(), "data"), mustWork = FALSE)
  if (identical(normalizePath(data_dir, mustWork = FALSE), demo))
    stop("`", data_dir, "` is the repo's simulated demo data. Use a folder outside the repo for real data.", call. = FALSE)
  mask_path <- file.path(data_dir, "covariates.tif")
  if (!file.exists(mask_path)) stop("covariates.tif (the mask) is not in ", data_dir, call. = FALSE)
  if (!length(layers)) stop("Give at least one layer.", call. = FALSE)

  mask <- terra::rast(mask_path)
  polys <- lapply(layers, function(l)
    list(polygons = read_location_layer(l), id_col = l$id_col,
         name_col = if (is.null(l$name_col)) l$id_col else l$name_col,
         prefix = if (is.null(l$prefix)) "" else l$prefix))
  report <- write_candidate_files(polys, mask, data_dir)

  rec_file <- file.path(data_dir, "records.csv")
  records_check <- NULL
  if (file.exists(rec_file)) {
    units <- utils::read.csv(file.path(data_dir, "units.csv"), stringsAsFactors = FALSE,
                             colClasses = c(unit_id = "character", unit_name = "character", layer = "character"))
    hdr <- names(utils::read.csv(rec_file, nrows = 0))
    cls <- c(record_id = "character", admin_name = "character", unit_id = "character", unit_layer = "character")
    records <- utils::read.csv(rec_file, stringsAsFactors = FALSE, na.strings = c("", "NA"),
                               colClasses = cls[names(cls) %in% hdr])
    if (!any(c("unit_id", "admin_name") %in% hdr)) {
      message("records.csv has neither `unit_id` nor `admin_name`, so records cannot be attributed to a location unit.")
    } else {
      a <- assign_unit_ids(records, units)
      records_check <- a$report
      message(sprintf("Records: %d in total; %d attributed to a unit; %d not (name or id matches no unit, or more than one).",
                      nrow(records), sum(!is.na(a$records$unit_id)), nrow(records) - sum(!is.na(a$records$unit_id))))
    }
  }
  message("Done. Run the app with:  options(sch.data_dir = \"", data_dir, "\"); shiny::runApp()")
  invisible(list(layer_problems = report, record_problems = records_check))
}
