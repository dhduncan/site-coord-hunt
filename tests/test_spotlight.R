# Run from repo root: Rscript tests/test_spotlight.R
suppressPackageStartupMessages(library(sf))
source("R/spotlight.R")
chk <- function(cond, msg) if (!isTRUE(cond)) stop(msg, call. = FALSE)

# The wash polygon is a box covering the whole map, which s2's spherical geometry treats as
# ambiguous, so test with planar geometry and restore the setting afterwards.
old_s2 <- sf_use_s2(FALSE)
on.exit(sf_use_s2(old_s2), add = TRUE)

sq <- function(x0, x1, y0, y1) cbind(c(x0, x1, x1, x0, x0), c(y0, y0, y1, y1, y0))
pt <- function(x, y) st_sfc(st_point(c(x, y)), crs = 4326)
# Is a point under the wash? Leaflet fills polygons with the even-odd rule (a point is filled if
# it lies inside an odd number of rings), which differs from how GEOS treats a ring nested inside
# a hole, so judge the geometry by that rule: the outer box, then the location's rings.
washed <- function(w, x, y) {
  rings <- unclass(w[[1]])
  inside <- vapply(rings, function(r) {
    poly <- st_sfc(st_polygon(list(r)), crs = 4326)
    lengths(st_intersects(pt(x, y), poly)) > 0
  }, TRUE)
  sum(inside) %% 2 == 1
}
outlines <- function(geoms, ids) st_sf(unit_id = ids, geometry = st_sfc(geoms, crs = 4326))

# ---- a plain unit: the wash covers everything except it ------------------------------
adm <- outlines(list(st_polygon(list(sq(10, 11, 0, 1))), st_polygon(list(sq(20, 21, 0, 1)))), c("a", "b"))
w <- spotlight_geometry("a", adm)
chk(inherits(w, "sfc") && st_crs(w)$epsg == 4326, "the wash is an sfc in WGS84")
chk(!washed(w, 10.5, 0.5), "inside the chosen unit: not washed")
chk(washed(w, 15, 0.5), "between units: washed")
chk(washed(w, 20.5, 0.5), "inside a different unit: washed")
chk(washed(w, 170, 60), "far away in the north-east: washed")
chk(washed(w, -170, -60), "far away in the south-west: washed")
chk(all(abs(unclass(w[[1]])[[1]][, 1]) <= 180) && all(abs(unclass(w[[1]])[[1]][, 2]) <= 85), "the box stays within the valid longitude/latitude range")
chk(!washed(spotlight_geometry("b", adm), 20.5, 0.5) && washed(spotlight_geometry("b", adm), 10.5, 0.5), "choosing another unit moves the hole")

# ---- a unit with islands -------------------------------------------------------------
multi <- outlines(list(st_multipolygon(list(list(sq(0, 1, 0, 1)), list(sq(5, 6, 0, 1))))), "m")
wm <- spotlight_geometry("m", multi)
chk(!washed(wm, 0.5, 0.5) && !washed(wm, 5.5, 0.5), "both islands are unwashed")
chk(washed(wm, 3, 0.5), "the sea between the islands is washed")

# ---- a unit with a hole: the hole is washed again --------------------------------------
donut <- outlines(list(st_polygon(list(sq(0, 4, 0, 4), sq(1, 3, 1, 3)))), "d")
wd <- spotlight_geometry("d", donut)
chk(!washed(wd, 0.5, 2), "the body of a unit with a hole is unwashed")
chk(washed(wd, 2, 2), "the hole inside the unit is washed")

# ---- outlines with a Z coordinate ------------------------------------------------------
z <- outlines(list(st_polygon(list(cbind(c(0, 1, 1, 0, 0), c(0, 0, 1, 1, 0), 0)))), "z")
chk(!washed(spotlight_geometry("z", z), 0.5, 0.5), "a Z coordinate is dropped, not a problem")

# ---- no outline layer (or no outline for the unit): one square per candidate cell -----------
xy <- rbind(c(0.025, 0.025), c(0.075, 0.025), c(0.025, 0.075))                         # three cells in an L, 0.05 degrees wide
wc <- spotlight_geometry("u", NULL, xy, c(0.05, 0.05))
chk(!washed(wc, 0.025, 0.025) && !washed(wc, 0.075, 0.025) && !washed(wc, 0.025, 0.075), "candidate cells are unwashed")
chk(washed(wc, 0.075, 0.075), "the cell the L does not cover is washed")
chk(washed(wc, 1, 1), "outside the cells: washed")
wfall <- spotlight_geometry("not in the layer", adm, xy, c(0.05, 0.05))
chk(!washed(wfall, 0.025, 0.025) && washed(wfall, 10.5, 0.5), "a unit missing from the outline layer falls back to its cells")

# ---- nothing to spotlight --------------------------------------------------------------
chk(is.null(spotlight_geometry("u", NULL, NULL, c(0.05, 0.05))), "no outline and no cells: no wash")
chk(is.null(spotlight_geometry("u", NULL, xy[0, , drop = FALSE], c(0.05, 0.05))), "no cells: no wash")
chk(is.null(spotlight_geometry("not in the layer", adm)), "an unknown unit with no cells: no wash")

cat("All spotlight tests passed\n")
