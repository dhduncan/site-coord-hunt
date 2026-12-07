# The spotlight on the location an entomologist has chosen: one translucent polygon that
# covers the whole map with the location cut out, so everything else is dimmed. Pure
# geometry, no scores.

#' The rings of a unit's outline, or, with no outline layer, one square per candidate cell.
#' `admin`: sf outlines with a `unit_id` column (or NULL). `cell_xy`: centres of the unit's
#' candidate cells (a two-column matrix, or NULL). `cell_size`: width and height of a cell.
spotlight_rings <- function(u, admin = NULL, cell_xy = NULL, cell_size = NULL) {
  if (!is.null(admin) && any(admin$unit_id == u)) {
    g <- sf::st_geometry(sf::st_zm(admin[admin$unit_id == u, ]))
    rings <- list()
    for (geom in g) {
      parts <- if (inherits(geom, "MULTIPOLYGON")) unlist(geom, recursive = FALSE) else unclass(geom)
      rings <- c(rings, parts)
    }
    return(rings)
  }
  if (is.null(cell_xy) || nrow(cell_xy) == 0) return(NULL)
  half <- cell_size / 2
  lapply(seq_len(nrow(cell_xy)), function(i) {
    rbind(
      c(cell_xy[i, 1] - half[1], cell_xy[i, 2] - half[2]),
      c(cell_xy[i, 1] + half[1], cell_xy[i, 2] - half[2]),
      c(cell_xy[i, 1] + half[1], cell_xy[i, 2] + half[2]),
      c(cell_xy[i, 1] - half[1], cell_xy[i, 2] + half[2]),
      c(cell_xy[i, 1] - half[1], cell_xy[i, 2] - half[2])
    )
  })
}

#' One polygon covering the whole map with the location cut out. Leaflet fills polygons with
#' the even-odd rule, so the location's rings simply become holes in the outer box, and a
#' hole inside the location is washed again. The box covers the valid longitude/latitude
#' range (latitude is limited to +/-85 because the map projection stops there); sf warns
#' about anything wider, and a map of one study area is never panned across the date line.
spotlight_geometry <- function(u, admin = NULL, cell_xy = NULL, cell_size = NULL) {
  rings <- spotlight_rings(u, admin, cell_xy, cell_size)
  if (is.null(rings) || length(rings) == 0) return(NULL)
  box <- rbind(c(-180, -85), c(180, -85), c(180, 85), c(-180, 85), c(-180, -85))
  sf::st_sfc(sf::st_polygon(c(list(box), rings)), crs = 4326)
}
