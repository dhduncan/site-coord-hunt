# site-coord-hunt

Identifying high-value sites for geolocation.

Surveillance records located only to a parish, village or facility are often
larger than the model's cell size. Re-locating all of them is expensive. This repo
holds a Shiny app that ranks those coarse records by how much novel environmental
space a precise location would add to the set of sites already located (MESS and
SHAPE), and lets an entomologist record the location quickly.

## Concept

One app with a role tab and two views:

- **Modeller**: scoring settings, cell and unit scores, and the prioritised work
  list. The modeller also decides which flagged sites to keep in the reference set.
- **Entomologist**: the work list and the location tools. They see **no value
  information**, so the location they record is not drawn toward cells that are
  useful to the model. For each location they see the number of records and the
  month-and-year time span, to help recall. They also see the sites already located,
  and can flag one as possibly wrong.

A location can be one cell, a dragged point, or several cells with an even split or
manual percentage weights when the entomologist is unsure.

The tab is a convenience, not access control.

## Documents

- [DECISIONS.md](DECISIONS.md): what has been decided and why. Start here.
- [DESIGN.md](DESIGN.md): the detail: metrics, scoring of multi-cell records, data formats and open questions.

## Run the prototype

Needs R with `shiny`, `leaflet`, `terra`, `sf`, `DT` and `flexsdm`. The app opens on the
Entomologist tab; switch to Modeller with the tab at the top.

```r
source("data-raw/simulate_data.R")  # once; writes simulated data/ files
shiny::runApp()
```

## Use your own data

Keep real data in a folder **outside the repo** (see "Checking real data first"). The app
works on a few ideas, defined here:

- **Mask** (`covariates.tif`): the raster that fixes the study area and the model grid. Its
  cells are what a record can finally be located in.
- **Location unit**: a coarse place a record is attributed to: a parish, a district, a
  village, a health facility's catchment. Every unit has an id, and units may overlap.
- **Candidate cells**: the mask cells a unit could be in, each with a weight, the chance the
  true location is in that cell. With no other information, that chance is the share of the
  unit's area that falls in the cell.

**You provide**, in one folder:

1. `covariates.tif`, the mask.
2. `records.csv`, with a `unit_id` for each record (or, where you only have names, `admin_name`, and
   `unit_layer` if the same name occurs in more than one layer). Formats are in DESIGN.md. Dates may be a full date,
   a month (`2019-04`), a year (`2019`) or blank.
3. Your layers of location units, in whatever form you have them:
   - **polygons**: any vector file (GeoPackage, shapefile, GeoJSON);
   - **points with a size**: a vector file or a csv with longitude and latitude, plus a
     radius (a column, or one value for the whole layer, in metres or km). Each point becomes
     a disc of that radius, so a facility with a catchment radius, or a village with a
     nominal size, works like any other unit.

**The repo makes** three more files in that folder, for the app to read:

| File | What it is |
|---|---|
| `candidates.csv` | each unit's candidate cells and their weights |
| `units.csv` | one row per unit: id, name, layer, how many cells, how much of it lies inside the mask |
| `location_units.gpkg` | the unit outlines, drawn on the map (nothing is scored from it) |

To make them, edit the settings in `data-raw/build_candidates.R` (your folder and one entry
per layer; the file has an example of each kind) and run it from the repo root. It
refuses to write into the repo's own `data/` folder, which holds the simulated demo. It
prints any unit that could not be converted (no cells inside the mask, mostly outside it) and
how many records matched a unit, as counts only. Then run

```r
options(sch.data_dir = "path/to/folder"); shiny::runApp()
```

Geolocations are appended to `corrections.csv` and flags to `flags.csv` in that folder;
the original `records.csv` is never modified.

## Checking real data first

Real data should be checked before it is used, and it never needs to leave the machine it
is held on. Keep it outside the repo, then edit the settings in `data-raw/check_inputs.R`
(your data folder, the polygon layers, optionally a folder of other rasters) and run it
from the repo root:

```bash
Rscript data-raw/check_inputs.R
```

It changes nothing. It prints a report on the mask (it must be WGS84 longitude/latitude),
whether every layer lines up with it, the polygon layers, the records (how many fall inside
the mask, how many match a unit, what the dates look like), and how long one scoring run
takes on the real mask. The report holds **counts and summaries only**: no coordinates,
record ids, place names or unit ids, and counts below 5 are shown as `<5`
(`suppress_below` changes that). Check it against your data-sharing agreement before sharing
it. A problem with a layer's structure or settings is named in the report (a missing id or
name column, a geometry type that is not supported, no coordinate system, points without a
radius), using only the file's name and the column names from your own settings; counts of bad
rows are reported as "some", never as a number. Any other error is withheld, because its text
could contain a path, an id or a value. `details = TRUE` shows full error messages in your own
console; do not share that output.

## Tests

```bash
Rscript tests/test_dates.R
Rscript tests/test_check_inputs.R
Rscript tests/test_candidates.R
Rscript tests/test_prepare_data.R
Rscript tests/test_scoring.R
Rscript tests/test_data_io.R
```

## Status

The prototype runs on simulated data.

| Built | Designed, not built |
|---|---|
| Role tab with Modeller and Entomologist views | Limiting each entomologist's list to their own area |
| MESS and SHAPE scoring against located sites, with a choice of covariates | Sequential "next best" selection |
| Work list by location with record count and month-and-year span | Re-locating a flagged site |
| Click a cell, drag a point, or mark several cells (even split or manual percentages) | Habitat restriction of candidate cells |
| Scoring of narrowed records over their marked cells | A density kernel instead of an even spread within a catchment (see DECISIONS.md, 6f) |
| Polygons, and points with a radius, converted to weighted candidate cells; overlapping units; automatic placement of single-cell units | |
| Unmatched or ambiguous names reported, never guessed | |
| A local check of real inputs that reports counts only | |
| Located sites shown to entomologists, flagging, modeller review | Multi-user storage |
| Append-only corrections and flags logs; recompute after each save | |
| Simulated data (with dates) and tests | |

The map's basemap tiles need internet access.
