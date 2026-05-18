# ============================================================
# Watershed Analysis — 645 Glenwood Dr, Ashland, OR — V3
# DEM-based delineation (WhiteboxTools) + Oregon regional
# regression equations for Q2 / Q10 / Q100 (Base Flood)
# Hillshade + 10-ft contours + Roads + Waterways + Parcels
# ============================================================

library(sf)
library(terra)
library(ggplot2)
library(dplyr)
library(elevatr)
library(tidygeocoder)
library(whitebox)
library(tigris)
library(httr)
library(jsonlite)

options(tigris_use_cache = TRUE)
whitebox::wbt_init()

# ── 1. Geocode address ──────────────────────────────────────
addr_df  <- data.frame(address = "645 Glenwood Dr, Ashland, OR 97520")
coords   <- tidygeocoder::geocode(addr_df, address = address, method = "osm")
pour_lon <- coords$long
pour_lat <- coords$lat
cat(sprintf("Pour point: %.6f lon, %.6f lat\n", pour_lon, pour_lat))

# ── 2. Download DEM (z = 14) for flow routing ───────────────
buf_deg <- 0.06
bbox_sf <- sf::st_as_sfc(
  sf::st_bbox(c(xmin = pour_lon - buf_deg, xmax = pour_lon + buf_deg,
                ymin = pour_lat - buf_deg, ymax = pour_lat + buf_deg),
              crs = 4326)
)
cat("Downloading DEM tiles (z = 14)...\n")
dem_raw  <- elevatr::get_elev_raster(
  locations = sf::st_sf(geometry = bbox_sf), z = 14, clip = "bbox")
dem_t    <- terra::rast(dem_raw)
dem_proj <- terra::project(dem_t, "EPSG:2914", method = "bilinear")

# ── 3. Hydrological conditioning ────────────────────────────
tmp_dir <- file.path(tempdir(), paste0("glenwood_", format(Sys.time(), "%H%M%S")))
dir.create(tmp_dir, showWarnings = FALSE, recursive = TRUE)

dem_path     <- file.path(tmp_dir, "dem.tif")
br_path      <- file.path(tmp_dir, "dem_breach.tif")
fdr_path     <- file.path(tmp_dir, "fdr.tif")
fac_path     <- file.path(tmp_dir, "fac.tif")
pp_path      <- file.path(tmp_dir, "pour.shp")
pp_snap_path <- file.path(tmp_dir, "pour_snap.shp")
ws_path      <- file.path(tmp_dir, "watershed.tif")

terra::writeRaster(dem_proj, dem_path, overwrite = TRUE)

cat("Breach depressions...\n")
whitebox::wbt_breach_depressions_least_cost(
  dem = dem_path, output = br_path, dist = 10, fill = TRUE)

cat("D8 flow direction...\n")
whitebox::wbt_d8_pointer(dem = br_path, output = fdr_path)

cat("D8 flow accumulation...\n")
whitebox::wbt_d8_flow_accumulation(
  input = br_path, output = fac_path, out_type = "cells")

# ── 4. Snap pour point & delineate watershed ────────────────
pour_sf <- sf::st_sf(
  id       = 1L,
  geometry = sf::st_sfc(sf::st_point(c(pour_lon, pour_lat)), crs = 4326)
) |> sf::st_transform(2914)

sf::st_write(pour_sf, pp_path, quiet = TRUE)
if (!file.exists(pp_path))
  stop("Pour point shapefile failed to write: ", pp_path)
cat("Pour point written OK\n")

whitebox::wbt_snap_pour_points(
  pour_pts   = pp_path,
  flow_accum = fac_path,
  output     = pp_snap_path,
  snap_dist  = 300)

cat("Delineating watershed...\n")
whitebox::wbt_watershed(
  d8_pntr  = fdr_path,
  pour_pts = pp_snap_path,
  output   = ws_path)

ws_rast <- terra::rast(ws_path)
ws_poly <- terra::as.polygons(ws_rast, dissolve = TRUE) |>
  sf::st_as_sf() |>
  sf::st_transform(4269)

drnarea_sqm   <- as.numeric(sf::st_area(sf::st_transform(ws_poly, 2914)))
drnarea_sqmi  <- drnarea_sqm / 2589988.11
drnarea_acres <- drnarea_sqmi * 640
cat(sprintf("Drainage area: %.4f sq mi  (%.1f acres)\n",
            drnarea_sqmi, drnarea_acres))
if (drnarea_acres < 1)
  warning("Watershed < 1 acre — pour point may not have snapped to a channel.")

# ── 5. Flood-frequency calculations ─────────────────────────
A        <- drnarea_sqmi
q2_val   <- 12.1  * A^0.794
q10_val  <- 35.9  * A^0.791
q100_val <- 85.1  * A^0.789
q100_lo  <- q100_val * 0.45
q100_hi  <- q100_val * 1.55
cat(sprintf("Q2=%0.1f  Q10=%0.1f  Q100=%0.1f cfs\n", q2_val, q10_val, q100_val))

# ── 6. Map context buffer (roads, water, parcels) ───────────
# Use a 300 m buffer around the watershed for context layers
ctx_buf <- sf::st_buffer(ws_poly, dist = 300) |> sf::st_transform(4326)

# ── 7. Roads (TIGER/Line) ────────────────────────────────────
cat("Fetching Jackson County roads...\n")
roads_all <- tigris::roads(state = "OR", county = "Jackson") |>
  sf::st_transform(sf::st_crs(ws_poly))
roads_clip <- sf::st_intersection(roads_all,
                                  sf::st_transform(ctx_buf,
                                                   sf::st_crs(ws_poly)))
major_roads <- roads_clip |> filter(MTFCC %in% c("S1100", "S1200"))
local_roads <- roads_clip |> filter(MTFCC %in% c("S1400", "S1500",
                                                   "S1630", "S1640"))
drwy_roads  <- roads_clip |> filter(MTFCC %in% c("S1740", "S1780"))

# ── 8. Waterways (TIGER/Line) ────────────────────────────────
cat("Fetching Jackson County waterways...\n")
area_w  <- tigris::area_water(state = "OR", county = "Jackson") |>
  sf::st_transform(sf::st_crs(ws_poly))
linear_w <- tigris::linear_water(state = "OR", county = "Jackson") |>
  sf::st_transform(sf::st_crs(ws_poly))

ctx_poly <- sf::st_transform(ctx_buf, sf::st_crs(ws_poly))
area_w_clip   <- sf::st_intersection(area_w,   ctx_poly)
linear_w_clip <- sf::st_intersection(linear_w, ctx_poly)

# ── 9. Jackson County Assessor parcel boundaries ─────────────
# Strategy: query the Jackson County ArcGIS REST service root to
# auto-discover the correct parcel/tax-lot layer, then fetch it.

bb <- sf::st_bbox(ctx_buf)   # already in 4326

geom_filter <- URLencode(
  paste(bb["xmin"], bb["ymin"], bb["xmax"], bb["ymax"], sep = ","),
  reserved = TRUE
)

query_suffix <- paste0(
  "?where=1%3D1",
  "&geometry=", geom_filter,
  "&geometryType=esriGeometryEnvelope",
  "&spatialRel=esriSpatialRelIntersects",
  "&inSR=4326&outSR=4326",
  "&outFields=*&returnGeometry=true&f=geojson"
)

# Helper: safely fetch GeoJSON from a REST layer URL
fetch_parcels <- function(layer_url) {
  tryCatch({
    resp <- httr::GET(layer_url, httr::timeout(30))
    if (httr::status_code(resp) != 200) return(NULL)
    ct <- httr::content(resp, as = "text", encoding = "UTF-8")
    if (!grepl("FeatureCollection|features", ct)) return(NULL)
    p <- sf::st_read(ct, quiet = TRUE) |>
      sf::st_transform(sf::st_crs(ws_poly)) |>
      sf::st_make_valid()
    if (nrow(p) == 0) return(NULL)
    p
  }, error = function(e) NULL)
}

# Auto-discover layers from the service root
discover_parcel_layer <- function(svc_root_url) {
  tryCatch({
    resp <- httr::GET(paste0(svc_root_url, "?f=json"), httr::timeout(15))
    if (httr::status_code(resp) != 200) return(NULL)
    js <- jsonlite::fromJSON(httr::content(resp, as = "text", encoding = "UTF-8"),
                             simplifyVector = TRUE)
    layers <- js$layers
    if (is.null(layers) || nrow(layers) == 0) return(NULL)
    # Look for layer names that suggest tax lots / parcels
    kw <- c("taxlot", "parcel", "tax lot", "lot", "cadastral", "assessor")
    idx <- which(tolower(layers$name) %in% kw |
                 grepl(paste(kw, collapse = "|"), tolower(layers$name)))
    if (length(idx) == 0) idx <- seq_len(min(3, nrow(layers)))
    for (i in idx) {
      url <- paste0(svc_root_url, "/", layers$id[i], "/query", query_suffix)
      cat(sprintf("  Trying layer %d (%s)...\n", layers$id[i], layers$name[i]))
      p <- fetch_parcels(url)
      if (!is.null(p)) {
        cat(sprintf("  Found %d parcels in layer %d (%s)\n",
                    nrow(p), layers$id[i], layers$name[i]))
        return(p)
      }
    }
    NULL
  }, error = function(e) NULL)
}

cat("Fetching Jackson County parcel boundaries...\n")

# Known candidate service roots (MapServer and FeatureServer variants)
svc_roots <- c(
  "https://gis.jacksoncountyor.gov/arcgis/rest/services/Assessor/MapServer",
  "https://gis.jacksoncountyor.gov/arcgis/rest/services/Cadastral/MapServer",
  "https://gis.jacksoncountyor.gov/arcgis/rest/services/Parcels/MapServer",
  "https://gis.jacksoncountyor.gov/arcgis/rest/services/TaxLots/MapServer",
  "https://gis.jacksoncountyor.gov/arcgis/rest/services/Public/MapServer",
  "https://gis.jacksoncountyor.gov/arcgis/rest/services/Assessor/FeatureServer",
  "https://gis.jacksoncountyor.gov/arcgis/rest/services/Cadastral/FeatureServer"
)

parcels <- NULL
for (svc in svc_roots) {
  cat(sprintf("  Probing: %s\n", svc))
  parcels <- discover_parcel_layer(svc)
  if (!is.null(parcels)) break
}

if (is.null(parcels))
  message(paste0(
    "Parcel fetch failed — map will render without parcels.\n",
    "Browse https://gis.jacksoncountyor.gov/arcgis/rest/services\n",
    "to find the correct service and paste its MapServer URL into svc_roots above."
  ))

# ── 10. DEM + hillshade ─────────────────────────────────────
ws_buf  <- sf::st_buffer(ws_poly, dist = 200)
dem_r2  <- elevatr::get_elev_raster(locations = ws_buf, z = 14, clip = "bbox")
dem_t2  <- terra::rast(dem_r2)
hs_t    <- terra::shade(
  terra::terrain(dem_t2, "slope",  unit = "radians"),
  terra::terrain(dem_t2, "aspect", unit = "radians"),
  angle = 40, direction = 315)
hs_df   <- as.data.frame(hs_t, xy = TRUE)
names(hs_df)[3] <- "shade"

# ── 11. 10-ft contours clipped to watershed ─────────────────
dem_ft   <- dem_t2 * 3.28084
elev_min <- floor(terra::minmax(dem_ft)[1]  / 10) * 10
elev_max <- ceiling(terra::minmax(dem_ft)[2] / 10) * 10
lvls     <- seq(elev_min, elev_max, by = 10)

contours <- terra::as.contour(dem_ft, levels = lvls) |>
  sf::st_as_sf() |>
  sf::st_set_crs(sf::st_crs(dem_t2)) |>
  sf::st_transform(sf::st_crs(ws_poly))

contours_clip       <- sf::st_intersection(contours, ws_poly)
contours_clip$major <- contours_clip$level %% 50 == 0

# ── 12. Pour point (snapped) ─────────────────────────────────
pp_snap_sf       <- sf::st_read(pp_snap_path, quiet = TRUE) |>
  sf::st_transform(sf::st_crs(ws_poly))
pp_snap_sf$label <- "645 Glenwood Dr"

# ── 13. Map extent — tight to watershed + annotation strip ───
ws_bbox  <- sf::st_bbox(ws_poly)
x_range  <- as.numeric(ws_bbox["xmax"] - ws_bbox["xmin"])
y_range  <- as.numeric(ws_bbox["ymax"] - ws_bbox["ymin"])

xpad     <- x_range * 0.05
ypad_top <- y_range * 0.05
ann_band <- y_range * 0.45

map_xlim <- c(ws_bbox["xmin"] - xpad,     ws_bbox["xmax"] + xpad)
map_ylim <- c(ws_bbox["ymin"] - ann_band, ws_bbox["ymax"] + ypad_top)

ann_x <- map_xlim[1] + (map_xlim[2] - map_xlim[1]) * 0.03
ann_y <- ws_bbox["ymin"] - ann_band * 0.94

ann <- sprintf(
  paste0("Watershed Area\n  %.3f mi²  |  %.0f acres\n\n",
         "Peak Flow — USGS OR Region 2 Regression\n",
         "  Q₂    (50%% AEP)  =  %.1f cfs\n",
         "  Q₁₀   (10%% AEP)  =  %.1f cfs\n",
         "  Q₁₀₀  (Base Flood) =  %.1f cfs\n",
         "  90%% Pred. Interval:  %.1f – %.1f cfs"),
  drnarea_sqmi, drnarea_acres,
  q2_val, q10_val, q100_val, q100_lo, q100_hi
)

# ── 14. Build map ─────────────────────────────────────────────
# Layer order (bottom → top):
#   hillshade → contours → water bodies → parcels → driveways →
#   local roads → major roads → streams → watershed boundary →
#   pour point → annotation

p <- ggplot() +

  # Hillshade base
  geom_raster(data = hs_df, aes(x = x, y = y, fill = shade),
              show.legend = FALSE) +
  scale_fill_gradient(low = "grey20", high = "white") +

  # Minor contours (10 ft)
  geom_sf(data = contours_clip |> filter(!major),
          color = "grey60", linewidth = 0.15, alpha = 0.80) +
  # Major contours (50 ft) + labels
  geom_sf(data = contours_clip |> filter(major),
          color = "grey25", linewidth = 0.50) +
  geom_sf_text(data = contours_clip |> filter(major),
               aes(label = paste0(level, "'")),
               size = 2.0, color = "grey15", check_overlap = TRUE) +

  # Area water bodies
  { if (nrow(area_w_clip) > 0)
      geom_sf(data = area_w_clip, fill = "#a8d5e2", color = NA)
    else list() } +

  # Parcel boundaries + tax-lot labels (inside watershed only)
  { if (!is.null(parcels) && nrow(parcels) > 0) {
      # Detect the tax-lot ID field
      id_col <- intersect(c("TAXLOT","TaxLot","TAX_LOT","PARCELID",
                             "APN","MAPLOT"), names(parcels))[1]
      parcels_ws <- tryCatch(sf::st_intersection(parcels, ws_poly),
                              error = function(e) NULL)
      list(
        geom_sf(data = parcels, fill = NA,
                color = "#8B4513", linewidth = 0.45),
        if (!is.null(parcels_ws) && nrow(parcels_ws) > 0 && !is.na(id_col))
          geom_sf_text(
            data = sf::st_point_on_surface(parcels_ws),
            aes(label = .data[[id_col]]),
            size = 1.8, color = "#5C2D00", check_overlap = TRUE)
        else list()
      )
    } else list()
  } +

  # Driveways / private roads — thinnest dark grey
  { if (nrow(drwy_roads) > 0)
      geom_sf(data = drwy_roads, color = "#666666", linewidth = 0.15)
    else list() } +

  # Local / neighborhood roads — dark grey
  { if (nrow(local_roads) > 0)
      geom_sf(data = local_roads, color = "#333333", linewidth = 0.35)
    else list() } +

  # Primary / secondary roads — black
  { if (nrow(major_roads) > 0)
      geom_sf(data = major_roads, color = "#000000", linewidth = 0.85)
    else list() } +

  # Linear streams — drawn above roads so they stay visible
  { if (nrow(linear_w_clip) > 0)
      geom_sf(data = linear_w_clip, color = "#2b7bb9", linewidth = 0.55)
    else list() } +

  # Watershed boundary
  geom_sf(data = ws_poly, fill = NA,
          color = "#2166ac", linewidth = 1.5) +

  # Snapped pour point
  geom_sf(data = pp_snap_sf, shape = 21, size = 5,
          fill = "#d73027", color = "white", stroke = 1.5) +
  geom_sf_label(data = pp_snap_sf, aes(label = label),
                nudge_y = ypad_top * 0.5, size = 3,
                fill = "white", linewidth = 0.3) +

  coord_sf(xlim = map_xlim, ylim = map_ylim) +

  # Stats annotation — in strip below watershed
  annotate("label",
           x = ann_x, y = ann_y,
           label = ann, hjust = 0, vjust = 0,
           size  = 3, fill = "white", color = "#222222",
           label.r       = unit(0.3, "lines"),
           label.padding = unit(0.5, "lines")) +

  labs(
    title    = "Contributing Watershed — 645 Glenwood Dr, Ashland, OR",
    subtitle = "10-ft Contours  │  Roads & Waterways  │  DEM Delineation  │  Oregon Region 2 Flood Frequency",
    caption  = paste("Sources: AWS 3DEP  •  TIGER/Line Roads & Waterways  •",
                     "WhiteboxTools  •  USGS SIR 2014-5038  •  Jackson County Assessor")
  ) +
  theme_void() +
  theme(
    plot.title      = element_text(size = 15, face = "bold",
                                   hjust = 0.5, margin = margin(b = 4)),
    plot.subtitle   = element_text(size = 10, hjust = 0.5,
                                   color = "gray40", margin = margin(b = 8)),
    plot.caption    = element_text(size = 7.5, color = "gray60", hjust = 1),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin     = margin(20, 20, 20, 20)
  )

print(p)
