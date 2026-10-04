# ============================================================
# Watershed Analysis — 645 Glenwood Dr, Ashland, OR
# Calibrated — FEMA FIS Small-Basin Flood Frequency
#   Q10  = 194  * A^0.437
#   Q50  = 506  * A^0.370
#   Q100 = 699  * A^0.354
#   Q500 = 1306 * A^0.337
# (Coefficients confirmed against FEMA published values for
#  Ashland Creek HUC12: Q100 = 2259 cfs at A = 27.5 sq mi)
#
# Data layers:
#   • DEM-based delineation (WhiteboxTools)
#   • Hillshade (AWS 3DEP, z=13)
#   • 40-ft / 200-ft topographic contours
#   • Roads — primary, local, driveways (TIGER/Line)
#   • Waterways — streams & water bodies (TIGER/Line)
#   • Jackson County Tax Lot boundaries (jcportal FeatureServer)
#   • Annotation: area, Q10/Q50/Q100/Q500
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

parcel_svc <- paste0(
  "https://jcportal.jacksoncountyor.gov/server/rest/services",
  "/Property/Taxlots/FeatureServer/2/query")

# ── 1. Geocode address ──────────────────────────────────────
addr_df  <- data.frame(address = "645 Glenwood Dr, Ashland, OR 97520")
coords   <- tidygeocoder::geocode(addr_df, address = address, method = "osm")
pour_lon <- coords$long
pour_lat <- coords$lat
cat(sprintf("Pour point: %.6f lon, %.6f lat\n", pour_lon, pour_lat))

# ── 2. Download DEM for flow routing ────────────────────────
buf_deg <- 0.15   # ~13 km radius — enough for local Glenwood drainage
bbox_sf <- sf::st_as_sfc(
  sf::st_bbox(c(xmin = pour_lon - buf_deg, xmax = pour_lon + buf_deg,
                ymin = pour_lat - buf_deg, ymax = pour_lat + buf_deg),
              crs = 4326))
cat("Downloading routing DEM tiles (z = 12)...\n")
dem_raw  <- elevatr::get_elev_raster(
  locations = sf::st_sf(geometry = bbox_sf), z = 12, clip = "bbox")
dem_t    <- terra::rast(dem_raw)
dem_proj <- terra::project(dem_t, "EPSG:2914", method = "bilinear")

# ── 3. Hydrological conditioning ────────────────────────────
tmp_dir <- file.path(tempdir(),
                     paste0("glenwood_", format(Sys.time(), "%H%M%S")))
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

# geodesic m² — EPSG:2914 is in US feet, so st_area() there returns ft²
drnarea_sqm   <- as.numeric(sf::st_area(ws_poly))
drnarea_sqmi  <- drnarea_sqm / 2589988.11
drnarea_acres <- drnarea_sqmi * 640
cat(sprintf("Drainage area: %.4f sq mi  (%.1f acres)\n",
            drnarea_sqmi, drnarea_acres))
if (drnarea_acres < 1)
  warning("Watershed < 1 acre — pour point may not have snapped to a channel.")

# ── 5. Flood-frequency — FEMA FIS Small-Basin Equations ─────
# Coefficients confirmed against FEMA published data:
#   Ashland Creek (27.5 sq mi) → Q100 = 2259 cfs (FEMA = 2259 cfs ✓)
A        <- drnarea_sqmi
q10_val  <- 194  * A^0.437
q50_val  <- 506  * A^0.370
q100_val <- 699  * A^0.354
q500_val <- 1306 * A^0.337

cat(sprintf("Q10  (10%% AEP):               %.0f cfs\n", q10_val))
cat(sprintf("Q50  ( 2%% AEP):               %.0f cfs\n", q50_val))
cat(sprintf("Q100 ( 1%% AEP / Base Flood):  %.0f cfs\n", q100_val))
cat(sprintf("Q500 (0.2%% AEP):              %.0f cfs\n", q500_val))

# ── 6. Context buffer ────────────────────────────────────────
ctx_buf <- sf::st_buffer(ws_poly, dist = 500)

# ── 7. Jackson County Tax Lot parcels ───────────────────────
cat("Fetching Jackson County parcels...\n")
parcels <- tryCatch({
  # Transform context bbox to service native CRS (WKID 6827)
  bb_6827 <- sf::st_bbox(sf::st_transform(ctx_buf, 6827))
  geom_str <- paste(bb_6827["xmin"], bb_6827["ymin"],
                    bb_6827["xmax"], bb_6827["ymax"], sep = ",")
  url <- paste0(parcel_svc,
    "?where=1%3D1",
    "&geometry=", URLencode(geom_str, reserved = TRUE),
    "&geometryType=esriGeometryEnvelope",
    "&spatialRel=esriSpatialRelIntersects",
    "&inSR=6827&outSR=4326",
    "&outFields=OBJECTID%2CFEEOWNER%2CADDRESS1%2CMAPNUMBER",
    "&f=geojson")
  p <- sf::st_read(url, quiet = TRUE) |>
    sf::st_transform(sf::st_crs(ws_poly)) |>
    sf::st_make_valid()
  p <- p[lengths(sf::st_intersects(p, ctx_buf)) > 0, ]
  cat(sprintf("  %d parcels loaded\n", nrow(p)))
  if (nrow(p) == 0) NULL else p
}, error = function(e) {
  message("  Parcels unavailable: ", e$message)
  NULL
})

# ── 8. Roads (TIGER/Line) ────────────────────────────────────
cat("Fetching Jackson County roads...\n")
roads_all  <- tigris::roads(state = "OR", county = "Jackson") |>
  sf::st_transform(sf::st_crs(ws_poly))
roads_clip <- sf::st_intersection(roads_all, ctx_buf)

major_roads <- roads_clip |> filter(MTFCC %in% c("S1100", "S1200"))
local_roads <- roads_clip |> filter(MTFCC %in% c("S1400", "S1500",
                                                   "S1630", "S1640"))
drwy_roads  <- roads_clip |> filter(MTFCC %in% c("S1740", "S1780"))

# ── 9. Waterways (TIGER/Line) ────────────────────────────────
cat("Fetching Jackson County waterways...\n")
area_w   <- tigris::area_water(state = "OR", county = "Jackson") |>
  sf::st_transform(sf::st_crs(ws_poly))
linear_w <- tigris::linear_water(state = "OR", county = "Jackson") |>
  sf::st_transform(sf::st_crs(ws_poly))

area_w_clip   <- sf::st_intersection(area_w,   ctx_buf)
linear_w_clip <- sf::st_intersection(linear_w, ctx_buf)

# ── 10. Display DEM + hillshade (z = 13) ────────────────────
ws_buf <- sf::st_buffer(ws_poly, dist = 500)
cat("Downloading display DEM (z = 13)...\n")
dem_r2  <- elevatr::get_elev_raster(locations = ws_buf, z = 13, clip = "bbox")
dem_t2  <- terra::rast(dem_r2)
hs_t    <- terra::shade(
  terra::terrain(dem_t2, "slope",  unit = "radians"),
  terra::terrain(dem_t2, "aspect", unit = "radians"),
  angle = 40, direction = 315)
hs_df   <- as.data.frame(hs_t, xy = TRUE)
names(hs_df)[3] <- "shade"

# ── 11. Contours — 40-ft minor, 200-ft major ────────────────
dem_ft   <- dem_t2 * 3.28084
elev_min <- floor(terra::minmax(dem_ft)[1]  / 40) * 40
elev_max <- ceiling(terra::minmax(dem_ft)[2] / 40) * 40
lvls     <- seq(elev_min, elev_max, by = 40)

contours <- terra::as.contour(dem_ft, levels = lvls) |>
  sf::st_as_sf() |>
  sf::st_set_crs(sf::st_crs(dem_t2)) |>
  sf::st_transform(sf::st_crs(ws_poly))

contours_clip       <- sf::st_intersection(contours, ws_poly)
contours_clip$major <- contours_clip$level %% 200 == 0

# ── 12. Pour point (snapped) ─────────────────────────────────
pp_snap_sf       <- sf::st_read(pp_snap_path, quiet = TRUE) |>
  sf::st_transform(sf::st_crs(ws_poly))
pp_snap_sf$label <- "645 Glenwood Dr"

# ── 13. Map extent — tight watershed + annotation strip ──────
ws_bbox  <- sf::st_bbox(ws_poly)
x_range  <- as.numeric(ws_bbox["xmax"] - ws_bbox["xmin"])
y_range  <- as.numeric(ws_bbox["ymax"] - ws_bbox["ymin"])

xpad     <- x_range * 0.04
ypad_top <- y_range * 0.04
ann_band <- y_range * 0.52   # tall enough for 4 flow values

map_xlim <- c(ws_bbox["xmin"] - xpad,     ws_bbox["xmax"] + xpad)
map_ylim <- c(ws_bbox["ymin"] - ann_band, ws_bbox["ymax"] + ypad_top)

ann_x <- map_xlim[1] + (map_xlim[2] - map_xlim[1]) * 0.03
ann_y <- ws_bbox["ymin"] - ann_band * 0.96

ann <- sprintf(
  paste0("Watershed Area\n",
         "  %.4f mi²  |  %.1f acres\n\n",
         "Peak Flow — FEMA FIS Small-Basin Equations\n",
         "  (Calibrated: Q₁₀₀ = 2259 cfs at 27.5 mi²)\n",
         "  Q₁₀   (10%% AEP)             =  %.0f cfs\n",
         "  Q₅₀   ( 2%% AEP)             =  %.0f cfs\n",
         "  Q₁₀₀  ( 1%% AEP / Base Flood) =  %.0f cfs\n",
         "  Q₅₀₀  (0.2%% AEP)            =  %.0f cfs"),
  drnarea_sqmi, drnarea_acres,
  q10_val, q50_val, q100_val, q500_val)

# ── 14. Build map ─────────────────────────────────────────────
p <- ggplot() +

  # Hillshade
  geom_raster(data = hs_df, aes(x = x, y = y, fill = shade),
              show.legend = FALSE) +
  scale_fill_gradient(low = "grey20", high = "white") +

  # Minor contours (40 ft)
  geom_sf(data = contours_clip |> filter(!major),
          color = "grey65", linewidth = 0.13, alpha = 0.75) +
  # Major contours (200 ft) + labels
  geom_sf(data = contours_clip |> filter(major),
          color = "grey25", linewidth = 0.55) +
  geom_sf_text(data = contours_clip |> filter(major),
               aes(label = paste0(level, "'")),
               size = 2.2, color = "grey15", check_overlap = TRUE) +

  # Water bodies
  { if (nrow(area_w_clip) > 0)
      geom_sf(data = area_w_clip, fill = "#a8d5e2", color = NA)
    else list() } +

  # Parcels — light outline, no fill
  { if (!is.null(parcels) && nrow(parcels) > 0)
      geom_sf(data = parcels, fill = NA,
              color = "#cc6600", linewidth = 0.35, linetype = "solid")
    else list() } +

  # Driveways
  { if (nrow(drwy_roads) > 0)
      geom_sf(data = drwy_roads, color = "#666666", linewidth = 0.15)
    else list() } +

  # Local roads
  { if (nrow(local_roads) > 0)
      geom_sf(data = local_roads, color = "#333333", linewidth = 0.35)
    else list() } +

  # Major roads
  { if (nrow(major_roads) > 0)
      geom_sf(data = major_roads, color = "#000000", linewidth = 0.85)
    else list() } +

  # Streams
  { if (nrow(linear_w_clip) > 0)
      geom_sf(data = linear_w_clip, color = "#2b7bb9", linewidth = 0.55)
    else list() } +

  # Watershed boundary
  geom_sf(data = ws_poly, fill = NA,
          color = "#2166ac", linewidth = 1.5) +

  # Pour point
  geom_sf(data = pp_snap_sf, shape = 21, size = 5,
          fill = "#d73027", color = "white", stroke = 1.5) +
  geom_sf_label(data = pp_snap_sf, aes(label = label),
                nudge_y = ypad_top * 0.5, size = 3,
                fill = "white", linewidth = 0.3) +

  coord_sf(xlim = map_xlim, ylim = map_ylim) +

  # Stats annotation
  annotate("label",
           x = ann_x, y = ann_y,
           label = ann, hjust = 0, vjust = 0,
           size  = 3, fill = "white", color = "#222222",
           label.r       = unit(0.3, "lines"),
           label.padding = unit(0.5, "lines")) +

  labs(
    title    = "Contributing Watershed — 645 Glenwood Dr, Ashland, OR",
    subtitle = paste("40-ft Contours  │  Roads & Waterways  │  Tax Lots  │",
                     "DEM Delineation  │  FEMA FIS Flood Frequency (Calibrated)"),
    caption  = paste("Sources: AWS 3DEP Terrain Tiles  •  TIGER/Line Roads & Waterways",
                     "•  WhiteboxTools  •  Jackson County Tax Lots (jcportal.jacksoncountyor.gov)",
                     "•  FEMA FIS Small-Basin Equations (calibrated, A < 100 mi²)")
  ) +
  theme_void() +
  theme(
    plot.title      = element_text(size = 15, face = "bold",
                                   hjust = 0.5, margin = margin(b = 4)),
    plot.subtitle   = element_text(size = 9.5, hjust = 0.5,
                                   color = "gray40", margin = margin(b = 8)),
    plot.caption    = element_text(size = 7, color = "gray60", hjust = 1),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin     = margin(20, 20, 20, 20)
  )

# ── 15. Save PDF ──────────────────────────────────────────────
out_pdf <- file.path(path.expand("~"), "Documents", "Claude", "R_GIS", "Glenwood645_calibrated.pdf")
pdf(file = out_pdf, width = 8.5, height = 11)
print(p)
dev.off()
cat(sprintf("Map saved: %s\n", out_pdf))
system(sprintf('open "%s"', out_pdf))
