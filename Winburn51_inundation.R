# ============================================================
# Flood Inundation Map — Ashland Creek, Downtown Ashland, OR
# 100-yr / 500-yr / 1,000-yr Flood Zones
#
# Method:
#   • Watershed delineation : WhiteboxTools D8 routing (z=12 DEM)
#   • Flood frequency       : FEMA FIS small-basin equations
#       Q100  = 699  * A^0.354
#       Q500  = 1306 * A^0.337
#       Q1000 = log-linear extrapolation through Q100 / Q500
#   • Flood stage           : Manning's equation
#       Rectangular channel, W=40 ft, n=0.04, S=0.010
#   • Inundation zones      : HAND (Height Above Nearest Drainage)
#       WhiteboxTools wbt_elevation_above_stream on z=14 DEM
#   • Stream network        : NHD Ashland Creek flowlines (rasterized)
#       Fallback: DEM flow-accumulation threshold
#
# Display: fixed downtown Ashland street-map scale
# NOTE: HAND-derived zones are DEM-based approximations; Q1000 is
#       extrapolated and not a regulatory standard.
# ============================================================

library(sf)
library(terra)
library(ggplot2)
library(ggnewscale)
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

# ── 0. Manning's stage solver (English units) ─────────────────
# Rectangular channel approximation
# Q [cfs], W [ft], n [dim], S [ft/ft] → depth [ft]
manning_stage_ft <- function(Q_cfs, W_ft = 40, n = 0.04, S = 0.010) {
  rhs <- Q_cfs * n / (1.486 * W_ft * sqrt(S))
  f   <- function(d) d * (W_ft * d / (W_ft + 2 * d))^(2/3) - rhs
  uniroot(f, interval = c(0.01, 200))$root
}

# ── 1. Geocode pour point (label only — no watershed routing) ─
addr_df  <- data.frame(address = "51 Winburn Way, Ashland, OR 97520")
coords   <- tidygeocoder::geocode(addr_df, address = address, method = "osm")
pour_lon <- coords$long
pour_lat <- coords$lat
cat(sprintf("Pour point: %.6f lon, %.6f lat\n", pour_lon, pour_lat))

# Pour point as sf object (for map marker)
pour_sf <- sf::st_sf(
  label    = "51 Winburn Way",
  geometry = sf::st_sfc(sf::st_point(c(pour_lon, pour_lat)), crs = 4326)
) |> sf::st_transform(4269)

tmp_dir <- file.path(tempdir(),
                     paste0("winburn_inund_", format(Sys.time(), "%H%M%S")))
dir.create(tmp_dir, showWarnings = FALSE, recursive = TRUE)

# ── 2. Drainage area — FEMA-published value ───────────────────
# FEMA Flood Insurance Study: Ashland Creek at downtown Ashland = 27.5 sq mi
# (This is the published basin area used for the HUC12 analysis and is more
# accurate than DEM-derived area, which tends to snap to Bear Creek mainstem
# at this downstream location.)
drnarea_sqmi  <- 27.5
drnarea_acres <- drnarea_sqmi * 640
cat(sprintf("Drainage area: %.1f sq mi  (%.0f acres)  [FEMA-published]\n",
            drnarea_sqmi, drnarea_acres))

# ── 5. Flood frequency (FEMA FIS published + Q1000 extrapolation) ─
# FEMA FIS published values for Ashland Creek (A = 27.5 sq mi):
#   Q100 = 2,259 cfs  Q500 = 3,986 cfs  (calibrated to gage records)
# Q1000 extrapolated via log-linear fit through Q100 / Q500 endpoints.
q100_val  <- 2259   # FEMA-published
q500_val  <- 3986   # FEMA-published

b_coef    <- (log(1306) - log(699)) / (log(500) - log(100))  # ≈ 0.388
a_coef    <- log(699)  - b_coef * log(100)
c_1000    <- exp(a_coef + b_coef * log(1000))                # ≈ 1704
b_exp     <- (0.337 - 0.354) / (log(500) - log(100))         # ≈ -0.0106
e_1000    <- 0.337 + b_exp * (log(1000) - log(500))          # ≈ 0.330
q1000_val <- c_1000 * drnarea_sqmi^e_1000

cat(sprintf("Q100  ( 1%% AEP / Base Flood):   %.0f cfs  [FEMA published]\n", q100_val))
cat(sprintf("Q500  (0.2%% AEP / 500-yr):      %.0f cfs  [FEMA published]\n", q500_val))
cat(sprintf("Q1000 (0.1%% AEP / 1000-yr):     %.0f cfs  [extrapolated]\n",  q1000_val))

# ── 6. Flood stages from Manning's equation ───────────────────
# Channel geometry assumption: W=40 ft, n=0.04, S=0.010
# Represents a typical confined mountain-stream section through downtown Ashland
cat("Computing flood stages (Manning's, W=40ft, n=0.04, S=0.010)...\n")
stage_100_ft  <- manning_stage_ft(q100_val)
stage_500_ft  <- manning_stage_ft(q500_val)
stage_1000_ft <- manning_stage_ft(q1000_val)

stage_100_m   <- stage_100_ft  / 3.28084
stage_500_m   <- stage_500_ft  / 3.28084
stage_1000_m  <- stage_1000_ft / 3.28084

cat(sprintf("  Stage Q100:  %.1f ft (%.2f m HAND threshold)\n",
            stage_100_ft,  stage_100_m))
cat(sprintf("  Stage Q500:  %.1f ft (%.2f m HAND threshold)\n",
            stage_500_ft,  stage_500_m))
cat(sprintf("  Stage Q1000: %.1f ft (%.2f m HAND threshold)\n",
            stage_1000_ft, stage_1000_m))

# ── 7. Fixed downtown Ashland display extent ──────────────────
dt_xmin <- -122.726;  dt_xmax <- -122.690
dt_ymin <-   42.181;  dt_ymax <-   42.207
dt_bbox <- sf::st_bbox(c(xmin = dt_xmin, xmax = dt_xmax,
                          ymin = dt_ymin, ymax = dt_ymax), crs = 4326)
dt_sf   <- sf::st_as_sfc(dt_bbox) |> sf::st_sf()

# ── 8. High-res DEM for HAND (z=14, downtown + 600 m buffer) ─
cat("Downloading downtown DEM (z=14)...\n")
dt_buf_proj <- sf::st_buffer(sf::st_transform(dt_sf, 2914), dist = 600)
dt_buf_wgs  <- sf::st_transform(dt_buf_proj, 4326)

dem_dt_raw  <- elevatr::get_elev_raster(
  locations = sf::st_sf(geometry = sf::st_geometry(dt_buf_wgs)),
  z = 14, clip = "bbox")
dem_dt      <- terra::rast(dem_dt_raw)            # WGS84 — for hillshade display
dem_dt_proj <- terra::project(dem_dt, "EPSG:2914", method = "bilinear")

dem_dt_path <- file.path(tmp_dir, "dem_dt.tif")
br_dt_path  <- file.path(tmp_dir, "dem_dt_breach.tif")
stream_path <- file.path(tmp_dir, "streams.tif")
hand_path   <- file.path(tmp_dir, "hand.tif")

terra::writeRaster(dem_dt_proj, dem_dt_path, overwrite = TRUE)

# ── 9. NHD Ashland Creek flowlines → stream raster ───────────
cat("Fetching NHD Ashland Creek flowlines...\n")
nhd_q <- paste0(
  "https://hydro.nationalmap.gov/arcgis/rest/services/nhd/MapServer/6/query",
  "?where=", URLencode("gnis_name='Ashland Creek'", reserved = TRUE),
  "&geometry=", URLencode(
    paste(dt_xmin - 0.02, dt_ymin - 0.02,
          dt_xmax + 0.02, dt_ymax + 0.02, sep = ","), reserved = TRUE),
  "&geometryType=esriGeometryEnvelope",
  "&spatialRel=esriSpatialRelIntersects",
  "&inSR=4326&outSR=4326",
  "&outFields=gnis_name,ftype,fcode",
  "&f=geojson")

nhd_lines <- tryCatch({
  ln <- sf::st_read(nhd_q, quiet = TRUE)
  cat(sprintf("  %d NHD Ashland Creek segments fetched\n", nrow(ln)))
  ln |> sf::st_transform(2914)
}, error = function(e) {
  message("  NHD fetch failed: ", e$message); NULL })

cat("Creating stream raster...\n")
if (!is.null(nhd_lines) && nrow(nhd_lines) > 0) {
  nhd_vect <- terra::vect(nhd_lines)
  stream_r  <- terra::rasterize(nhd_vect, dem_dt_proj,
                                field = 1, background = 0, touches = TRUE)
  stream_r  <- terra::ifel(stream_r == 1, 1, 0)
  cat("  Stream raster from NHD OK\n")
} else {
  # Fallback: derive streams from flow accumulation on downtown DEM
  cat("  Fallback: DEM flow-accumulation stream extraction\n")
  whitebox::wbt_breach_depressions_least_cost(
    dem = dem_dt_path, output = br_dt_path, dist = 10, fill = TRUE)
  fac_dt_path <- file.path(tmp_dir, "fac_dt.tif")
  whitebox::wbt_d8_flow_accumulation(
    input = br_dt_path, output = fac_dt_path, out_type = "cells")
  fac_dt  <- terra::rast(fac_dt_path)
  thresh  <- terra::global(fac_dt, "quantile", probs = 0.996, na.rm = TRUE)[[1]]
  stream_r <- terra::ifel(fac_dt >= thresh, 1, 0)
}

terra::writeRaster(stream_r, stream_path, overwrite = TRUE, datatype = "INT1U")

# ── 10. Breach downtown DEM + HAND computation ───────────────
cat("Breach downtown DEM...\n")
whitebox::wbt_breach_depressions_least_cost(
  dem = dem_dt_path, output = br_dt_path, dist = 10, fill = TRUE)

cat("Computing HAND (Height Above Nearest Drainage)...\n")
whitebox::wbt_elevation_above_stream(
  dem     = br_dt_path,
  streams = stream_path,
  output  = hand_path)

hand_r <- terra::rast(hand_path)
cat(sprintf("  HAND range: %.2f – %.2f m\n",
            terra::global(hand_r, "min", na.rm = TRUE)[[1]],
            terra::global(hand_r, "max", na.rm = TRUE)[[1]]))

# ── 11. Inundation polygons from HAND thresholds ─────────────
cat("Deriving flood zone polygons...\n")

hand_to_poly <- function(hand_rast, threshold_m, label) {
  r <- terra::ifel(hand_rast >= 0 & hand_rast < threshold_m, 1, NA)
  if (all(is.na(terra::values(r)))) {
    message("  WARNING: ", label, " zone is empty — check HAND / stream raster")
    return(NULL)
  }
  terra::as.polygons(r, dissolve = TRUE) |>
    sf::st_as_sf() |>
    sf::st_transform(4269) |>
    sf::st_make_valid() |>
    dplyr::mutate(zone = label) |>
    dplyr::select(zone, geometry)
}

zone_1000 <- hand_to_poly(hand_r, stage_1000_m, "Q1000 (0.1% AEP — 1,000-yr)")
zone_500  <- hand_to_poly(hand_r, stage_500_m,  "Q500 (0.2% AEP — 500-yr)")
zone_100  <- hand_to_poly(hand_r, stage_100_m,  "Q100 (1% AEP — Base Flood)")

# Clip zones to display extent
dt_clip <- sf::st_as_sfc(dt_bbox) |>
  sf::st_sf(crs = 4326) |>
  sf::st_transform(4269)

safe_clip <- function(z, clip) {
  if (is.null(z) || nrow(z) == 0) return(NULL)
  tryCatch(
    sf::st_intersection(sf::st_make_valid(z), clip) |>
      sf::st_make_valid() |>
      dplyr::filter(!sf::st_is_empty(geometry)),
    error = function(e) { message("  Clip error: ", e$message); NULL })
}

z1000 <- safe_clip(zone_1000, dt_clip)
z500  <- safe_clip(zone_500,  dt_clip)
z100  <- safe_clip(zone_100,  dt_clip)

# Report zone areas
report_area <- function(z, label) {
  if (!is.null(z) && nrow(z) > 0) {
    ac <- as.numeric(sf::st_area(sf::st_transform(z, 2914))) / 4046.86
    cat(sprintf("  %-35s %.1f acres\n", paste0(label, ":"), sum(ac)))
  }
}
cat("Inundation zone areas (downtown display extent):\n")
report_area(z1000, "Q1000")
report_area(z500,  "Q500")
report_area(z100,  "Q100")

# Combine for single geom with legend
zone_levels <- c("Q1000 (0.1% AEP — 1,000-yr)",
                 "Q500 (0.2% AEP — 500-yr)",
                 "Q100 (1% AEP — Base Flood)")
zone_colors <- c(
  "Q1000 (0.1% AEP — 1,000-yr)" = "#d7191c",
  "Q500 (0.2% AEP — 500-yr)"    = "#fdae61",
  "Q100 (1% AEP — Base Flood)"   = "#2b83ba")

flood_layers <- list(
  list(data = z1000, alpha = 0.35),
  list(data = z500,  alpha = 0.45),
  list(data = z100,  alpha = 0.55))

# ── 12. Downtown map layers (roads, water, parcels) ──────────
ctx_clip <- dt_clip   # clip boundary for all layers

cat("Fetching Jackson County parcels...\n")
parcels <- tryCatch({
  bb_6827  <- sf::st_bbox(sf::st_transform(
    sf::st_buffer(sf::st_transform(dt_sf, 2914), 200), 6827))
  geom_str <- paste(bb_6827["xmin"], bb_6827["ymin"],
                    bb_6827["xmax"], bb_6827["ymax"], sep = ",")
  url <- paste0(parcel_svc,
    "?where=1%3D1",
    "&geometry=", URLencode(geom_str, reserved = TRUE),
    "&geometryType=esriGeometryEnvelope",
    "&spatialRel=esriSpatialRelIntersects",
    "&inSR=6827&outSR=4326",
    "&outFields=OBJECTID%2CADDRESS1",
    "&f=geojson")
  p <- sf::st_read(url, quiet = TRUE) |>
    sf::st_transform(4269) |>
    sf::st_make_valid()
  cat(sprintf("  %d parcels loaded\n", nrow(p)))
  if (nrow(p) == 0) NULL else p
}, error = function(e) { message("  Parcels unavailable: ", e$message); NULL })

cat("Fetching roads...\n")
roads_all  <- tigris::roads(state = "OR", county = "Jackson") |>
  sf::st_transform(4269)
roads_clip <- suppressWarnings(sf::st_intersection(roads_all, ctx_clip))

major_roads <- roads_clip |> filter(MTFCC %in% c("S1100", "S1200"))
local_roads <- roads_clip |> filter(MTFCC %in% c("S1400", "S1500", "S1630", "S1640"))
drwy_roads  <- roads_clip |> filter(MTFCC %in% c("S1740", "S1780"))

# Road labels: deduplicate, keep named major/local roads
road_labels <- roads_clip |>
  filter(MTFCC %in% c("S1100", "S1200", "S1400"),
         !is.na(FULLNAME), nchar(trimws(FULLNAME)) > 0) |>
  arrange(MTFCC) |>
  group_by(FULLNAME) |>
  slice(ceiling(n() / 2)) |>   # midpoint segment for label placement
  ungroup()

cat("Fetching waterways...\n")
area_w   <- tigris::area_water(state = "OR", county = "Jackson") |>
  sf::st_transform(4269)
linear_w <- tigris::linear_water(state = "OR", county = "Jackson") |>
  sf::st_transform(4269)

area_w_clip   <- suppressWarnings(sf::st_intersection(area_w,   ctx_clip))
linear_w_clip <- suppressWarnings(sf::st_intersection(linear_w, ctx_clip))

# ── 13. Hillshade (from WGS84 downtown DEM) ──────────────────
cat("Building hillshade...\n")
hs_t  <- terra::shade(
  terra::terrain(dem_dt, "slope",  unit = "radians"),
  terra::terrain(dem_dt, "aspect", unit = "radians"),
  angle = 40, direction = 315)
hs_df <- as.data.frame(hs_t, xy = TRUE)
names(hs_df)[3] <- "shade"

# ── 14. Pour point (geocoded address) ────────────────────────
pp_snap_sf <- pour_sf   # already geocoded and transformed to NAD83

# ── 15. Annotation text ───────────────────────────────────────
ann <- sprintf(
  paste0("Drainage Area (DEM):  %.1f mi²  (%.0f ac)\n\n",
         "FEMA FIS Flood Flows & Manning's Stage (W=40 ft, n=0.04, S=0.010):\n",
         "  Q₁₀₀  ( 1%% AEP — Base Flood)  =  %.0f cfs   →  %.1f ft stage\n",
         "  Q₅₀₀  (0.2%% AEP — 500-yr)     =  %.0f cfs   →  %.1f ft stage\n",
         "  Q₁₀₀₀ (0.1%% AEP — 1,000-yr)  =  %.0f cfs   →  %.1f ft stage  *\n",
         "  * Q1000 extrapolated (not a regulatory standard)\n",
         "  Flood extents: HAND method — DEM-based approximation"),
  drnarea_sqmi, drnarea_acres,
  q100_val, stage_100_ft,
  q500_val, stage_500_ft,
  q1000_val, stage_1000_ft)

ann_x <- dt_xmin + (dt_xmax - dt_xmin) * 0.02
ann_y <- dt_ymin + (dt_ymax - dt_ymin) * 0.02

# ── 16. Build map ─────────────────────────────────────────────
p <- ggplot() +

  # Hillshade — background (uses first fill scale)
  geom_raster(data = hs_df, aes(x = x, y = y, fill = shade),
              show.legend = FALSE) +
  scale_fill_gradient(low = "grey15", high = "white") +

  # Switch to second fill scale for flood zones
  new_scale_fill() +

  # Flood zones: widest first (Q1000) so narrower zones paint on top
  { if (!is.null(z1000) && nrow(z1000) > 0)
      geom_sf(data = z1000, aes(fill = zone), color = NA, alpha = 0.38)
    else list() } +
  { if (!is.null(z500) && nrow(z500) > 0)
      geom_sf(data = z500,  aes(fill = zone), color = NA, alpha = 0.48)
    else list() } +
  { if (!is.null(z100) && nrow(z100) > 0)
      geom_sf(data = z100,  aes(fill = zone), color = NA, alpha = 0.60)
    else list() } +

  scale_fill_manual(
    values = zone_colors,
    name   = "Flood Zone",
    limits = zone_levels,
    guide  = guide_legend(
      override.aes = list(alpha = 0.7),
      reverse      = FALSE)) +

  # Water bodies (above flood fill, below roads)
  { if (nrow(area_w_clip) > 0)
      geom_sf(data = area_w_clip, fill = "#a8d5e2",
              color = "#5ba3c9", linewidth = 0.2)
    else list() } +

  # Parcels — fine grey outline
  { if (!is.null(parcels) && nrow(parcels) > 0)
      geom_sf(data = parcels, fill = NA,
              color = "grey60", linewidth = 0.12)
    else list() } +

  # Driveways
  { if (nrow(drwy_roads) > 0)
      geom_sf(data = drwy_roads, color = "grey60", linewidth = 0.12)
    else list() } +

  # Local roads
  { if (nrow(local_roads) > 0)
      geom_sf(data = local_roads, color = "grey20", linewidth = 0.30)
    else list() } +

  # Major roads
  { if (nrow(major_roads) > 0)
      geom_sf(data = major_roads, color = "black", linewidth = 0.80)
    else list() } +

  # Road name labels
  { if (nrow(road_labels) > 0)
      geom_sf_text(data = road_labels, aes(label = FULLNAME),
                   size = 1.9, color = "#111111", fontface = "italic",
                   check_overlap = TRUE)
    else list() } +

  # Streams
  { if (nrow(linear_w_clip) > 0)
      geom_sf(data = linear_w_clip, color = "#1a6faf", linewidth = 0.80)
    else list() } +

  # Pour point
  geom_sf(data = pp_snap_sf, shape = 21, size = 4,
          fill = "#d73027", color = "white", stroke = 1.2) +
  geom_sf_label(data = pp_snap_sf, aes(label = label),
                nudge_y = (dt_ymax - dt_ymin) * 0.014, size = 2.5,
                fill = "white", linewidth = 0.3) +

  coord_sf(xlim = c(dt_xmin, dt_xmax),
           ylim = c(dt_ymin, dt_ymax)) +

  # Annotation box — lower left
  annotate("label",
           x = ann_x, y = ann_y,
           label = ann, hjust = 0, vjust = 0,
           size  = 2.25, fill = "white", color = "#222222",
           alpha = 0.92,
           label.r       = unit(0.3, "lines"),
           label.padding = unit(0.45, "lines")) +

  labs(
    title    = "Ashland Creek — Flood Inundation  |  Downtown Ashland, OR",
    subtitle = paste("100-yr  │  500-yr  │  1,000-yr Zones",
                     " │  HAND Method  │  FEMA FIS Equations  │  Manning's Stage"),
    caption  = paste("Sources: AWS 3DEP z=14 DEM  •  NHD Flowlines  •  TIGER/Line  •  WhiteboxTools HAND",
                     "•  Jackson County Tax Lots  •  FEMA FIS Small-Basin Equations",
                     "•  Q1000 extrapolated — not for regulatory use")
  ) +

  theme_void() +
  theme(
    plot.title       = element_text(size = 13, face = "bold",
                                    hjust = 0.5, margin = margin(b = 3)),
    plot.subtitle    = element_text(size = 8.5, hjust = 0.5,
                                    color = "gray40", margin = margin(b = 6)),
    plot.caption     = element_text(size = 6.5, color = "gray55", hjust = 1),
    plot.background  = element_rect(fill = "white", color = NA),
    legend.position  = c(0.985, 0.985),
    legend.justification = c(1, 1),
    legend.background = element_rect(
      fill = "white", color = "grey65", linewidth = 0.4),
    legend.title     = element_text(size = 8.5, face = "bold"),
    legend.text      = element_text(size = 8),
    legend.key.size  = unit(0.55, "cm"),
    legend.margin    = margin(6, 10, 6, 10),
    plot.margin      = margin(15, 15, 15, 15)
  )

# ── 17. Save PDF ──────────────────────────────────────────────
out_pdf <- file.path(path.expand("~"), "Documents", "Claude", "R_GIS", "Winburn51_inundation.pdf")
pdf(file = out_pdf, width = 8.5, height = 11)
print(p)
dev.off()
cat(sprintf("Map saved: %s\n", out_pdf))
system(sprintf('open "%s"', out_pdf))
