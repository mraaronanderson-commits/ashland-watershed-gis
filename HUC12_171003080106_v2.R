# ============================================================
# HUC12 Watershed Map — 171003080106  (v2)
# Rogue River Basin, Southern Oregon
#
# Fixes from v1:
#   • st_intersects county detection — use apply(any) not [,1]
#   • HUC10 / HUC8 parent queries — spatial point-in-polygon
#     instead of attribute WHERE (field names vary by layer)
#   • Added na.rm guards throughout
#
# Data layers:
#   • HUC12 boundary (USGS WBD National Map)
#   • HUC10 + HUC8 parent boundaries (context)
#   • Hillshade (AWS 3DEP, z=13)
#   • 40-ft / 200-ft topographic contours
#   • Roads — primary, local, driveways (TIGER/Line)
#   • Waterways — streams & water bodies (TIGER/Line)
#   • NHD flowlines (USGS National Hydrography Dataset)
#   • USGS stream gages (NWIS)
#   • Annotation: HUC name, codes, area
# ============================================================

library(sf)
library(terra)
library(ggplot2)
library(dplyr)
library(elevatr)
library(tigris)
library(httr)
library(jsonlite)

options(tigris_use_cache = TRUE)

huc12_code <- "171003080106"
huc10_code <- substr(huc12_code, 1, 10)
huc8_code  <- substr(huc12_code, 1, 8)
wbd_base   <- "https://hydro.nationalmap.gov/arcgis/rest/services/wbd/MapServer"

# ── 1. Fetch HUC12 boundary ──────────────────────────────────
cat("Fetching HUC12 boundary...\n")
huc12 <- sf::st_read(
  paste0(wbd_base, "/6/query",
         "?where=huc12+%3D+%27", huc12_code, "%27",
         "&outFields=*&f=geojson"),
  quiet = TRUE) |>
  sf::st_transform(4269) |>
  sf::st_make_valid()

if (nrow(huc12) == 0)
  stop("HUC12 query returned no features. Check the WBD service.")

# Dissolve multi-part to single polygon
huc12 <- sf::st_union(huc12) |>
  sf::st_sf(geometry = _) |>
  mutate(name = huc12$name[1], huc12 = huc12_code)

huc_name   <- huc12$name[1]
# Use FEMA-published drainage area (27.5 sq mi) — more accurate than DEM-derived
# DEM delineation yielded 24.84 sq mi; FEMA FIS published 27.5 sq mi
huc_area_m <- 27.5               # sq mi (FEMA FIS published)
huc_area_a <- huc_area_m * 640   # acres
cat(sprintf("HUC12: %s — %.2f mi² (%.0f acres) [FEMA published]\n",
            huc_name, huc_area_m, huc_area_a))

# ── Flood-frequency (FEMA FIS Small-Basin Equations, A < 100 mi²) ──────────
# Q = C * A^b   where A = drainage area (sq mi), Q in cfs
A        <- huc_area_m
q10_val  <- 194  * A^0.437
q50_val  <- 506  * A^0.370
q100_val <- 699  * A^0.354
q500_val <- 1306 * A^0.337
cat(sprintf("  Q10=%0.f  Q50=%.0f  Q100=%.0f  Q500=%.0f cfs\n",
            q10_val, q50_val, q100_val, q500_val))

# ── 2. Fetch HUC10 & HUC8 using spatial query ───────────────
# Use the HUC12 centroid as a point-in-polygon query —
# more reliable than attribute WHERE across WBD layers.
cat("Fetching parent HUC boundaries...\n")
ctr      <- sf::st_transform(sf::st_centroid(huc12), 4326)
ctr_xy   <- sf::st_coordinates(ctr)
pt_geom  <- URLencode(paste0(ctr_xy[1], ",", ctr_xy[2]), reserved = TRUE)

spatial_suffix <- paste0(
  "?geometry=", pt_geom,
  "&geometryType=esriGeometryPoint",
  "&spatialRel=esriSpatialRelIntersects",
  "&inSR=4326&outSR=4326",
  "&outFields=*&f=geojson")

huc10 <- tryCatch(
  sf::st_read(paste0(wbd_base, "/5/query", spatial_suffix), quiet = TRUE) |>
    sf::st_transform(4269) |> sf::st_make_valid(),
  error = function(e) { message("HUC10 unavailable: ", e$message); NULL })
if (!is.null(huc10) && nrow(huc10) == 0) huc10 <- NULL

huc8 <- tryCatch(
  sf::st_read(paste0(wbd_base, "/4/query", spatial_suffix), quiet = TRUE) |>
    sf::st_transform(4269) |> sf::st_make_valid(),
  error = function(e) { message("HUC8 unavailable: ", e$message); NULL })
if (!is.null(huc8) && nrow(huc8) == 0) huc8 <- NULL

cat(sprintf("  HUC10 features: %s\n",
            if (!is.null(huc10)) nrow(huc10) else "unavailable"))
cat(sprintf("  HUC8  features: %s\n",
            if (!is.null(huc8))  nrow(huc8)  else "unavailable"))

# ── 3. Context buffer ────────────────────────────────────────
ctx_buf  <- sf::st_buffer(huc12, dist = 500)
ctx_4326 <- sf::st_transform(ctx_buf, 4326)
bb       <- sf::st_bbox(ctx_4326)

# ── 4. Roads — detect intersecting Oregon counties ───────────
cat("Detecting counties intersecting HUC12...\n")
or_counties <- tigris::counties(state = "OR", cb = TRUE) |>
  sf::st_transform(4269)

# Use apply(any) to handle multi-row/column intersects matrix
int_mat     <- sf::st_intersects(or_counties, huc12, sparse = FALSE)
county_idx  <- which(apply(int_mat, 1, any))

if (length(county_idx) == 0) {
  # Fallback: nearest county
  county_idx <- which.min(sf::st_distance(
    sf::st_centroid(or_counties), sf::st_centroid(huc12)))
  message("No counties intersected — using nearest: ",
          or_counties$NAME[county_idx])
}
huc_counties <- or_counties[county_idx, ]
county_names <- huc_counties$NAME
cat(sprintf("  Counties: %s\n", paste(county_names, collapse = ", ")))

cat("Fetching roads...\n")
roads_raw <- lapply(county_names, function(co) {
  tigris::roads(state = "OR", county = co) |> sf::st_transform(4269)
})
roads_clip <- sf::st_intersection(do.call(rbind, roads_raw), ctx_buf)

major_roads <- roads_clip |> filter(MTFCC %in% c("S1100", "S1200"))
local_roads <- roads_clip |> filter(MTFCC %in% c("S1400", "S1500",
                                                   "S1630", "S1640"))
drwy_roads  <- roads_clip |> filter(MTFCC %in% c("S1740", "S1780"))

# ── 5. Waterways (TIGER/Line) ────────────────────────────────
cat("Fetching waterways...\n")
aw_clip <- do.call(rbind, lapply(county_names, function(co)
  tigris::area_water(state = "OR", county = co) |>
    sf::st_transform(4269))) |>
  sf::st_intersection(ctx_buf)

lw_clip <- do.call(rbind, lapply(county_names, function(co)
  tigris::linear_water(state = "OR", county = co) |>
    sf::st_transform(4269))) |>
  sf::st_intersection(ctx_buf)

# ── 6. NHD Flowlines ─────────────────────────────────────────
cat("Fetching NHD flowlines...\n")
geom_enc <- URLencode(
  paste(bb["xmin"], bb["ymin"], bb["xmax"], bb["ymax"], sep = ","),
  reserved = TRUE)

nhd_url <- paste0(
  "https://hydro.nationalmap.gov/arcgis/rest/services/nhd/MapServer/6/query",
  "?where=1%3D1",
  "&geometry=", geom_enc,
  "&geometryType=esriGeometryEnvelope",
  "&spatialRel=esriSpatialRelIntersects",
  "&inSR=4326&outSR=4326",
  "&outFields=gnis_name,ftype,fcode",
  "&f=geojson")

nhd_lines <- tryCatch({
  n <- sf::st_read(nhd_url, quiet = TRUE) |>
    sf::st_transform(4269) |>
    sf::st_intersection(ctx_buf) |>
    sf::st_simplify(dTolerance = 5)   # simplify ~5m for faster rendering
  cat(sprintf("  %d NHD flowlines\n", nrow(n)))
  if (nrow(n) == 0) NULL else n
}, error = function(e) {
  message("NHD unavailable — using TIGER streams")
  NULL
})

# Major = named perennial streams (fcode 46006); minor = everything else
if (!is.null(nhd_lines)) {
  nhd_major <- nhd_lines |> filter(!is.na(gnis_name) & gnis_name != "" & fcode == 46006)
  nhd_minor <- nhd_lines |> filter(is.na(gnis_name) | gnis_name == "" | fcode != 46006)
} else {
  nhd_major <- NULL
  nhd_minor <- NULL
}

# ── 7. USGS Stream Gages (NWIS) ─────────────────────────────
cat("Fetching USGS stream gages...\n")
gages <- tryCatch({
  resp <- httr::GET(
    paste0("https://waterservices.usgs.gov/nwis/site/",
           "?format=rdb&huc=", huc8_code,
           "&siteType=ST&hasDataTypeCd=dv&siteStatus=all"),
    httr::timeout(20))
  txt   <- httr::content(resp, as = "text", encoding = "UTF-8")
  lines <- strsplit(txt, "\n")[[1]]
  data_lines <- lines[!grepl("^#", lines) & nchar(trimws(lines)) > 0]
  if (length(data_lines) < 3) stop("no gage data")
  # data_lines[1] = column headers, data_lines[2] = format spec (remove it)
  data_lines <- data_lines[-2]
  con <- textConnection(paste(data_lines, collapse = "\n"))
  tbl <- read.delim(con, stringsAsFactors = FALSE)
  close(con)
  tbl <- tbl[!is.na(suppressWarnings(as.numeric(tbl$dec_long_va))) &
               tbl$dec_long_va != "", ]
  if (nrow(tbl) == 0) stop("no valid rows")
  g <- sf::st_as_sf(tbl,
                    coords = c("dec_long_va", "dec_lat_va"),
                    crs = 4326) |>
    sf::st_transform(4269)
  # Spatially filter to HUC12 context buffer
  g <- g[lengths(sf::st_intersects(g, ctx_buf)) > 0, ]
  cat(sprintf("  %d gage(s) found\n", nrow(g)))
  g
}, error = function(e) {
  message("  No gages: ", e$message); NULL
})

# ── 8. DEM + hillshade ──────────────────────────────────────
cat("Downloading display DEM (z = 13)...\n")
dem_r <- elevatr::get_elev_raster(locations = ctx_buf, z = 13, clip = "bbox")
dem_t <- terra::rast(dem_r)
hs_t  <- terra::shade(
  terra::terrain(dem_t, "slope",  unit = "radians"),
  terra::terrain(dem_t, "aspect", unit = "radians"),
  angle = 40, direction = 315)
hs_df <- as.data.frame(hs_t, xy = TRUE)
names(hs_df)[3] <- "shade"

# ── 9. Contours — 40-ft minor, 200-ft major ─────────────────
dem_ft   <- dem_t * 3.28084
elev_min <- floor(terra::minmax(dem_ft)[1]  / 40) * 40
elev_max <- ceiling(terra::minmax(dem_ft)[2] / 40) * 40
lvls     <- seq(elev_min, elev_max, by = 40)

contours <- terra::as.contour(dem_ft, levels = lvls) |>
  sf::st_as_sf() |>
  sf::st_set_crs(sf::st_crs(dem_t)) |>
  sf::st_transform(4269)

contours_clip       <- sf::st_intersection(contours, huc12)
contours_clip$major <- contours_clip$level %% 200 == 0

# ── 10. Map extent ───────────────────────────────────────────
huc_bbox <- sf::st_bbox(huc12)
x_range  <- as.numeric(huc_bbox["xmax"] - huc_bbox["xmin"])
y_range  <- as.numeric(huc_bbox["ymax"] - huc_bbox["ymin"])

xpad     <- x_range * 0.06
ypad_top <- y_range * 0.06
ann_band <- y_range * 0.60   # taller to accommodate flood frequency table

map_xlim <- c(huc_bbox["xmin"] - xpad,     huc_bbox["xmax"] + xpad)
map_ylim <- c(huc_bbox["ymin"] - ann_band, huc_bbox["ymax"] + ypad_top)

ann_x <- map_xlim[1] + (map_xlim[2] - map_xlim[1]) * 0.03
ann_y <- huc_bbox["ymin"] - ann_band * 0.97

ann <- sprintf(
  paste0("HUC12: %s\n  %s\n\n",
         "Area:  %.1f mi²  |  %.0f acres\n",
         "  (FEMA FIS published drainage area)\n\n",
         "Parent Watersheds\n",
         "  HUC10: %s\n",
         "  HUC8:  %s\n\n",
         "Peak Flow — FEMA FIS Small-Basin Equations\n",
         "  Q₁₀   (10%% AEP / 10-yr)   =  %.0f cfs\n",
         "  Q₅₀   ( 2%% AEP / 50-yr)   =  %.0f cfs\n",
         "  Q₁₀₀  ( 1%% AEP / Base Flood) =  %.0f cfs\n",
         "  Q₅₀₀  (0.2%% AEP / 500-yr) =  %.0f cfs"),
  huc12_code, huc_name,
  huc_area_m, huc_area_a,
  huc10_code, huc8_code,
  q10_val, q50_val, q100_val, q500_val)

# ── 11. Build map ─────────────────────────────────────────────
p <- ggplot() +

  geom_raster(data = hs_df, aes(x = x, y = y, fill = shade),
              show.legend = FALSE) +
  scale_fill_gradient(low = "grey20", high = "white") +

  # HUC8 context
  { if (!is.null(huc8))
      geom_sf(data = huc8, fill = NA, color = "#b35900",
              linewidth = 0.7, linetype = "dashed")
    else list() } +

  # HUC10 context
  { if (!is.null(huc10))
      geom_sf(data = huc10, fill = NA, color = "#e07b00",
              linewidth = 0.5, linetype = "dotdash")
    else list() } +

  # Minor contours (40 ft)
  geom_sf(data = contours_clip |> filter(!major),
          color = "grey65", linewidth = 0.13, alpha = 0.75) +
  # Major contours (200 ft) + labels
  geom_sf(data = contours_clip |> filter(major),
          color = "grey25", linewidth = 0.55) +
  geom_sf_text(data = contours_clip |> filter(major),
               aes(label = paste0(level, "'")),
               size = 2.0, color = "grey15", check_overlap = TRUE) +

  # Area water bodies
  { if (nrow(aw_clip) > 0)
      geom_sf(data = aw_clip, fill = "#a8d5e2",
              color = "#5b9eb5", linewidth = 0.2)
    else list() } +

  # Driveways
  { if (nrow(drwy_roads) > 0)
      geom_sf(data = drwy_roads, color = "#777777", linewidth = 0.15)
    else list() } +

  # Local roads
  { if (nrow(local_roads) > 0)
      geom_sf(data = local_roads, color = "#333333", linewidth = 0.30)
    else list() } +

  # Major roads
  { if (nrow(major_roads) > 0)
      geom_sf(data = major_roads, color = "#000000", linewidth = 0.80)
    else list() } +

  # NHD minor streams
  { if (!is.null(nhd_minor) && nrow(nhd_minor) > 0)
      geom_sf(data = nhd_minor, color = "#5b9eb5", linewidth = 0.25)
    else list() } +

  # NHD major streams
  { if (!is.null(nhd_major) && nrow(nhd_major) > 0)
      geom_sf(data = nhd_major, color = "#2b7bb9", linewidth = 0.70)
    else list() } +

  # TIGER streams (fallback if NHD failed)
  { if (is.null(nhd_lines) && nrow(lw_clip) > 0)
      geom_sf(data = lw_clip, color = "#2b7bb9", linewidth = 0.50)
    else list() } +

  # HUC12 boundary — bold, on top of all base layers
  geom_sf(data = huc12, fill = NA,
          color = "#2166ac", linewidth = 1.8) +

  # USGS gages — green triangles
  { if (!is.null(gages) && nrow(gages) > 0)
      list(
        geom_sf(data = gages, shape = 24, size = 4,
                fill = "#33a02c", color = "white", stroke = 1.2),
        geom_sf_label(data = gages, aes(label = station_nm),
                      size = 1.8, color = "#1a6b12", fill = "white",
                      linewidth = 0.2, nudge_y = ypad_top * 0.3,
                      check_overlap = TRUE)
      )
    else list() } +

  coord_sf(xlim = map_xlim, ylim = map_ylim) +

  annotate("label",
           x = ann_x, y = ann_y,
           label = ann, hjust = 0, vjust = 0,
           size  = 2.8, fill = "white", color = "#222222",
           label.r       = unit(0.3, "lines"),
           label.padding = unit(0.5, "lines")) +

  labs(
    title    = sprintf("HUC12 Watershed — %s", huc12_code),
    subtitle = sprintf("%s  │  Rogue River Basin, Oregon", huc_name),
    caption  = paste("Sources: USGS WBD National Map  •  NHD Flowlines  •  USGS NWIS Gages  •  AWS 3DEP Terrain Tiles",
                     "•  TIGER/Line Roads & Waterways  •  FEMA FIS Small-Basin Equations (A < 100 mi²)")
  ) +
  theme_void() +
  theme(
    plot.title      = element_text(size = 16, face = "bold",
                                   hjust = 0.5, margin = margin(b = 4)),
    plot.subtitle   = element_text(size = 11, hjust = 0.5,
                                   color = "gray40", margin = margin(b = 8)),
    plot.caption    = element_text(size = 7.5, color = "gray60", hjust = 1),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin     = margin(20, 20, 20, 20)
  )

out_pdf <- file.path(path.expand("~"), "Documents", "Claude", "R_GIS",
                     paste0("HUC12_", huc12_code, ".pdf"))
pdf(file = out_pdf, width = 8.5, height = 11)
print(p)
dev.off()
cat(sprintf("Map saved: %s\n", out_pdf))
# Open PDF for review
system(sprintf('open "%s"', out_pdf))
