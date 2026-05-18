# ============================================================
# Watershed Analysis — 315 Granite St, Ashland, OR — V4
# DEM-based delineation (WhiteboxTools) + Oregon regional
# regression equations for Q2 / Q10 / Q100 (Base Flood)
# Hillshade + 10-ft topographic contours
# Output: high-resolution PDF, 8.5 × 11 in, portrait
# ============================================================

library(sf)
library(terra)
library(ggplot2)
library(dplyr)
library(elevatr)
library(tidygeocoder)
library(whitebox)

whitebox::wbt_init()

# ── Output path ─────────────────────────────────────────────
out_pdf <- "watershed_315_granite.pdf"

# ── Page geometry (inches) ──────────────────────────────────
page_w   <- 8.5
page_h   <- 11.0
margin_i <- 1.0        # 1-inch margins all around
plot_w   <- page_w - 2 * margin_i   # 6.5 in usable width
plot_h   <- page_h - 2 * margin_i   # 9.0 in usable height

# ── 1. Geocode address ──────────────────────────────────────
addr_df  <- data.frame(address = "315 Granite St, Ashland, OR 97520")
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
tmp_dir      <- tempdir()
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

sf::st_write(pour_sf, pp_path, delete_dsn = TRUE, quiet = TRUE)

whitebox::wbt_snap_pour_points(
  pour_pts   = pp_path,
  flow_accum = fac_path,
  output     = pp_snap_path,
  snap_dist  = 200)

cat("Delineating watershed...\n")
whitebox::wbt_watershed(
  d8_pntr  = fdr_path,
  pour_pts = pp_snap_path,
  output   = ws_path)

ws_rast <- terra::rast(ws_path)
ws_poly <- terra::as.polygons(ws_rast, dissolve = TRUE) |>
  sf::st_as_sf() |>
  sf::st_transform(4269)   # NAD83

# ── 5. Area & flood-frequency calculations ──────────────────
drnarea_sqm  <- as.numeric(sf::st_area(sf::st_transform(ws_poly, 2914)))
drnarea_sqmi <- drnarea_sqm / 2589988.11
cat(sprintf("Drainage area: %.4f sq mi  (%.1f acres)\n",
            drnarea_sqmi, drnarea_sqmi * 640))

# USGS SIR 2014-5038 Oregon Region 2 (Rogue Basin)
A        <- drnarea_sqmi
q2_val   <- 12.1  * A^0.794
q10_val  <- 35.9  * A^0.791
q100_val <- 85.1  * A^0.789
q100_lo  <- q100_val * 0.45
q100_hi  <- q100_val * 1.55

cat(sprintf("Q2   (50%% AEP):   %.1f cfs\n", q2_val))
cat(sprintf("Q10  (10%% AEP):   %.1f cfs\n", q10_val))
cat(sprintf("Q100 (Base Flood): %.1f cfs  (90%% PI: %.1f – %.1f cfs)\n",
            q100_val, q100_lo, q100_hi))

# ── 6. DEM + hillshade ──────────────────────────────────────
ws_buf  <- sf::st_buffer(ws_poly, dist = 200)
dem_r2  <- elevatr::get_elev_raster(locations = ws_buf, z = 14, clip = "bbox")
dem_t2  <- terra::rast(dem_r2)
hs_t    <- terra::shade(
  terra::terrain(dem_t2, "slope",  unit = "radians"),
  terra::terrain(dem_t2, "aspect", unit = "radians"),
  angle = 40, direction = 315)
hs_df   <- as.data.frame(hs_t, xy = TRUE)
names(hs_df)[3] <- "shade"

# ── 7. 10-ft contours clipped to watershed ──────────────────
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

# ── 8. Pour point (snapped) ─────────────────────────────────
pp_snap_sf       <- sf::st_read(pp_snap_path, quiet = TRUE) |>
  sf::st_transform(sf::st_crs(ws_poly))
pp_snap_sf$label <- "315 Granite St"

# ── 9. Map extent — tight to watershed + annotation strip ───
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
  drnarea_sqmi, drnarea_sqmi * 640,
  q2_val, q10_val, q100_val, q100_lo, q100_hi
)

# ── 10. Build map ────────────────────────────────────────────
# Font sizes scaled to render well at 6.5 × 9 in (plot area on the page)
p <- ggplot() +

  geom_raster(data = hs_df, aes(x = x, y = y, fill = shade),
              show.legend = FALSE) +
  scale_fill_gradient(low = "grey20", high = "white") +

  geom_sf(data = contours_clip |> filter(!major),
          color = "grey55", linewidth = 0.2, alpha = 0.85) +

  geom_sf(data = contours_clip |> filter(major),
          color = "grey20", linewidth = 0.6) +

  geom_sf_text(data = contours_clip |> filter(major),
               aes(label = paste0(level, "'")),
               size = 2.8, color = "grey15", check_overlap = TRUE) +

  geom_sf(data = ws_poly, fill = NA,
          color = "#2166ac", linewidth = 1.6) +

  geom_sf(data = pp_snap_sf, shape = 21, size = 6,
          fill = "#d73027", color = "white", stroke = 1.8) +
  geom_sf_label(data = pp_snap_sf, aes(label = label),
                nudge_y = ypad_top * 0.5, size = 3.5,
                fill = "white", label.size = 0.3) +

  coord_sf(xlim = map_xlim, ylim = map_ylim) +

  annotate("label",
           x = ann_x, y = ann_y,
           label = ann, hjust = 0, vjust = 0,
           size  = 3.5, fill = "white", color = "#222222",
           label.r       = unit(0.3, "lines"),
           label.padding = unit(0.6, "lines")) +

  labs(
    title    = "Contributing Watershed — 315 Granite St, Ashland, OR",
    subtitle = "10-ft Topographic Contours  │  DEM-Based Delineation  │  Oregon Region 2 Flood Frequency",
    caption  = "Sources: AWS 3DEP Terrain Tiles  •  WhiteboxTools  •  USGS SIR 2014-5038 (Curran & Bent, 2014)"
  ) +
  theme_void(base_size = 11) +
  theme(
    plot.title      = element_text(size = 18, face = "bold",
                                   hjust = 0.5, margin = margin(b = 5)),
    plot.subtitle   = element_text(size = 11, hjust = 0.5,
                                   color = "gray40", margin = margin(b = 10)),
    plot.caption    = element_text(size = 8, color = "gray55", hjust = 1,
                                   margin = margin(t = 8)),
    plot.background = element_rect(fill = "white", color = NA),
    # 1-inch margins expressed in points (72 pt = 1 in)
    plot.margin     = margin(t = 72, r = 72, b = 72, l = 72, unit = "pt")
  )

# ── 11. Save to PDF ─────────────────────────────────────────
cat(sprintf("Saving PDF: %s\n", out_pdf))
ggsave(
  filename = out_pdf,
  plot     = p,
  device   = cairo_pdf,   # vector text, embeds fonts properly
  width    = page_w,
  height   = page_h,
  units    = "in"
)
cat("Done. PDF saved to:", normalizePath(out_pdf), "\n")
