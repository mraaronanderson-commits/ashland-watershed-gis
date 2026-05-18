# ============================================================
# HUC12 Watershed Map — 171003080106
# Rogue River Basin, Southern Oregon
#
# Data layers:
#   • HUC12 boundary (USGS WBD / National Map)
#   • HUC10 + HUC8 parent boundaries (context)
#   • Hillshade (AWS 3DEP)
#   • 40-ft / 200-ft topographic contours
#   • Roads — primary, local, driveways (TIGER/Line)
#   • Waterways — streams & water bodies (TIGER/Line)
#   • NHD flowlines (USGS National Hydrography Dataset)
#   • USGS stream gages (NWIS)
#   • Annotation: HUC name, area, HUC codes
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
huc10_code <- substr(huc12_code, 1, 10)   # "1710030801"
huc8_code  <- substr(huc12_code, 1, 8)    # "17100308"

# ── 1. Fetch HUC12 boundary (USGS National Map WBD) ─────────
cat("Fetching HUC12 boundary...\n")
wbd_base <- "https://hydro.nationalmap.gov/arcgis/rest/services/wbd/MapServer"

huc12 <- sf::st_read(
  paste0(wbd_base, "/5/query",
         "?where=huc12%3D%27", huc12_code, "%27",
         "&outFields=*&f=geojson"),
  quiet = TRUE) |> sf::st_transform(4269)

huc_name   <- huc12$name[1]
huc_area_k <- as.numeric(sf::st_area(sf::st_transform(huc12, 32610))) / 1e6  # sq km
huc_area_m <- huc_area_k / 2.58999                                           # sq mi
huc_area_a <- huc_area_m * 640                                                # acres
cat(sprintf("HUC12: %s (%s)\n", huc_name, huc12_code))
cat(sprintf("Area: %.2f mi²  (%.0f acres)\n", huc_area_m, huc_area_a))

# ── 2. Fetch parent HUC10 and HUC8 (context outlines) ───────
cat("Fetching parent HUC boundaries...\n")
huc10 <- tryCatch(
  sf::st_read(paste0(wbd_base, "/4/query",
                     "?where=huc10%3D%27", huc10_code, "%27",
                     "&outFields=huc10,name&f=geojson"),
              quiet = TRUE) |> sf::st_transform(4269),
  error = function(e) { message("HUC10 unavailable"); NULL })

huc8 <- tryCatch(
  sf::st_read(paste0(wbd_base, "/3/query",
                     "?where=huc8%3D%27", huc8_code, "%27",
                     "&outFields=huc8,name&f=geojson"),
              quiet = TRUE) |> sf::st_transform(4269),
  error = function(e) { message("HUC8 unavailable"); NULL })

# ── 3. Context buffer for data downloads ────────────────────
ctx_buf  <- sf::st_buffer(huc12, dist = 500)
ctx_4326 <- sf::st_transform(ctx_buf, 4326)
bb       <- sf::st_bbox(ctx_4326)

# ── 4. Roads (TIGER/Line) ────────────────────────────────────
# Determine which Oregon counties intersect the HUC12
cat("Fetching roads...\n")
or_counties <- tigris::counties(state = "OR", cb = TRUE) |>
  sf::st_transform(4269)
huc_counties <- or_counties[sf::st_intersects(or_counties, huc12,
                                               sparse = FALSE)[,1], ]
county_names <- huc_counties$NAME
cat(sprintf("  Counties: %s\n", paste(county_names, collapse = ", ")))

roads_list <- lapply(county_names, function(co) {
  tigris::roads(state = "OR", county = co) |>
    sf::st_transform(4269)
})
roads_all  <- do.call(rbind, roads_list)
roads_clip <- sf::st_intersection(roads_all, ctx_buf)

major_roads <- roads_clip |> filter(MTFCC %in% c("S1100", "S1200"))
local_roads <- roads_clip |> filter(MTFCC %in% c("S1400", "S1500",
                                                   "S1630", "S1640"))
drwy_roads  <- roads_clip |> filter(MTFCC %in% c("S1740", "S1780"))

# ── 5. Waterways (TIGER/Line) ────────────────────────────────
cat("Fetching TIGER waterways...\n")
aw_list <- lapply(county_names, function(co) {
  tigris::area_water(state = "OR", county = co) |> sf::st_transform(4269)
})
lw_list <- lapply(county_names, function(co) {
  tigris::linear_water(state = "OR", county = co) |> sf::st_transform(4269)
})
area_w_clip   <- sf::st_intersection(do.call(rbind, aw_list), ctx_buf)
linear_w_clip <- sf::st_intersection(do.call(rbind, lw_list), ctx_buf)

# ── 6. NHD Flowlines (USGS National Hydrography Dataset) ────
# NHD MapServer layer 6 = NHDFlowline
cat("Fetching NHD flowlines...\n")
geom_filter <- URLencode(
  paste(bb["xmin"], bb["ymin"], bb["xmax"], bb["ymax"], sep = ","),
  reserved = TRUE)

nhd_url <- paste0(
  "https://hydro.nationalmap.gov/arcgis/rest/services/nhd/MapServer/6/query",
  "?where=1%3D1",
  "&geometry=", geom_filter,
  "&geometryType=esriGeometryEnvelope",
  "&spatialRel=esriSpatialRelIntersects",
  "&inSR=4326&outSR=4326",
  "&outFields=GNIS_NAME,FTYPE,FCODE,STREAMORDE",
  "&f=geojson")

nhd_lines <- tryCatch({
  n <- sf::st_read(nhd_url, quiet = TRUE) |>
    sf::st_transform(4269) |>
    sf::st_intersection(ctx_buf)
  cat(sprintf("  %d NHD flowlines retrieved\n", nrow(n)))
  n
}, error = function(e) {
  message("NHD flowlines unavailable, using TIGER streams only")
  NULL
})

# Classify NHD by Strahler order if available
if (!is.null(nhd_lines) && "STREAMORDE" %in% names(nhd_lines)) {
  nhd_major <- nhd_lines |> filter(!is.na(STREAMORDE) & STREAMORDE >= 3)
  nhd_minor <- nhd_lines |> filter(is.na(STREAMORDE) | STREAMORDE < 3)
} else {
  nhd_major <- nhd_lines
  nhd_minor <- NULL
}

# ── 7. USGS Stream Gages (NWIS) within HUC12 ────────────────
cat("Fetching USGS stream gages...\n")
gages <- tryCatch({
  gage_url <- paste0(
    "https://waterservices.usgs.gov/nwis/site/",
    "?format=rdb",
    "&huc=", huc12_code,
    "&siteType=ST",
    "&hasDataTypeCd=dv",
    "&siteStatus=all")
  resp <- httr::GET(gage_url, httr::timeout(20))
  txt  <- httr::content(resp, as = "text", encoding = "UTF-8")
  # Parse RDB format — skip comment lines starting with #
  lines <- strsplit(txt, "\n")[[1]]
  data_lines <- lines[!grepl("^#", lines)]
  if (length(data_lines) < 3) stop("No gages found")
  con  <- textConnection(paste(data_lines, collapse = "\n"))
  tbl  <- read.delim(con, skip = 1, stringsAsFactors = FALSE)
  close(con)
  tbl  <- tbl[!grepl("^5", tbl[[1]]), ]   # drop format row
  tbl  <- tbl[!is.na(as.numeric(tbl$dec_long_va)) &
               tbl$dec_long_va != "", ]
  if (nrow(tbl) == 0) stop("No valid gage rows")
  g <- sf::st_as_sf(tbl,
                    coords = c("dec_long_va", "dec_lat_va"),
                    crs = 4326, remove = FALSE) |>
    sf::st_transform(4269)
  g$label <- paste0(g$station_nm, "\n(", g$site_no, ")")
  cat(sprintf("  %d gage(s) found in HUC12\n", nrow(g)))
  g
}, error = function(e) {
  message("  No USGS gages found in HUC12: ", e$message)
  NULL
})

# ── 8. DEM + hillshade ──────────────────────────────────────
cat("Downloading DEM (z = 13)...\n")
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
ann_band <- y_range * 0.40

map_xlim <- c(huc_bbox["xmin"] - xpad,     huc_bbox["xmax"] + xpad)
map_ylim <- c(huc_bbox["ymin"] - ann_band, huc_bbox["ymax"] + ypad_top)

ann_x <- map_xlim[1] + (map_xlim[2] - map_xlim[1]) * 0.03
ann_y <- huc_bbox["ymin"] - ann_band * 0.94

ann <- sprintf(
  paste0("HUC12: %s\n  %s\n\n",
         "Area:  %.2f mi²  |  %.0f acres\n\n",
         "Parent Units\n",
         "  HUC10: %s\n",
         "  HUC8:  %s"),
  huc12_code, huc_name,
  huc_area_m, huc_area_a,
  huc10_code, huc8_code
)

# ── 11. Build map ─────────────────────────────────────────────
# Layer order (bottom → top):
#   hillshade → HUC8 → HUC10 → contours → water bodies →
#   driveways → local roads → major roads → NHD streams →
#   TIGER streams → HUC12 boundary → gages → annotation

p <- ggplot() +

  # Hillshade
  geom_raster(data = hs_df, aes(x = x, y = y, fill = shade),
              show.legend = FALSE) +
  scale_fill_gradient(low = "grey20", high = "white") +

  # HUC8 boundary — broad context, light dashed
  { if (!is.null(huc8))
      geom_sf(data = huc8, fill = NA,
              color = "#b35900", linewidth = 0.6, linetype = "dashed")
    else list() } +

  # HUC10 boundary — intermediate context
  { if (!is.null(huc10))
      geom_sf(data = huc10, fill = NA,
              color = "#cc7a00", linewidth = 0.5, linetype = "dotdash")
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

  # Water bodies (TIGER area water)
  { if (nrow(area_w_clip) > 0)
      geom_sf(data = area_w_clip, fill = "#a8d5e2", color = "#5b9eb5",
              linewidth = 0.2)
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

  # NHD minor streams (order < 3) — thin blue
  { if (!is.null(nhd_minor) && nrow(nhd_minor) > 0)
      geom_sf(data = nhd_minor, color = "#5b9eb5", linewidth = 0.25)
    else list() } +

  # NHD major streams (order >= 3) — thicker blue
  { if (!is.null(nhd_major) && nrow(nhd_major) > 0)
      geom_sf(data = nhd_major, color = "#2b7bb9", linewidth = 0.65)
    else list() } +

  # TIGER linear streams (fallback / supplement to NHD)
  { if (is.null(nhd_lines) && nrow(linear_w_clip) > 0)
      geom_sf(data = linear_w_clip, color = "#2b7bb9", linewidth = 0.50)
    else list() } +

  # HUC12 boundary — bold blue, drawn above all other layers
  geom_sf(data = huc12, fill = NA,
          color = "#2166ac", linewidth = 1.8) +

  # USGS stream gages — triangles with station labels
  { if (!is.null(gages) && nrow(gages) > 0)
      list(
        geom_sf(data = gages, shape = 24, size = 4,
                fill = "#33a02c", color = "white", stroke = 1.2),
        geom_sf_label(data = gages, aes(label = station_nm),
                      size = 1.8, color = "#1a6b12", fill = "white",
                      linewidth = 0.2, nudge_y = ypad_top * 0.4,
                      check_overlap = TRUE)
      )
    else list() } +

  coord_sf(xlim = map_xlim, ylim = map_ylim) +

  # Annotation box
  annotate("label",
           x = ann_x, y = ann_y,
           label = ann, hjust = 0, vjust = 0,
           size  = 2.8, fill = "white", color = "#222222",
           label.r       = unit(0.3, "lines"),
           label.padding = unit(0.5, "lines")) +

  labs(
    title    = sprintf("HUC12 Watershed — %s", huc12_code),
    subtitle = sprintf("%s  │  Rogue River Basin, Oregon", huc_name),
    caption  = paste("Sources: USGS WBD (National Map)  •  NHD Flowlines  •  USGS NWIS Gages",
                     "•  AWS 3DEP Terrain Tiles  •  TIGER/Line Roads & Waterways")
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

print(p)
