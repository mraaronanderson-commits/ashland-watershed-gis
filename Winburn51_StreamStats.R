# ============================================================
# Watershed Analysis — 51 Winburn Way, Ashland, OR
# USGS StreamStats API delineation + official peak-flow
# regression equations (matches FEMA published data)
# Hillshade + 40-ft / 200-ft contours + Roads + Waterways
# ============================================================

library(sf)
library(terra)
library(ggplot2)
library(dplyr)
library(httr)
library(jsonlite)
library(elevatr)
library(tidygeocoder)
library(tigris)

options(tigris_use_cache = TRUE)

# ── 1. Geocode address ──────────────────────────────────────
addr_df  <- data.frame(address = "51 Winburn Way, Ashland, OR 97520")
coords   <- tidygeocoder::geocode(addr_df, address = address, method = "osm")
pour_lon <- coords$long
pour_lat <- coords$lat
cat(sprintf("Pour point: %.6f lon, %.6f lat\n", pour_lon, pour_lat))

# ── 2. StreamStats: delineate watershed ─────────────────────
cat("Calling StreamStats delineation (may take 60–120 sec)...\n")
ss_resp <- httr::GET(
  url   = "https://streamstats.usgs.gov/streamstatsservices/watershed.geojson",
  query = list(
    rcode             = "OR",
    xlocation         = pour_lon,
    ylocation         = pour_lat,
    crs               = 4326,
    includeparameters = "true",
    includeflowtypes  = "false",
    includefeatures   = "true",
    simplify          = "true"
  ),
  httr::timeout(300)
)
httr::stop_for_status(ss_resp)
ss_json <- jsonlite::fromJSON(
  rawToChar(ss_resp$content), simplifyVector = FALSE)

workspace_id <- ss_json$workspaceID
cat("Workspace ID:", workspace_id, "\n")

# ── 3. Extract watershed polygon ─────────────────────────────
fc       <- ss_json$featurecollection
fc_names <- sapply(fc, `[[`, "name")
ws_idx   <- which(fc_names == "globalwatershed")
if (length(ws_idx) == 0)
  stop("StreamStats did not return a 'globalwatershed' feature. ",
       "Try adjusting the pour point slightly toward the stream channel.")

ws_feat  <- fc[[ws_idx]]$feature
watershed <- sf::st_read(
  jsonlite::toJSON(ws_feat, auto_unbox = TRUE), quiet = TRUE) |>
  sf::st_set_crs(4326) |>
  sf::st_transform(4269)   # NAD83

# ── 4. Extract basin parameters ──────────────────────────────
params      <- ss_json$parameters
param_codes <- sapply(params, `[[`, "code")

get_param <- function(code) {
  idx <- which(param_codes == code)
  if (length(idx) == 0) return(NA_real_)
  as.numeric(params[[idx]]$value)
}

drnarea_sqmi  <- get_param("DRNAREA")
drnarea_acres <- drnarea_sqmi * 640
cat(sprintf("Drainage area: %.3f sq mi  (%.0f acres)\n",
            drnarea_sqmi, drnarea_acres))

# ── 5. StreamStats: peak-flow statistics ────────────────────
cat("Computing StreamStats peak-flow statistics...\n")
flow_resp <- httr::GET(
  url   = "https://streamstats.usgs.gov/streamstatsservices/flowstatistics.json",
  query = list(
    rcode            = "OR",
    workspaceID      = workspace_id,
    includeflowtypes = "true"
  ),
  httr::timeout(300)
)
httr::stop_for_status(flow_resp)
flow_json <- jsonlite::fromJSON(
  rawToChar(flow_resp$content), simplifyVector = FALSE)

# Locate the Peak-Flow statistics group
peak_group <- Filter(
  function(g) grepl("Peak", g$statisticGroupName, ignore.case = TRUE),
  flow_json$flowStatisticsList)
if (length(peak_group) == 0)
  stop("No Peak-Flow group returned by StreamStats.")
peak_group <- peak_group[[1]]

regr  <- peak_group$regressionResults
codes <- sapply(regr, `[[`, "code")

get_q <- function(code) {
  idx <- which(codes == code)
  if (length(idx) == 0) return(list(value = NA, lower = NA, upper = NA))
  r <- regr[[idx]]
  list(
    value = as.numeric(r$value),
    lower = tryCatch(as.numeric(r$predictionInterval$lower), error = function(e) NA),
    upper = tryCatch(as.numeric(r$predictionInterval$upper), error = function(e) NA)
  )
}

q2   <- get_q("PK2")
q10  <- get_q("PK10")
q100 <- get_q("PK100")

cat(sprintf("Q2   (50%% AEP):   %.0f cfs\n",  q2$value))
cat(sprintf("Q10  (10%% AEP):   %.0f cfs\n",  q10$value))
cat(sprintf("Q100 (Base Flood): %.0f cfs  (90%% PI: %.0f – %.0f cfs)\n",
            q100$value, q100$lower, q100$upper))

# ── 6. Context buffer for roads & waterways (500 m) ─────────
ctx_buf <- sf::st_buffer(watershed, dist = 500)

# ── 7. Roads (TIGER/Line) ────────────────────────────────────
cat("Fetching Jackson County roads...\n")
roads_all  <- tigris::roads(state = "OR", county = "Jackson") |>
  sf::st_transform(sf::st_crs(watershed))
roads_clip <- sf::st_intersection(roads_all, ctx_buf)

major_roads <- roads_clip |> filter(MTFCC %in% c("S1100", "S1200"))
local_roads <- roads_clip |> filter(MTFCC %in% c("S1400", "S1500",
                                                   "S1630", "S1640"))
drwy_roads  <- roads_clip |> filter(MTFCC %in% c("S1740", "S1780"))

# ── 8. Waterways (TIGER/Line) ────────────────────────────────
cat("Fetching Jackson County waterways...\n")
area_w   <- tigris::area_water(state = "OR", county = "Jackson") |>
  sf::st_transform(sf::st_crs(watershed))
linear_w <- tigris::linear_water(state = "OR", county = "Jackson") |>
  sf::st_transform(sf::st_crs(watershed))

area_w_clip   <- sf::st_intersection(area_w,   ctx_buf)
linear_w_clip <- sf::st_intersection(linear_w, ctx_buf)

# ── 9. Display DEM + hillshade ───────────────────────────────
# Use a 500 m buffer around the StreamStats watershed polygon.
# z = 13 gives good hillshade detail without excessive tile count.
ws_buf <- sf::st_buffer(watershed, dist = 500)
cat("Downloading display DEM (z = 13)...\n")
dem_r  <- elevatr::get_elev_raster(locations = ws_buf, z = 13, clip = "bbox")
dem_t  <- terra::rast(dem_r)
hs_t   <- terra::shade(
  terra::terrain(dem_t, "slope",  unit = "radians"),
  terra::terrain(dem_t, "aspect", unit = "radians"),
  angle = 40, direction = 315)
hs_df  <- as.data.frame(hs_t, xy = TRUE)
names(hs_df)[3] <- "shade"

# ── 10. Contours — 40-ft minor, 200-ft major ────────────────
dem_ft   <- dem_t * 3.28084
elev_min <- floor(terra::minmax(dem_ft)[1]  / 40) * 40
elev_max <- ceiling(terra::minmax(dem_ft)[2] / 40) * 40
lvls     <- seq(elev_min, elev_max, by = 40)

contours <- terra::as.contour(dem_ft, levels = lvls) |>
  sf::st_as_sf() |>
  sf::st_set_crs(sf::st_crs(dem_t)) |>
  sf::st_transform(sf::st_crs(watershed))

contours_clip       <- sf::st_intersection(contours, watershed)
contours_clip$major <- contours_clip$level %% 200 == 0

# ── 11. Pour point ───────────────────────────────────────────
pour_sf <- sf::st_sf(
  label    = "51 Winburn Way",
  geometry = sf::st_sfc(sf::st_point(c(pour_lon, pour_lat)), crs = 4326)
) |> sf::st_transform(sf::st_crs(watershed))

# ── 12. Map extent — tight to watershed + annotation strip ───
ws_bbox  <- sf::st_bbox(watershed)
x_range  <- as.numeric(ws_bbox["xmax"] - ws_bbox["xmin"])
y_range  <- as.numeric(ws_bbox["ymax"] - ws_bbox["ymin"])

xpad     <- x_range * 0.04
ypad_top <- y_range * 0.04
ann_band <- y_range * 0.38

map_xlim <- c(ws_bbox["xmin"] - xpad,     ws_bbox["xmax"] + xpad)
map_ylim <- c(ws_bbox["ymin"] - ann_band, ws_bbox["ymax"] + ypad_top)

ann_x <- map_xlim[1] + (map_xlim[2] - map_xlim[1]) * 0.03
ann_y <- ws_bbox["ymin"] - ann_band * 0.94

ann <- sprintf(
  paste0("Watershed Area\n  %.2f mi²  |  %.0f acres\n\n",
         "Peak Flow — USGS StreamStats (OR)\n",
         "  Q₂    (50%% AEP)  =  %.0f cfs\n",
         "  Q₁₀   (10%% AEP)  =  %.0f cfs\n",
         "  Q₁₀₀  (Base Flood) =  %.0f cfs\n",
         "  90%% Pred. Interval:  %.0f – %.0f cfs"),
  drnarea_sqmi, drnarea_acres,
  q2$value, q10$value, q100$value, q100$lower, q100$upper
)

# ── 13. Build map ─────────────────────────────────────────────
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

  # Water bodies (polygons)
  { if (nrow(area_w_clip) > 0)
      geom_sf(data = area_w_clip, fill = "#a8d5e2", color = NA)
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

  # Streams (above roads)
  { if (nrow(linear_w_clip) > 0)
      geom_sf(data = linear_w_clip, color = "#2b7bb9", linewidth = 0.55)
    else list() } +

  # Watershed boundary
  geom_sf(data = watershed, fill = NA,
          color = "#2166ac", linewidth = 1.5) +

  # Pour point
  geom_sf(data = pour_sf, shape = 21, size = 5,
          fill = "#d73027", color = "white", stroke = 1.5) +
  geom_sf_label(data = pour_sf, aes(label = label),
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
    title    = "Contributing Watershed — 51 Winburn Way, Ashland, OR",
    subtitle = "40-ft Contours  │  Roads & Waterways  │  USGS StreamStats Delineation & Flood Frequency",
    caption  = paste("Sources: USGS StreamStats (Oregon Peak-Flow Regression)  •  AWS 3DEP Terrain Tiles",
                     "•  TIGER/Line Roads & Waterways  •  USGS SIR 2014-5038")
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
