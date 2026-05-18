# ============================================================
# Map of Ashland, Oregon — Version 2
# Roads, Streams, Rail, UGB, Hillshade,
# 10-ft Contours, PLSS Sections
# ============================================================

library(sf)
library(tigris)
library(ggplot2)
library(dplyr)
library(elevatr)
library(terra)

options(tigris_use_cache = TRUE)

# --- City boundary & UGB ------------------------------------
oregon_places <- places(state = "OR", cb = TRUE)
ashland       <- oregon_places[oregon_places$NAME == "Ashland", ]
ugb           <- st_read("Urban_Growth_Boundary/Urban_Growth_Boundary.shp") |>
                   st_transform(st_crs(ashland))

# --- Map extent: UGB + 3 km buffer for context --------------
map_extent <- st_buffer(ugb, dist = 3000)

# --- DEM + Hillshade ----------------------------------------
dem       <- get_elev_raster(locations = map_extent, z = 13, clip = "bbox")
dem_terra <- rast(dem)
slope     <- terrain(dem_terra, "slope",  unit = "radians")
aspect    <- terrain(dem_terra, "aspect", unit = "radians")
hs        <- shade(slope, aspect, angle = 40, direction = 315)
hs_df     <- as.data.frame(hs, xy = TRUE)
names(hs_df)[3] <- "shade"

# --- 10-ft Contours -----------------------------------------
dem_ft   <- dem_terra * 3.28084
elev_min <- floor(minmax(dem_ft)[1] / 10) * 10
elev_max <- ceiling(minmax(dem_ft)[2] / 10) * 10
lvls     <- seq(elev_min, elev_max, by = 10)

contours <- terra::as.contour(dem_ft, levels = lvls) |>
  st_as_sf() |>
  st_set_crs(st_crs(dem_terra)) |>
  st_transform(st_crs(ashland))

contours_clip       <- st_intersection(contours, map_extent)
contours_clip$major <- contours_clip$level %% 50 == 0

# --- Roads --------------------------------------------------
jackson_roads <- roads(state = "OR", county = "Jackson") |>
                   st_transform(st_crs(ashland))
roads_clip    <- st_intersection(jackson_roads, map_extent)

major_roads    <- roads_clip |> filter(MTFCC %in% c("S1100", "S1200"))
local_roads    <- roads_clip |> filter(MTFCC %in% c("S1400", "S1500",
                                                      "S1630", "S1640"))
driveway_roads <- roads_clip |> filter(MTFCC %in% c("S1740", "S1780"))

# --- Railroad -----------------------------------------------
rails_clip <- rails() |>
                st_transform(st_crs(ashland)) |>
                st_intersection(map_extent)

# --- Waterways: area bodies + linear streams ----------------
area_w        <- area_water(state = "OR", county = "Jackson") |>
                   st_transform(st_crs(ashland))
linear_w      <- linear_water(state = "OR", county = "Jackson") |>
                   st_transform(st_crs(ashland))
area_w_clip   <- st_intersection(area_w,   map_extent)
linear_w_clip <- st_intersection(linear_w, map_extent)

# --- PLSS Sections & Quarter Sections (BLM national service) -
bbox_wgs <- st_bbox(st_transform(map_extent, 4326))
geom_enc  <- URLencode(
  paste(bbox_wgs["xmin"], bbox_wgs["ymin"],
        bbox_wgs["xmax"], bbox_wgs["ymax"], sep = ","),
  reserved = TRUE
)

blm_base  <- paste0(
  "https://gis.blm.gov/arcgis/rest/services/",
  "Cadastral/BLM_Natl_PLSS_CadNSDI/MapServer"
)

plss_query <- paste0(
  "?where=1%3D1",
  "&geometry=", geom_enc,
  "&geometryType=esriGeometryEnvelope",
  "&spatialRel=esriSpatialRelIntersects",
  "&outFields=*&f=geojson"
)

plss_sec  <- tryCatch(
  st_read(paste0(blm_base, "/1/query", plss_query), quiet = TRUE) |>
    st_transform(st_crs(ashland)),
  error = function(e) { message("PLSS sections unavailable: ", e$message); NULL }
)

plss_qsec <- tryCatch(
  st_read(paste0(blm_base, "/2/query", plss_query), quiet = TRUE) |>
    st_transform(st_crs(ashland)),
  error = function(e) { message("PLSS quarter sections unavailable: ", e$message); NULL }
)

# Centroids for labels
if (!is.null(plss_sec) && nrow(plss_sec) > 0) {
  plss_sec_lbl     <- st_intersection(plss_sec,  map_extent) |> st_centroid()
  sec_label_field  <- if ("FRSTDIVNO" %in% names(plss_sec)) "FRSTDIVNO" else names(plss_sec)[1]
}
if (!is.null(plss_qsec) && nrow(plss_qsec) > 0) {
  plss_qsec_lbl    <- st_intersection(plss_qsec, map_extent) |> st_centroid()
  qsec_label_field <- if ("SECDIVTP"  %in% names(plss_qsec)) "SECDIVTP" else names(plss_qsec)[1]
}

# --- Build the map ------------------------------------------
p <- ggplot() +

  # Hillshade base layer
  geom_raster(data = hs_df, aes(x = x, y = y, fill = shade),
              show.legend = FALSE) +
  scale_fill_gradient(low = "grey25", high = "white") +

  # Minor contours (10 ft) — light grey
  geom_sf(data = contours_clip |> filter(!major),
          color = "grey75", linewidth = 0.12, alpha = 0.7) +
  # Major contours (50 ft) — slightly darker grey
  geom_sf(data = contours_clip |> filter(major),
          color = "grey50", linewidth = 0.35) +
  # Major contour labels
  geom_sf_text(data = contours_clip |> filter(major),
               aes(label = paste0(level, "'")),
               size = 1.8, color = "grey35", check_overlap = TRUE) +

  # PLSS quarter section grid
  { if (!is.null(plss_qsec) && nrow(plss_qsec) > 0)
      geom_sf(data = plss_qsec, fill = NA, color = "grey65",
              linewidth = 0.2, linetype = "dotted")
    else list() } +

  # PLSS section grid
  { if (!is.null(plss_sec) && nrow(plss_sec) > 0)
      geom_sf(data = plss_sec, fill = NA, color = "grey45",
              linewidth = 0.5, linetype = "dashed")
    else list() } +

  # Water bodies (polygons)
  geom_sf(data = area_w_clip,   fill = "#a8d5e2", color = NA) +
  # Streams and rivers (lines)
  geom_sf(data = linear_w_clip, color = "#5b9eb5", linewidth = 0.45) +

  # Driveways / private service roads — thin dark grey
  geom_sf(data = driveway_roads, color = "#555555", linewidth = 0.15) +
  # Local neighborhood roads — dark grey
  geom_sf(data = local_roads,    color = "#333333", linewidth = 0.3) +
  # Major roads (secondary + primary/interstate) — black
  geom_sf(data = major_roads,    color = "#000000", linewidth = 0.9) +

  # Railroad
  geom_sf(data = rails_clip, color = "#111111", linewidth = 0.7,
          linetype = "dotdash") +

  # City limits
  geom_sf(data = ashland, fill = NA, color = "#2c6b2f", linewidth = 1.1) +

  # Urban Growth Boundary
  geom_sf(data = ugb, fill = NA, color = "#e07b00",
          linewidth = 1.3, linetype = "dashed") +

  # PLSS section number labels
  { if (exists("plss_sec_lbl") && nrow(plss_sec_lbl) > 0)
      geom_sf_text(data = plss_sec_lbl,
                   aes(label = .data[[sec_label_field]]),
                   size = 3, color = "grey25", fontface = "bold")
    else list() } +

  # PLSS quarter section labels
  { if (exists("plss_qsec_lbl") && nrow(plss_qsec_lbl) > 0)
      geom_sf_text(data = plss_qsec_lbl,
                   aes(label = .data[[qsec_label_field]]),
                   size = 1.8, color = "grey40")
    else list() } +

  # Clip view to map extent
  coord_sf(xlim = st_bbox(map_extent)[c(1, 3)],
           ylim = st_bbox(map_extent)[c(2, 4)]) +

  labs(
    title    = "City of Ashland, Oregon — Version 2",
    subtitle = "Roads, Streams, Railroad, 10-ft Contours, PLSS & Urban Growth Boundary",
    caption  = paste("Sources: U.S. Census Bureau TIGER/Line;",
                     "Jackson County GIS; AWS 3DEP Terrain Tiles; BLM CadNSDI")
  ) +
  theme_void() +
  theme(
    plot.title      = element_text(size = 18, face = "bold",
                                   hjust = 0.5, margin = margin(b = 5)),
    plot.subtitle   = element_text(size = 12, hjust = 0.5,
                                   color = "gray40", margin = margin(b = 10)),
    plot.caption    = element_text(size = 8, color = "gray60", hjust = 1),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin     = margin(20, 20, 20, 20)
  )

print(p)
