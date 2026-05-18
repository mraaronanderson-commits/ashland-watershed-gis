# ============================================================
# Map of Ashland, Oregon — Roads, Streams, Rail, UGB,
#                          Hillshade, PLSS Sections
# ============================================================

# --- Packages -----------------------------------------------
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

# --- Hillshade ----------------------------------------------
dem       <- get_elev_raster(locations = map_extent, z = 12, clip = "bbox")
dem_terra <- rast(dem)
slope     <- terrain(dem_terra, "slope",  unit = "radians")
aspect    <- terrain(dem_terra, "aspect", unit = "radians")
hs        <- shade(slope, aspect, angle = 40, direction = 315)
hs_df     <- as.data.frame(hs, xy = TRUE)
names(hs_df)[3] <- "shade"

# --- Roads (full map extent) --------------------------------
jackson_roads <- roads(state = "OR", county = "Jackson") |>
                   st_transform(st_crs(ashland))
roads_clip    <- st_intersection(jackson_roads, map_extent)

major_roads <- roads_clip |> filter(MTFCC %in% c("S1100", "S1200"))
local_roads  <- roads_clip |> filter(MTFCC %in% c("S1400", "S1500",
                                                    "S1630", "S1640",
                                                    "S1740", "S1780"))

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
bbox_wgs  <- st_bbox(st_transform(map_extent, 4326))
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

# Sections (layer 1)
plss_sec  <- st_read(paste0(blm_base, "/1/query", plss_query),
                     quiet = TRUE) |>
               st_transform(st_crs(ashland))

# Quarter sections (layer 2)
plss_qsec <- st_read(paste0(blm_base, "/2/query", plss_query),
                     quiet = TRUE) |>
               st_transform(st_crs(ashland))

# Centroids for labels — clip to map extent first
plss_sec_lbl  <- plss_sec  |> st_intersection(map_extent) |> st_centroid()
plss_qsec_lbl <- plss_qsec |> st_intersection(map_extent) |> st_centroid()

# Section label: extract the number from FRSTDIVNO or FRSTDIVID
# (field name varies; fall back gracefully)
sec_label_field  <- if ("FRSTDIVNO" %in% names(plss_sec))  "FRSTDIVNO"  else names(plss_sec)[1]
qsec_label_field <- if ("SECDIVTP"  %in% names(plss_qsec)) "SECDIVTP"   else names(plss_qsec)[1]

# --- Build the map ------------------------------------------
p <- ggplot() +

  # Hillshade base layer
  geom_raster(data = hs_df, aes(x = x, y = y, fill = shade),
              show.legend = FALSE) +
  scale_fill_gradient(low = "grey25", high = "white") +

  # PLSS quarter section grid (lightest, bottom of stack)
  geom_sf(data = plss_qsec, fill = NA, color = "grey60",
          linewidth = 0.2, linetype = "dotted") +

  # PLSS section grid
  geom_sf(data = plss_sec,  fill = NA, color = "grey40",
          linewidth = 0.5, linetype = "dashed") +

  # Water bodies (polygons)
  geom_sf(data = area_w_clip,   fill = "#a8d5e2", color = NA) +
  # Streams and rivers (lines)
  geom_sf(data = linear_w_clip, color = "#5b9eb5", linewidth = 0.5) +

  # Local roads
  geom_sf(data = local_roads, color = "#cccccc", linewidth = 0.25) +
  # Major roads (secondary + primary/interstate)
  geom_sf(data = major_roads, color = "#555555", linewidth = 0.9) +

  # Railroad
  geom_sf(data = rails_clip, color = "#222222", linewidth = 0.7,
          linetype = "dotdash") +

  # City limits
  geom_sf(data = ashland, fill = NA, color = "#2c6b2f", linewidth = 1.1) +

  # Urban Growth Boundary
  geom_sf(data = ugb, fill = NA, color = "#e07b00",
          linewidth = 1.3, linetype = "dashed") +

  # Section number labels
  geom_sf_text(data = plss_sec_lbl,
               aes(label = .data[[sec_label_field]]),
               size = 3, color = "grey25", fontface = "bold") +

  # Quarter section labels
  geom_sf_text(data = plss_qsec_lbl,
               aes(label = .data[[qsec_label_field]]),
               size = 1.8, color = "grey40") +

  # Clip view to map extent
  coord_sf(xlim = st_bbox(map_extent)[c(1, 3)],
           ylim = st_bbox(map_extent)[c(2, 4)]) +

  labs(
    title    = "City of Ashland, Oregon",
    subtitle = "Roads, Streams, Railroad, PLSS & Urban Growth Boundary",
    caption  = paste("Sources: U.S. Census Bureau TIGER/Line;",
                     "Jackson County GIS; AWS Terrain Tiles; BLM CadNSDI")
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
