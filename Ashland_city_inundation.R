# ============================================================
# Extreme Flood Envelope — City of Ashland, OR
# Ashland Creek: 1,000-yr flood, 50,000-yr flood, Hosler Dam breach
#
# Builds on Winburn51_inundation.R (HAND method). Changes:
#   • Display = full City of Ashland limits + UGB + Reeder Reservoir
#   • Stage model upgraded from rectangular to COMPOUND channel
#       main channel W=40 ft to bank depth 6 ft (n=0.04)
#       + floodplain W=400 ft (n=0.06), S=0.010
#     (a rectangular channel forces all flow into depth and badly
#      overstates stage once flow leaves the banks)
#   • Hosler Dam breach peak from empirical breach equations
#       Froehlich (1995):  Qp = 0.607 Vw^0.295 Hw^1.24   [SI]
#       MacDonald & Langridge-Monopolis (1984): Qp = 1.154 (Vw·Hw)^0.412
#     Reservoir: 850 af, 20 ac surface (USBR 2016); dam 114 ft (NID)
#
# Flood frequency (FEMA FIS, A = 27.5 mi², Q100 = 2,259, Q500 = 3,986):
#   Q1000, Q50000 by log-linear extrapolation through Q100 / Q500
#
# All projected work in EPSG:26910 (UTM 10N, metres). EPSG:2914 is in
# US feet and silently inflated areas 10.76× in earlier scripts.
#
# NOT A REGULATORY PRODUCT. The City's FERC Emergency Action Plan
# inundation map governs dam-failure planning.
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
library(units)

options(tigris_use_cache = TRUE)
whitebox::wbt_init()

proj_dir <- file.path(path.expand("~"), "Documents", "Claude", "R_GIS")
CRS_M    <- 26910
CFS      <- 35.3147      # m³/s → cfs
acres_of <- function(x) sum(as.numeric(set_units(st_area(x), "acre")))

# ── 0. Compound-channel Manning stage solver (English units) ─
compound_Q <- function(d, W_m = 40, d_b = 6, n_m = 0.04,
                       W_f = 400, n_f = 0.06, S = 0.010) {
  A_m <- W_m * d
  P_m <- W_m + 2 * min(d, d_b)
  Q_m <- 1.486 / n_m * A_m * (A_m / P_m)^(2/3) * sqrt(S)
  d_f <- max(d - d_b, 0)
  Q_f <- if (d_f > 0) 1.486 / n_f * (W_f * d_f) * d_f^(2/3) * sqrt(S) else 0
  Q_m + Q_f
}
stage_ft <- function(Q) uniroot(function(d) compound_Q(d) - Q, c(0.01, 400))$root

# ── 1. Flood flows ────────────────────────────────────────────
A_sqmi   <- 27.5
q100_val <- 2259
q500_val <- 3986

b_coef <- (log(1306) - log(699)) / (log(500) - log(100))
a_coef <- log(699) - b_coef * log(100)
b_exp  <- (0.337 - 0.354) / (log(500) - log(100))
q_T    <- function(T) exp(a_coef + b_coef * log(T)) *
                      A_sqmi^(0.337 + b_exp * (log(T) - log(500)))
q1000_val  <- q_T(1000)
q50000_val <- q_T(50000)

# Hosler Dam breach
res_af   <- 850          # USBR 2016 (City 2019 dam-safety doc: ~800 af)
res_ac   <- 20
dam_ft   <- 118          # City 2019 dam-safety doc (NID: 114 ft); crest 546 ft
dam_crest_ft <- 546
Vw_m3    <- res_af * 1233.48
Hw_m     <- dam_ft * 0.3048
Qp_fro   <- 0.607 * Vw_m3^0.295 * Hw_m^1.24 * CFS
Qp_mlm   <- 1.154 * (Vw_m3 * Hw_m)^0.412   * CFS
atten    <- 1.0            # peak attenuation dam → downtown (1.0 = none, envelope)
q_dam    <- Qp_fro * atten
t_drain_min <- 2 * res_af * 43560 / Qp_fro / 60   # triangular hydrograph

cat(sprintf("Q1000  = %6.0f cfs\n",  q1000_val))
cat(sprintf("Q50000 = %6.0f cfs\n",  q50000_val))
cat(sprintf("Dam breach Qp: Froehlich %6.0f cfs | MLM %6.0f cfs | used %6.0f cfs\n",
            Qp_fro, Qp_mlm, q_dam))
cat(sprintf("Reservoir drains in ~%.0f min at Froehlich peak\n", t_drain_min))

st_1000  <- stage_ft(q1000_val)
st_50000 <- stage_ft(q50000_val)
st_dam   <- stage_ft(q_dam)
cat(sprintf("Stages (compound channel): Q1000 %.1f ft | Q50000 %.1f ft | dam %.1f ft\n",
            st_1000, st_50000, st_dam))

# ── 2. Boundaries & water ─────────────────────────────────────
cat("Fetching city limits, UGB, water...\n")
city <- tigris::places(state = "OR", year = 2024, progress_bar = FALSE) |>
  filter(NAME == "Ashland") |> st_transform(4269)
ugb  <- st_read(file.path(proj_dir, "Urban_Growth_Boundary",
                          "Urban_Growth_Boundary.shp"), quiet = TRUE) |>
  st_transform(4269)
area_w   <- tigris::area_water(state = "OR", county = "Jackson",
                               progress_bar = FALSE) |> st_transform(4269)
linear_w <- tigris::linear_water(state = "OR", county = "Jackson",
                                 progress_bar = FALSE) |> st_transform(4269)
reeder   <- area_w |> filter(FULLNAME == "Reeder Reservoir")
city_ac  <- acres_of(city)

# Dam = downstream (northernmost) vertex of the reservoir polygon
rv      <- st_coordinates(reeder)
dam_xy  <- rv[which.max(rv[, "Y"]), c("X", "Y")]
dam_sf  <- st_sf(label = "Hosler Dam",
                 geometry = st_sfc(st_point(dam_xy), crs = 4269))
cat(sprintf("Hosler Dam at %.5f, %.5f\n", dam_xy["X"], dam_xy["Y"]))

# Display extent: city ∪ UGB ∪ reservoir, padded; annotation strip below
ext <- st_bbox(st_union(st_union(st_geometry(city), st_geometry(ugb)),
                        st_geometry(reeder)))
xr <- as.numeric(ext["xmax"] - ext["xmin"])
yr <- as.numeric(ext["ymax"] - ext["ymin"])
dt_xmin <- as.numeric(ext["xmin"]) - xr * 0.04
dt_xmax <- as.numeric(ext["xmax"]) + xr * 0.04
dt_ymin <- as.numeric(ext["ymin"]) - yr * 0.03
dt_ymax <- as.numeric(ext["ymax"]) + yr * 0.03
ann_band <- (dt_ymax - dt_ymin) * 0.30

dt_clip <- st_as_sfc(st_bbox(c(xmin = dt_xmin, xmax = dt_xmax,
                               ymin = dt_ymin, ymax = dt_ymax), crs = 4269))

# ── 3. Plaza reference point & sirens ─────────────────────────
geocode_pt <- function(addr, fb_lon, fb_lat) {
  g <- tryCatch(tidygeocoder::geo(addr, method = "osm", quiet = TRUE),
                error = function(e) NULL)
  if (is.null(g) || is.na(g$lat)) c(fb_lon, fb_lat) else c(g$long, g$lat)
}
plaza_xy <- geocode_pt("51 Winburn Way, Ashland, OR 97520", -122.7161, 42.1965)
plaza_sf <- st_sf(label = "Plaza / 51 Winburn Way",
                  geometry = st_sfc(st_point(plaza_xy), crs = 4269))

sirens <- tibble::tribble(
  ~site,                          ~addr,                                      ~fb_lon,   ~fb_lat,
  "Lithia Park (Parks & Rec)",    "340 S Pioneer St, Ashland, OR 97520",      -122.7149, 42.1932,
  "Bowmer Theatre (Plaza)",       "15 S Pioneer St, Ashland, OR 97520",       -122.7152, 42.1968,
  "Nevada St (Dog Park)",         "Ashland Dog Park, Nevada St, Ashland, OR", -122.7175, 42.2045,
  "N Main / Valley View",         "N Main St & Valley View Rd, Ashland, OR",  -122.7265, 42.2140)
siren_xy  <- t(mapply(geocode_pt, sirens$addr, sirens$fb_lon, sirens$fb_lat))
sirens_sf <- st_sf(site = sirens$site,
                   geometry = st_sfc(lapply(seq_len(nrow(siren_xy)),
                                            function(i) st_point(siren_xy[i, ])),
                                     crs = 4269))

# ── 4. NHD Ashland Creek mainstem (below the dam) ─────────────
cat("Fetching NHD Ashland Creek...\n")
nhd_q <- paste0(
  "https://hydro.nationalmap.gov/arcgis/rest/services/nhd/MapServer/6/query",
  "?where=", URLencode("gnis_name='Ashland Creek'", reserved = TRUE),
  "&geometry=", URLencode(paste(dt_xmin - 0.01, dt_ymin - 0.01,
                                dt_xmax + 0.01, dt_ymax + 0.01, sep = ","),
                          reserved = TRUE),
  "&geometryType=esriGeometryEnvelope&spatialRel=esriSpatialRelIntersects",
  "&inSR=4326&outSR=4326&outFields=gnis_name,ftype,fcode&f=geojson")
nhd <- st_read(nhd_q, quiet = TRUE) |> st_transform(4269) |>
  filter(fcode != 55800)                         # drop artificial paths
nhd <- st_difference(nhd, st_buffer(st_union(st_transform(reeder, CRS_M)), 25) |>
                            st_transform(4269))
# Stop the mask short of Bear Creek: otherwise every Bear Creek cell upstream of
# the confluence routes through the last Ashland Creek cell and reads as low HAND.
bear <- linear_w |> filter(FULLNAME == "Bear Crk")
if (nrow(bear) > 0)
  nhd <- st_difference(nhd, st_buffer(st_union(st_transform(bear, CRS_M)), 60) |>
                              st_transform(4269))
cat(sprintf("  %d segments\n", nrow(nhd)))

# Along-channel distance dam → Plaza (segments between the two latitudes)
seg_lat <- st_coordinates(st_centroid(st_geometry(nhd)))[, "Y"]
reach   <- nhd[seg_lat > dam_xy["Y"] & seg_lat < plaza_xy[2], ]
L_ft    <- sum(as.numeric(set_units(st_length(reach), "ft")))
L_mi    <- L_ft / 5280
t_fast  <- L_ft / 25 / 60     # 25 ft/s front
t_slow  <- L_ft / 15 / 60     # 15 ft/s front
cat(sprintf("Dam → Plaza ≈ %.1f mi; arrival %.0f–%.0f min\n", L_mi, t_fast, t_slow))

# ── 5. DEM (z=14) → HAND ──────────────────────────────────────
tmp_dir <- file.path(tempdir(), paste0("ash_city_", format(Sys.time(), "%H%M%S")))
dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
cat("Downloading DEM (z=14)...\n")
dem_box <- st_transform(dt_clip, CRS_M) |> st_buffer(400) |> st_transform(4326)
dem_wgs <- terra::rast(elevatr::get_elev_raster(
  locations = st_sf(geometry = dem_box), z = 14, clip = "bbox"))
dem_m   <- terra::project(dem_wgs, paste0("EPSG:", CRS_M), method = "bilinear")

dem_p <- file.path(tmp_dir, "dem.tif");  br_p <- file.path(tmp_dir, "br.tif")
st_p  <- file.path(tmp_dir, "str.tif");  hd_p <- file.path(tmp_dir, "hand.tif")
terra::writeRaster(dem_m, dem_p, overwrite = TRUE)

stream_r <- terra::rasterize(terra::vect(st_transform(nhd, CRS_M)), dem_m,
                             field = 1, background = 0, touches = TRUE)
terra::writeRaster(stream_r, st_p, overwrite = TRUE, datatype = "INT1U")

cat("Breaching DEM + computing HAND...\n")
whitebox::wbt_breach_depressions_least_cost(dem = dem_p, output = br_p,
                                            dist = 10, fill = TRUE)
whitebox::wbt_elevation_above_stream(dem = br_p, streams = st_p, output = hd_p)
hand <- terra::rast(hd_p)

hand_zone <- function(thr_ft, label) {
  r <- terra::ifel(hand >= 0 & hand < thr_ft / 3.28084, 1, NA)
  terra::as.polygons(r, dissolve = TRUE) |> st_as_sf() |>
    st_transform(4269) |> st_make_valid() |>
    st_intersection(dt_clip) |> st_make_valid() |>
    mutate(zone = label) |> select(zone)
}
lab_1000  <- sprintf("1,000-yr flood  (%s cfs)",  format(round(q1000_val),  big.mark = ","))
lab_50000 <- sprintf("50,000-yr flood  (%s cfs)", format(round(q50000_val), big.mark = ","))
lab_dam   <- sprintf("Hosler Dam breach  (%s cfs)", format(round(q_dam),    big.mark = ","))
z_dam   <- hand_zone(st_dam,   lab_dam)
z_50000 <- hand_zone(st_50000, lab_50000)
z_1000  <- hand_zone(st_1000,  lab_1000)

in_city <- function(z) acres_of(st_intersection(z, st_geometry(city)))
ac_1000  <- in_city(z_1000);  ac_50000 <- in_city(z_50000);  ac_dam <- in_city(z_dam)
cat(sprintf("Acres inside city limits: Q1000 %.0f | Q50000 %.0f | dam %.0f  (city %.0f ac)\n",
            ac_1000, ac_50000, ac_dam, city_ac))

# ── 6. Context layers ─────────────────────────────────────────
cat("Roads, water, hillshade...\n")
roads <- tigris::roads(state = "OR", county = "Jackson", progress_bar = FALSE) |>
  st_transform(4269) |> st_intersection(dt_clip) |> suppressWarnings()
major <- roads |> filter(MTFCC %in% c("S1100", "S1200"))
local <- roads |> filter(MTFCC == "S1400")
key_names <- c("N Main St", "E Main St", "Siskiyou Blvd", "Ashland St", "Lithia Way",
               "Oak St", "Helman St", "Hersey St", "Walker Ave", "Tolman Creek Rd",
               "Mountain Ave", "Granite St", "Winburn Way", "Nevada St", "Valley View Rd",
               "Eagle Mill Rd", "Clay St", "Crowson Rd", "Wimer St", "Nutley St")
road_lab <- roads |>
  filter(MTFCC %in% c("S1100", "S1200") | FULLNAME %in% key_names,
         !is.na(FULLNAME)) |>
  group_by(FULLNAME) |> slice(ceiling(n() / 2)) |> ungroup()

area_w_c   <- st_intersection(area_w,   dt_clip) |> suppressWarnings()
linear_w_c <- st_intersection(linear_w, dt_clip) |> suppressWarnings()
crk_lab <- linear_w_c |>
  filter(FULLNAME %in% c("Ashland Crk", "Bear Crk")) |>
  mutate(len = st_length(geometry)) |>
  group_by(FULLNAME) |> slice_max(len, n = 1) |> ungroup() |>
  mutate(FULLNAME = sub("Crk", "Creek", FULLNAME))

hs <- terra::aggregate(dem_wgs, 2, fun = "mean")
hs <- terra::shade(terra::terrain(hs, "slope", unit = "radians"),
                   terra::terrain(hs, "aspect", unit = "radians"),
                   angle = 40, direction = 315)
hs_df <- as.data.frame(hs, xy = TRUE); names(hs_df)[3] <- "shade"

# ── 7. Annotation ─────────────────────────────────────────────
fmt <- function(x) format(round(x), big.mark = ",")
ann <- paste0(
  sprintf("City of Ashland limits: %s ac  │  Ashland Creek basin: %.1f mi² (FEMA)\n\n", fmt(city_ac), A_sqmi),
  "Peak flow → stage (compound channel: 40-ft main, 6-ft banks, 400-ft floodplain)\n",
  sprintf("  1,000-yr   (0.1%% AEP)     %6s cfs  →  %4.1f ft    %5s ac in city\n",   fmt(q1000_val),  st_1000,  fmt(ac_1000)),
  sprintf("  50,000-yr  (0.002%% AEP)   %6s cfs  →  %4.1f ft    %5s ac in city\n",   fmt(q50000_val), st_50000, fmt(ac_50000)),
  sprintf("  Hosler Dam breach          %6s cfs  →  %4.1f ft    %5s ac in city\n",   fmt(q_dam),      st_dam,   fmt(ac_dam)),
  sprintf("  (reference: FEMA 100-yr %s cfs; 1997 Bear Cr @ Medford peak 17,600 cfs)\n\n", fmt(q100_val)),
  sprintf("Hosler Dam (1928 concrete arch, %d ft high, %d ft crest) / Reeder Reservoir %s af, %d ac\n",
          dam_ft, dam_crest_ft, fmt(res_af), res_ac),
  sprintf("  Breach peak: Froehlich %s cfs · MacDonald–L-M %s cfs · reservoir empties in ~%.0f min\n",
          fmt(Qp_fro), fmt(Qp_mlm), t_drain_min),
  sprintf("  Dam → Plaza %.1f mi along creek · wave arrival ~%.0f–%.0f min (15–25 ft/s front)\n", L_mi, t_fast, t_slow),
  "  City EAP flood path: Lithia Park → Granite/Nutley/Winburn → Plaza → Oak–Helman → Bear Cr\n\n",
  "Hydrologic events extrapolated far beyond gage record; breach peak un-attenuated (envelope).\n",
  "HAND zones are DEM-based; Ashland Creek only — Bear Creek & tributaries not modeled.")

ann_x <- dt_xmin + (dt_xmax - dt_xmin) * 0.015
ann_y <- dt_ymin - ann_band * 0.97

# 1-mile scale bar (bottom-right of map area)
mile_deg <- 1609.34 / (111320 * cos(42.19 * pi / 180))
sb_x1 <- dt_xmax - (dt_xmax - dt_xmin) * 0.03 - mile_deg
sb_y  <- dt_ymin + (dt_ymax - dt_ymin) * 0.02

zone_cols <- setNames(c("#6a51a3", "#d7191c", "#fdae61"), c(lab_dam, lab_50000, lab_1000))

# ── 8. Map ────────────────────────────────────────────────────
p <- ggplot() +
  geom_raster(data = hs_df, aes(x, y, fill = shade), show.legend = FALSE) +
  scale_fill_gradient(low = "grey15", high = "white") +
  new_scale_fill() +
  geom_sf(data = z_dam,   aes(fill = zone), color = NA, alpha = 0.45) +
  geom_sf(data = z_50000, aes(fill = zone), color = NA, alpha = 0.55) +
  geom_sf(data = z_1000,  aes(fill = zone), color = NA, alpha = 0.70) +
  scale_fill_manual(values = zone_cols, limits = names(zone_cols),
                    name = "Inundation envelope",
                    guide = guide_legend(override.aes = list(alpha = 0.75))) +
  geom_sf(data = area_w_c, fill = "#a8d5e2", color = "#5ba3c9", linewidth = 0.2) +
  geom_sf(data = reeder, fill = "#2b7bb9", color = "#1a4f7a", linewidth = 0.4) +
  geom_sf(data = local, color = "grey35", linewidth = 0.18) +
  geom_sf(data = major, color = "black",  linewidth = 0.7) +
  geom_sf(data = linear_w_c, color = "#1a6faf", linewidth = 0.55) +
  geom_sf(data = ugb,  fill = NA, color = "grey30", linewidth = 0.6, linetype = "22") +
  geom_sf(data = city, fill = NA, color = "#111111", linewidth = 1.3) +
  geom_sf_text(data = road_lab, aes(label = FULLNAME), size = 1.7,
               fontface = "italic", color = "#111111", check_overlap = TRUE) +
  geom_sf_text(data = crk_lab, aes(label = FULLNAME), size = 2.2,
               fontface = "bold.italic", color = "#1a6faf", check_overlap = TRUE) +
  geom_sf(data = sirens_sf, shape = 24, size = 3.2, fill = "#ffd700",
          color = "black", stroke = 0.7) +
  geom_sf_text(data = sirens_sf, aes(label = "siren"), size = 1.8,
               nudge_y = (dt_ymax - dt_ymin) * 0.009, color = "#333333") +
  geom_sf(data = plaza_sf, shape = 21, size = 3.5, fill = "white",
          color = "black", stroke = 1) +
  geom_sf_label(data = plaza_sf, aes(label = "Plaza"), size = 2.3,
                nudge_x = (dt_xmax - dt_xmin) * 0.035, fill = "white",
                label.size = 0.2) +
  geom_sf(data = dam_sf, shape = 22, size = 4.5, fill = "black", color = "white",
          stroke = 0.8) +
  geom_sf_label(data = dam_sf, aes(label = "Hosler Dam\nReeder Reservoir"),
                size = 2.3, nudge_x = (dt_xmax - dt_xmin) * 0.075,
                fill = "white", label.size = 0.2, lineheight = 0.9) +
  annotate("segment", x = sb_x1, xend = sb_x1 + mile_deg, y = sb_y, yend = sb_y,
           linewidth = 1.4, color = "black") +
  annotate("text", x = sb_x1 + mile_deg / 2, y = sb_y + (dt_ymax - dt_ymin) * 0.012,
           label = "1 mile", size = 2.4) +
  coord_sf(xlim = c(dt_xmin, dt_xmax), ylim = c(dt_ymin - ann_band, dt_ymax),
           expand = FALSE) +
  annotate("label", x = ann_x, y = ann_y, label = ann, hjust = 0, vjust = 0,
           size = 2.15, fill = "white", color = "#222222", family = "mono",
           label.r = unit(0.25, "lines"), label.padding = unit(0.45, "lines")) +
  labs(title    = "Ashland Creek — Extreme Flood Envelope  |  City of Ashland, OR",
       subtitle = paste("1,000-yr  |  50,000-yr  |  Hosler Dam breach",
                        " |  HAND method on 3DEP z=14 DEM  |  solid = city limits, dashed = UGB"),
       caption  = paste0("Sources: AWS 3DEP - NHD - TIGER/Line 2024 - WhiteboxTools HAND - ",
                         "FEMA FIS Ashland Creek Q100/Q500 - USBR 2016 Reeder memo - NID\n",
                         "City of Ashland Hosler Dam EWS brochure - Froehlich 1995; ",
                         "MacDonald & Langridge-Monopolis 1984 - screening-level, not for regulatory use")) +
  theme_void() +
  theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5, margin = margin(b = 3)),
        plot.subtitle = element_text(size = 8.3, hjust = 0.5, color = "gray40", margin = margin(b = 5)),
        plot.caption = element_text(size = 6, color = "gray55", hjust = 1),
        plot.background = element_rect(fill = "white", color = NA),
        legend.position = c(0.012, 0.988), legend.justification = c(0, 1),
        legend.background = element_rect(fill = "white", color = "grey65", linewidth = 0.4),
        legend.title = element_text(size = 8, face = "bold"),
        legend.text = element_text(size = 7.5),
        legend.key.size = unit(0.5, "cm"), legend.margin = margin(5, 8, 5, 8),
        plot.margin = margin(12, 12, 12, 12))

out_pdf <- file.path(proj_dir, "Ashland_city_inundation.pdf")
pdf(file = out_pdf, width = 8.5, height = 11)
print(p)
dev.off()
cat(sprintf("Map saved: %s\n", out_pdf))
system(sprintf('open "%s"', out_pdf))
