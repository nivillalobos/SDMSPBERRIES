###############################################################################
# B_microphylla_CA_full.R
# End-to-end SDM workflow (present + 2 futures) for Patagonian berries
# Reqs: R ≥ 4.2; terra ≥ 1.8; ENMeval ≥ 2.0.5.2; maxnet; usdm; sf
# Notes: WorldClim v2.1 at 30 arc-seconds; ACCESS-CM2 (2041–2060) SSP2-4.5 & SSP5-8.5
###############################################################################

## ─── 0. PACKAGES ───────────────────────────────────────────────────────── ##
pkgs <- c(
  "terra","tidyverse","janitor","CoordinateCleaner","spThin","usdm",
  "ENMeval","sf","geosphere","magrittr","tibble"
)
if (any(miss <- !pkgs %in% rownames(installed.packages())))
  install.packages(pkgs[miss], repos = "https://cloud.r-project.org")
invisible(lapply(pkgs, library, character.only = TRUE))

## Reproducibility & terra defaults
set.seed(2025)
terraOptions(progress = 1, memfrac = 0.8)

## ─── 1. PATHS & CONFIG ─────────────────────────────────────────────────── ##
dir_root <- "D:/SIG"

# 1-a  present (bio + elev)
dir_bio   <- file.path(dir_root, "wc2.1_30s_bio")
dir_elev  <- file.path(dir_root, "wc2.1_30s_elev")

# 1-b  futures (single GeoTIFF each, 19 BIO layers per stack)
fut_files <- list(
  ssp245 = file.path(dir_root, "wc2.1_30s_bioc_ACCESS-CM2_ssp245_2041-2060.tif"),
  ssp585 = file.path(dir_root, "wc2.1_30s_bioc_ACCESS-CM2_ssp585_2041-2060.tif")
)

# 1-c  occurrences (CLEANED/RAW → this script cleans & thins)
occ_csv  <- file.path(dir_root, "occurrences", "B_microphylla.csv")

# 1-d  output
dir_out  <- file.path(dir_root, "Analysis_ENM")
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)

# 1-e  clipping extent (lon/lat, WGS84)
bbox <- ext(-80, -53, -56, -22)

# file patterns
pat_bio  <- "^bio[0-9]{2}\\.tif$"
pat_elev <- "elev.*\\.tif$"

## ─── 2. HELPER FUNCTIONS ───────────────────────────────────────────────── ##
load_crop <- function(path, pattern, ext) {
  r <- rast(list.files(path, pattern, full.names = TRUE, ignore.case = TRUE))
  crop(r, ext)
}

# Area using cell areas (km²), robust for geographic rasters
area_km2 <- function(bin) {
  bin01 <- bin
  bin01[] <- as.integer(values(bin) > 0)
  sum(terra::expanse(bin01, unit = "km"), na.rm = TRUE)
}

# Geographic centroid of suitable cells (lon, lat)
centroid_ll <- function(bin) {
  xy <- crds(bin, df = TRUE)[as.vector(bin[] > 0), , drop = FALSE]
  colMeans(xy, na.rm = TRUE)
}

# EOO (convex hull) & AOO (2×2 km cells) following IUCN practice
eoo_aoo <- function(df_ll) {
  pts <- st_as_sf(df_ll, coords = c("longitude","latitude"), crs = 4326) |>
    st_transform(6933)  # World Cylindrical Equal Area (meters)
  eoo <- st_area(st_convex_hull(st_union(pts))) / 1e6  # km²
  grid <- st_make_grid(pts, cellsize = 2000)           # 2 km × 2 km
  aoo  <- sum(lengths(st_intersects(grid, pts)) > 0) * 4
  list(eoo_km2 = as.numeric(eoo), aoo_km2 = aoo)
}

## ─── 3. PRESENT STACK (20 layers) ──────────────────────────────────────── ##
cat("• Loading present predictors …\n")
bio_pres  <- load_crop(dir_bio,  pat_bio,  bbox)
if (nlyr(bio_pres) != 19) stop("Expected 19 BIO layers; found: ", nlyr(bio_pres))
names(bio_pres) <- sprintf("bio%02d", 1:19)

elev_file <- list.files(dir_elev, pat_elev, full.names = TRUE, ignore.case = TRUE)
if (!length(elev_file)) stop("Elevation raster not found in ", dir_elev)
elev_pres <- crop(rast(elev_file[1]), bbox); names(elev_pres) <- "elev"

stack_pres <- c(bio_pres, elev_pres) # 19 + 1 = 20
writeRaster(stack_pres, file.path(dir_out,"stack_pres_CA.tif"),
            overwrite = TRUE, gdal = "COMPRESS=LZW")

## ─── 4. FUTURE STACKS (20 layers each) ─────────────────────────────────── ##
stack_fut <- list()
for (s in names(fut_files)) {
  f <- fut_files[[s]]
  if (!file.exists(f)) stop("Future stack missing: ", f)
  cat("• Opening", basename(f), "…\n")
  fut <- crop(rast(f), bbox)  # 19 bio* bands
  if (nlyr(fut) != 19) stop("Future file must have 19 BIO layers. Found: ", nlyr(fut))
  names(fut) <- sprintf("bio%02d", 1:19)
  stack_fut[[s]] <- c(fut, elev_pres) # + elev (kept constant)
  writeRaster(stack_fut[[s]],
              file.path(dir_out, paste0("stack_", s, "_CA.tif")),
              overwrite = TRUE, gdal = "COMPRESS=LZW")
}

## ─── 5. OCCURRENCES: CLEANING, THINNING, EOO/AOO ───────────────────────── ##
cat("• Reading & cleaning occurrences …\n")
occ_raw <- read_csv(occ_csv, show_col_types = FALSE) |>
  janitor::clean_names()

# Expected columns: scientific_name / species; longitude; latitude
stopifnot(all(c("longitude","latitude") %in% names(occ_raw)))
occ <- occ_raw |>
  mutate(species = coalesce(.data$scientific_name, .data$species)) |>
  select(species, longitude, latitude) |>
  filter(between(longitude, -80, -53), between(latitude , -56, -22)) |>
  { cc <- clean_coordinates(., "longitude","latitude","species",
                            tests = c("centroids","institutions","zeros","sea"));
    .[cc$.summary, ] } |>
  { spThin::thin(.,
                 lat.col = "latitude", long.col = "longitude", spec.col = "species",
                 thin.par = 10, reps = 1, write.files = FALSE,
                 locs.thinned.list.return = TRUE, verbose = FALSE)[[1]] } |>
  rename(longitude = Longitude, latitude = Latitude)

if (nrow(occ) < 20)
  stop("Insufficient occurrences after cleaning/thinning (need ≥ 20).")
write_csv(occ, file.path(dir_out,"B_microphylla_clean.csv"))

ea <- eoo_aoo(occ)

## ─── 6. BIAS LAYER (Gaussian ≈50 km) + VIF ≤ 10 ───────────────────────── ##
cat("• Building bias raster & selecting predictors (VIF) …\n")

# 6.1  bias surface from point density (kernel-like via Gaussian focal)
pts_vect <- terra::vect(occ, geom = c("longitude","latitude"), crs = "EPSG:4326")
bias <- terra::rasterize(pts_vect, stack_pres[[1]], field = 1, fun = "sum", background = 0)

# Gaussian window with σ ≈ 0.45° (~50 km at mid-latitudes)
w <- terra::focalMat(bias, 0.45, type = "Gauss")
bias <- terra::focal(bias, w, fun = "sum", na.rm = TRUE)
bias <- bias / terra::global(bias, "max", na.rm = TRUE)[1, 1]
names(bias) <- "bias"

bias_file <- file.path(dir_out, "bias_CA.tif")
terra::writeRaster(bias, bias_file, overwrite = TRUE)

# 6.2  extract env values at occs (drop cell ID col if present)
vals <- terra::extract(stack_pres, occ[, c("longitude","latitude")])
if ("ID" %in% names(vals)) vals <- vals[, setdiff(names(vals),"ID")]
vals <- vals[complete.cases(vals), , drop = FALSE]

# 6.3  VIF-based selection (keep variables with VIF < 10)
if (ncol(vals) >= 2 && nrow(vals) > 0) {
  keep <- usdm::vifstep(as.data.frame(vals), th = 10)@results$Variables
  if (length(keep) < 2) stop("VIF filtering kept <2 variables. Review predictors.")
  env_sel <- stack_pres[[keep]]
  cat("✔ Predictors kept after VIF (th=10):\n")
  print(keep)
} else {
  stop("Not enough complete cases to compute VIF.")
}

## ─── 7. MAXENT VIA ENMeval (v2.x, algorithm = 'maxnet') ───────────────── ##
cat("• Calibrating ENMeval models …\n")
ev <- ENMevaluate(
  occs        = occ[, c("longitude","latitude")],
  envs        = env_sel,
  algorithm   = "maxnet",
  tune.args   = list(fc = c("H"), rm = seq(0.5, 1, 0.5)),
  partitions  = "block",
  other.settings = list(
    outputformat = "cloglog",
    biasfile     = bias_file,
    biastype     = "raster"
  ),
  parallel    = TRUE,
  numCores    = max(1, parallel::detectCores() - 1),
  quiet       = TRUE
)

saveRDS(ev, file = file.path(dir_out, "ENMeval_object.rds"))

# Choose optimal model by minimum AICc (ties broken by higher auc.val.avg)
res <- ev@results
idx_min <- with(res, order(AICc, -auc.val.avg))[1]
best    <- res[idx_min, , drop = FALSE]
mod     <- ev@models[[idx_min]]

cat("✔ Best model:\n"); print(best[, c("tune.args","AICc","auc.val.avg")])

# Predicted suitability for training occurrences (for threshold p10)
pred_vals <- predict(mod, as.matrix(occ[, c("longitude","latitude")]), type = "cloglog")
thr_p10   <- as.numeric(quantile(pred_vals, probs = 0.10, na.rm = TRUE))

## ─── 8. PROJECTIONS (PRESENT & FUTURES) + METRICS ─────────────────────── ##
cat("• Projecting current distribution …\n")
suit_pres <- terra::predict(stack_pres, mod, type = "clog
