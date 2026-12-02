# GHG_Upscale_Area.R
#
# Step 1 of the CH4 upscaling: wetland area by EPA Level III ecoregion from the
# production wetland map (NYS_Wetlands_Prod, calibrated p027 3-seed ensemble).
#
# The upscaling model is ecoregion-only, so flux is constant within an
# ecoregion and emissions are  E_eco = F_eco * sum(P_i * 1 m^2).  No per-pixel
# flux raster is needed: this script only sums the calibrated wetland
# probability. It counts every pixel on the map's own 1 m grid (EPSG:6347)
# inside each HUC12 polygon, cross-classified by
#   eco    EPA L3 ecoregion (US_L3CODE; 0 = outside every ecoregion polygon)
#   nwi    NWI class, same coding as NYS_Wetlands_Prod/Analysis/compare_sources.R
#          none / other / water (Lake, Riverine) / estuarine_water (Estuarine
#          and Marine Deepwater) / pond (Freshwater Pond: PUB/PAB/PUS) /
#          estuarine_wet / fsw / emw. Where NWI polygons overlap, the later
#          code in that list wins. estuarine_water was split out of water on
#          2026-12-02 (saline, excluded from the upscaling); HUC12s without
#          such polygons give the same table as before.
#   pbin   calibrated P(WET) in 0.05 bins (0 = [0, 0.05) ... 19 = [0.95, 1]),
#          or "unmapped" (NaN: a predictor band was missing)
# and records n_px (pixels = m^2) and sum_p (sum of P(WET) = expected m^2 of
# wetland). Expected area, thresholded area (pbin >= 10), probability-band
# breakdowns and the exclusions decided for the upscaling (since 2026-12-02:
# every map wetland pixel except NWI estuarine_wet and estuarine_water) are all filters on this
# table, so nothing here needs re-running when those choices change.
#
# Steps (run any subset):
#   area   per mapped HUC12 -> Data/Upscale/area_eco_huc12.csv
#          huc12, eco, nwi, pbin, n_px, sum_p. Resumable: one cache CSV per
#          HUC12 in Data/Upscale/cache/area_huc12/.
#   test   per test patch of the production version (its
#          test_errors_patches.csv): the same counts split by the true label
#          (WET = EMW/FSW/SSW, UPL, ignored) -> Data/Upscale/test_eco_patch.csv
#          patch, huc12, label, eco, nwi, pbin, n_px, sum_p. Used for the
#          area-correction ratio (true wetland area / sum P) and its bootstrap.
#
# Usage (from the repo root):
#   HUC_LIMIT=2 NCORES=2 /programs/R-4.4.3/bin/Rscript R_Code_Analysis/GHG_Upscale_Area.R area
#   sbatch -o Data/Upscale/upscale_area_%j.out Shell_Scripts/submit_upscale_area.sh
# Env: PROD_ROOT (../NYS_Wetlands_Prod), PROD_VERSION (p027_focal_bin_p21),
#      PRED_SET (its ensemble_cal set), UPSCALE_DIR (Data/Upscale), NCORES (8),
#      UPSCALE_TMP (scratch for per-HUC rasters), HUC_LIMIT (area: first N only).
# Unset PROJ_LIB / PROJ_DATA first if a conda env is active.
#
# Pixel area: every pixel is counted as 1 m^2 on the EPSG:6347 (UTM 18N) grid.
# In far western NY (UTM 17 territory) the grid scale error is < 0.3% in area.

suppressPackageStartupMessages({
  library(terra)
  library(jsonlite)
  library(parallel)
})

# --- settings ------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
steps <- intersect(args, c("area", "test"))
if (!length(steps)) stop("usage: Rscript R_Code_Analysis/GHG_Upscale_Area.R [area] [test]")

script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
ROOT      <- normalizePath(file.path(script_dir, ".."))
PROD      <- normalizePath(Sys.getenv("PROD_ROOT", file.path(ROOT, "..", "NYS_Wetlands_Prod")))
VERSION   <- Sys.getenv("PROD_VERSION", "p027_focal_bin_p21")
PRED_SET  <- Sys.getenv("PRED_SET", file.path(PROD, "Data/HUC_DL_Predictions_Prod", VERSION, "ensemble_cal"))
OUT       <- Sys.getenv("UPSCALE_DIR", file.path(ROOT, "Data/Upscale"))
NCORES    <- as.integer(Sys.getenv("NCORES", "8"))
TMP       <- Sys.getenv("UPSCALE_TMP", file.path(tempdir(), "upscale_area"))
HUC_LIMIT <- as.integer(Sys.getenv("HUC_LIMIT", "0"))

ECO_GPKG  <- file.path(ROOT, "Data/Ecoregions/NY_ECO_L3_6347.gpkg")
NWI_GPKG  <- file.path(PROD, "Data/NWI/NY_NWI_6347.gpkg")
NWI_LAYER <- "NY_Wetlands"
HUC_GPKG  <- file.path(PROD, "Data/NY_HUCS/NY_Cluster_Zones_250_CROP_NAomit_6347.gpkg")
PATCH_DIR <- file.path(PROD, "Data/Training_Data/R_Patches_Prod")
TEST_CSV  <- file.path(PROD, "Models", VERSION, "binary", "test_errors_patches.csv")
GRID_CRS  <- "EPSG:6347"

if (!nzchar(tryCatch(suppressWarnings(crs(GRID_CRS)), error = function(e) "")))
  stop("PROJ cannot resolve ", GRID_CRS, ": unset PROJ_LIB / PROJ_DATA")
stopifnot(dir.exists(PRED_SET), file.exists(ECO_GPKG), file.exists(NWI_GPKG), file.exists(HUC_GPKG))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(TMP, showWarnings = FALSE, recursive = TRUE)

NWI_LV   <- c("none", "other", "water", "estuarine_water", "pond", "estuarine_wet", "fsw", "emw")
NWI_CODE <- c("Other" = 1L,
              "Lake" = 2L, "Riverine" = 2L,
              "Estuarine and Marine Deepwater" = 3L,
              "Freshwater Pond" = 4L,
              "Estuarine and Marine Wetland" = 5L,
              "Freshwater Forested/Shrub Wetland" = 6L,
              "Freshwater Emergent Wetland" = 7L)
N_NWI    <- length(NWI_LV)
LABEL_LV <- c("WET", "UPL", "ignored")      # MOD_CLASS 0-2 -> WET, 3 -> UPL, NaN -> ignored
N_PBIN   <- 21L                             # 0..19 probability bins, 20 = unmapped
PBIN_LV  <- c(as.character(0:19), "unmapped")

ECO <- vect(ECO_GPKG)
if (!same.crs(ECO, GRID_CRS)) ECO <- project(ECO, GRID_CRS)
ECO$code <- as.integer(ECO$US_L3CODE)
ECO_IDX  <- setNames(seq_len(nrow(ECO)), ECO$code)   # raster value 1..9, 0 = no ecoregion
ECO_LV   <- c(0L, ECO$code)
N_ECO    <- length(ECO_LV)
ECO$idx  <- unname(ECO_IDX[as.character(ECO$code)])
ECO      <- ECO[, "idx"]

log_msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), sprintf(...), "\n")

# --- helpers -------------------------------------------------------------------

pred_files <- function() {
  f <- list.files(PRED_SET, pattern = "^DLpred_binary_cluster_[0-9]+_huc_[0-9]{12}_probs\\.tif$", full.names = TRUE)
  h <- sub(".*_huc_([0-9]{12})_probs\\.tif$", "\\1", f)
  if (anyDuplicated(h)) stop("duplicate HUC12 probability rasters in ", PRED_SET)
  setNames(f, h)
}

huc_polygons <- function() {
  v <- vect(HUC_GPKG)
  v <- aggregate(v, by = "huc12", dissolve = TRUE)    # a few HUC12s are stored in parts
  v[, "huc12"]
}

nwi_in <- function(e) {
  v <- vect(NWI_GPKG, layer = NWI_LAYER, extent = e)
  if (!nrow(v)) return(NULL)
  code <- unname(NWI_CODE[v$WETLAND_TYPE])
  if (anyNA(code)) stop("unmapped NWI WETLAND_TYPE: ", paste(unique(v$WETLAND_TYPE[is.na(code)]), collapse = ", "))
  v$code <- code
  v[, "code"]
}

eco_in <- function(e) {
  v <- crop(ECO, e)
  if (!nrow(v)) NULL else v
}

burn <- function(v, tpl, field, fun = NULL, filename = "") {
  wopt <- list(datatype = "INT1U")
  if (is.null(v)) return(init(tpl, 0, filename = filename, wopt = wopt))
  if (is.null(fun)) rasterize(v, tpl, field = field, background = 0, filename = filename, wopt = wopt)
  else rasterize(v, tpl, field = field, fun = fun, background = 0, filename = filename, wopt = wopt)
}

pbin_of <- function(p) {
  b <- floor(p * 20)
  b[b > 19] <- 19L
  b[b < 0] <- 0L
  b[is.na(p)] <- 20L
  b
}

# Accumulate pixel counts and sum(P) by integer code (0-based) into a list.
accumulate <- function(acc, code, p) {
  acc$n <- acc$n + tabulate(code + 1L, nbins = length(acc$n))
  ok <- !is.na(p)
  if (any(ok)) {
    s <- rowsum(p[ok], code[ok], reorder = FALSE)
    i <- as.integer(rownames(s)) + 1L
    acc$s[i] <- acc$s[i] + s[, 1]
  }
  acc
}

write_atomic <- function(df, path) {
  tmp <- paste0(path, ".part")
  write.csv(df, tmp, row.names = FALSE, quote = FALSE)
  file.rename(tmp, path)
}

merge_meta <- function(step, info) {
  p <- file.path(OUT, "upscale_area_meta.json")
  m <- if (file.exists(p)) fromJSON(p, simplifyVector = FALSE) else list()
  m$inputs <- list(version = VERSION, pred_set = PRED_SET, ecoregions = ECO_GPKG, nwi = NWI_GPKG,
                   nwi_layer = NWI_LAYER, huc12 = HUC_GPKG, grid_crs = GRID_CRS,
                   nwi_codes = as.list(NWI_CODE), nwi_levels = NWI_LV, eco_levels = ECO_LV,
                   pbin = "floor(20 * P(WET)), capped at 19; 'unmapped' = NaN")
  m[[step]] <- c(info, list(created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S")))
  write(toJSON(m, auto_unbox = TRUE, pretty = TRUE, null = "null"), p)
}

# --- step: area ----------------------------------------------------------------

area_one_huc <- function(h, f, hpoly) {
  m <- rast(f)[[1]]                                   # band 1: calibrated P(WET)
  e <- intersect(align(ext(hpoly), m, snap = "out"), ext(m))
  tpl <- rast(e, crs = crs(m), resolution = res(m))
  r0 <- rowFromY(m, ymax(e) - res(m)[2] / 2)
  c0 <- colFromX(m, xmin(e) + res(m)[1] / 2)
  nr <- nrow(tpl)
  nc <- ncol(tpl)

  tf <- file.path(TMP, paste0(h, c("_huc.tif", "_nwi.tif", "_eco.tif")))
  on.exit(unlink(tf), add = TRUE)
  inh <- burn(hpoly, tpl, field = 1, filename = tf[1])
  nwi <- burn(nwi_in(e), tpl, field = "code", fun = "max", filename = tf[2])
  eco <- burn(eco_in(e), tpl, field = "idx", filename = tf[3])

  nb <- N_ECO * N_NWI * N_PBIN
  acc <- list(n = numeric(nb), s = numeric(nb))
  stk <- c(inh, nwi, eco)
  readStart(m); readStart(stk)
  on.exit({ readStop(m); readStop(stk) }, add = TRUE)
  step_rows <- max(1L, floor(2e7 / nc))
  for (rb in seq(1L, nr, by = step_rows)) {
    n <- min(step_rows, nr - rb + 1L)
    pv <- readValues(m, row = r0 + rb - 1L, nrows = n, col = c0, ncols = nc)
    sv <- readValues(stk, row = rb, nrows = n, mat = TRUE)
    keep <- sv[, 1] == 1
    p <- pv[keep]
    code <- (sv[keep, 3] * N_NWI + sv[keep, 2]) * N_PBIN + pbin_of(p)
    acc <- accumulate(acc, code, p)
  }
  g <- expand.grid(pbin = 0:(N_PBIN - 1L), nwi = 0:(N_NWI - 1L), eco = 0:(N_ECO - 1L))   # code + 1 order
  out <- data.frame(huc12 = h, eco = ECO_LV[g$eco + 1], nwi = NWI_LV[g$nwi + 1],
                    pbin = PBIN_LV[g$pbin + 1], n_px = acc$n, sum_p = round(acc$s, 3))
  out[out$n_px > 0, ]
}

step_area <- function() {
  t0 <- Sys.time()
  files <- pred_files()
  polys <- huc_polygons()
  missing_poly <- setdiff(names(files), polys$huc12)
  if (length(missing_poly)) stop("predictions without a HUC12 polygon: ", paste(missing_poly, collapse = ", "))
  hucs <- names(files)
  if (HUC_LIMIT > 0) hucs <- head(hucs, HUC_LIMIT)
  cache <- file.path(OUT, "cache", "area_huc12")
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  todo <- hucs[!file.exists(file.path(cache, paste0(hucs, ".csv")))]
  log_msg("area: %d HUC12s mapped, %d cached, %d to do on %d cores", length(hucs),
          length(hucs) - length(todo), length(todo), NCORES)

  res <- mclapply(todo, function(h) {
    terraOptions(tempdir = TMP, progress = 0, memfrac = 0.5 / max(NCORES, 1))
    t1 <- Sys.time()
    ok <- tryCatch({
      df <- area_one_huc(h, files[[h]], polys[polys$huc12 == h])
      write_atomic(df, file.path(cache, paste0(h, ".csv")))
      TRUE
    }, error = function(err) { message("[error] ", h, ": ", conditionMessage(err)); FALSE })
    message(sprintf("  %s %s %.0f s", h, if (ok) "ok" else "FAILED", as.numeric(difftime(Sys.time(), t1, units = "secs"))))
    ok
  }, mc.cores = NCORES, mc.preschedule = FALSE)
  failed <- todo[!vapply(res, isTRUE, logical(1))]

  done <- hucs[file.exists(file.path(cache, paste0(hucs, ".csv")))]
  all <- do.call(rbind, lapply(done, function(h)
    read.csv(file.path(cache, paste0(h, ".csv")), colClasses = c(huc12 = "character", pbin = "character"))))
  write_atomic(all, file.path(OUT, "area_eco_huc12.csv"))
  merge_meta("area", list(n_huc12_mapped = length(files), n_huc12_done = length(done),
                          failed = as.list(failed), huc_limit = HUC_LIMIT,
                          minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
                          prov = as.list(metags(rast(files[[1]])))))
  log_msg("area: wrote area_eco_huc12.csv (%d HUC12s, %d failed)", length(done), length(failed))
  if (length(failed)) quit(status = 1)
}

# --- step: test ----------------------------------------------------------------

step_test <- function() {
  t0 <- Sys.time()
  stopifnot(file.exists(TEST_CSV))
  pat <- read.csv(TEST_CSV, colClasses = c(huc12 = "character"))[, c("patch", "huc12")]
  files <- pred_files()
  miss <- setdiff(unique(pat$huc12), names(files))
  if (length(miss)) stop("test HUC12s without a probability raster: ", paste(miss, collapse = ", "))
  log_msg("test: %d patches in %d HUC12s", nrow(pat), length(unique(pat$huc12)))

  nb <- 3L * N_ECO * N_NWI * N_PBIN
  g <- expand.grid(pbin = 0:(N_PBIN - 1L), nwi = 0:(N_NWI - 1L), eco = 0:(N_ECO - 1L), label = 0:2)
  rows <- lapply(seq_len(nrow(pat)), function(i) {
    p <- rast(file.path(PATCH_DIR, pat$patch[i]))
    if (!"MOD_CLASS" %in% names(p)) stop(pat$patch[i], " has no MOD_CLASS band")
    lab <- p[["MOD_CLASS"]]
    m <- crop(rast(files[[pat$huc12[i]]])[[1]], lab, snap = "near")
    if (!compareGeom(m, lab, stopOnError = FALSE)) m <- resample(m, lab, method = "near")
    e <- ext(lab)
    nwi <- burn(nwi_in(e), lab, field = "code", fun = "max")
    eco <- burn(eco_in(e), lab, field = "idx")
    lv <- values(lab)[, 1]
    lv <- ifelse(is.na(lv), 2L, ifelse(round(lv) <= 2, 0L, 1L))
    pv <- values(m)[, 1]
    code <- ((lv * N_ECO + values(eco)[, 1]) * N_NWI + values(nwi)[, 1]) * N_PBIN + pbin_of(pv)
    acc <- accumulate(list(n = numeric(nb), s = numeric(nb)), code, pv)
    d <- data.frame(patch = pat$patch[i], huc12 = pat$huc12[i], label = LABEL_LV[g$label + 1],
                    eco = ECO_LV[g$eco + 1], nwi = NWI_LV[g$nwi + 1], pbin = PBIN_LV[g$pbin + 1],
                    n_px = acc$n, sum_p = round(acc$s, 3))
    d[d$n_px > 0, ]
  })
  out <- do.call(rbind, rows)
  write_atomic(out, file.path(OUT, "test_eco_patch.csv"))
  merge_meta("test", list(n_patches = nrow(pat), n_huc12 = length(unique(pat$huc12)), patch_list = TEST_CSV,
                          minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)))
  log_msg("test: wrote test_eco_patch.csv (%d rows)", nrow(out))
}

# --- run -----------------------------------------------------------------------

if ("test" %in% steps) step_test()
if ("area" %in% steps) step_area()
