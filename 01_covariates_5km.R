#==============================================================================
#  Ethiopia 5-km covariate pipeline, 2000-2030  (R)
#  Everything runs in memory: nothing is saved on your computer. Each chunk has
#  its own switch at the top: TRUE = download from the source + resample to the
#  5-km template; FALSE = download the ready 5-km files from Zenodo (record 24542787).
#  Run the chunks in order: 1, 2, 3, 4, 5, 6, 7, 8, 9.
#==============================================================================

# 0. Packages: installs what is missing (CRAN + R-INLA), then loads the basics.
#    rgee is needed only when has_gee_account = TRUE (ERA5, NDVI); the chunks load it then.
cran_pkgs <- c("terra", "geodata", "sf", "jsonlite", "httr", "curl", "ncdf4", "tibble",
               "dplyr", "tidyr", "Matrix", "fmesher", "car", "ranger", "glmnet", "lightgbm",
               "mgcv", "quadprog", "spdep", "malariaAtlas", "reticulate")
missing_pkgs <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) install.packages(missing_pkgs)
if (!requireNamespace("INLA", quietly = TRUE))
  install.packages("INLA", repos = c(getOption("repos"),
                                     INLA = "https://inla.r-inla-download.org/R/stable"), dep = TRUE)
suppressPackageStartupMessages({ library(terra); library(dplyr) })

# =============================================================================
#  1.  NATIONAL BOUNDARY + 5-KM TEMPLATE GRID  (in memory)
# =============================================================================

suppressPackageStartupMessages({ library(terra); library(geodata) })

# Template definition (change these for another study area)
TARGET_CRS    <- "EPSG:32637"            # UTM zone 37N (Ethiopia)
TARGET_NCOLS  <- 331L
TARGET_NROWS  <- 253L
TARGET_XMIN   <- -162391.9786681012483314
TARGET_YMAX   <-  1641505.3530427936930209
TARGET_RES_X  <-  4995.363906830845
TARGET_RES_Y  <-  5003.212961983650
TARGET_NODATA <-  4294967295             # NoData to use if you export (writeRaster NAflag, INT4U)
area          <- "ETH"                   # ISO3 code of the study area

# National boundary (downloaded to a temporary folder)
cat("Loading national boundary...\n")
national_boundary <- geodata::gadm(area, level = 0, path = tempdir())
if (is.null(national_boundary) || nrow(national_boundary) == 0)
  stop("National boundary could not be loaded (geodata server may be down - try again later).")
utm_z <- terra::project(national_boundary, TARGET_CRS)
cat("Boundary loaded and projected.\n")

# Build the 5-km template (in memory)
xmax <- TARGET_XMIN + TARGET_NCOLS * TARGET_RES_X
ymin <- TARGET_YMAX - TARGET_NROWS * TARGET_RES_Y
template_5km <- terra::rast(xmin = TARGET_XMIN, xmax = xmax,
                            ymin = ymin,        ymax = TARGET_YMAX,
                            ncols = TARGET_NCOLS, nrows = TARGET_NROWS,
                            crs = TARGET_CRS)
terra::values(template_5km) <- 1
template_5km <- terra::crop(template_5km, utm_z, snap = "out")
template_5km <- terra::mask(template_5km, utm_z)
names(template_5km) <- "template_5km"

# Checks against the template definition
r        <- terra::res(template_5km)
ext      <- terra::ext(template_5km)
crs_info <- terra::crs(template_5km, describe = TRUE)
checks <- c(
  width    = ncol(template_5km) == TARGET_NCOLS,
  height   = nrow(template_5km) == TARGET_NROWS,
  origin_x = abs(ext$xmin - TARGET_XMIN)  < 1e-6,
  origin_y = abs(ext$ymax - TARGET_YMAX)  < 1e-6,
  pixel_x  = abs(r[1]     - TARGET_RES_X) < 1e-6,
  pixel_y  = abs(r[2]     - TARGET_RES_Y) < 1e-6,
  crs      = identical(paste0(crs_info$authority, ":", crs_info$code), TARGET_CRS))
names(checks) <- sub("\\..*$", "", names(checks))
print(checks)
if (!all(checks))
  stop("Template check failed: ", paste(names(checks)[!checks], collapse = ", "))
rm(r, ext, crs_info, xmax, ymin)

cat(sprintf("Template OK: %d x %d | %s | %d land cells | in memory\n",
            nrow(template_5km), ncol(template_5km), TARGET_CRS,
            as.integer(terra::global(!is.na(template_5km), "sum")[1, 1])))

terra::plot(template_5km, main = "5-km template", legend = FALSE)
terra::plot(utm_z, add = TRUE, border = "black")


#==============================================================================
# 2. ERA5 COVARIATES (22 variables), Ethiopia 5 km, 2000-2030 
#==============================================================================

# SETTINGS (the only part a user changes)

has_gee_account <- TRUE
gee_project     <- "ee-bayuhasmamaw"   #"insert-project-id-starting-with-ee-"   # <- paste YOUR project id, e.g. "ee-yourname"

hist_years       <- 2000:2025
forecast_years   <- 2026:2030
zenodo_record_id <- "24542787"
ERA5_seed        <- 20260829
ERA5_keep_temp   <- TRUE    # TRUE: keep temp files until R closes (a re-run skips finished downloads)

if (!exists("template_5km")) stop("template_5km not in memory - run Chunk 1 first.")
if (!exists("national_boundary") && !exists("natinal_boundary"))
  stop("national boundary not in memory - run Chunk 1 first.")
if (terra::ncell(template_5km) == 0) stop("template_5km has zero cells.")

suppressPackageStartupMessages({ library(terra); library(dplyr); library(Matrix) })
`%||%` <- function(a, b) if (is.null(a)) b else a
options(timeout = max(3600, getOption("timeout")))   # large files: up to 1 h each
set.seed(ERA5_seed)
tmpl <- template_5km

# route: TRUE -> GEE download + resample ; FALSE -> skip GEE, download from Zenodo
use_gee <- isTRUE(has_gee_account)
if (use_gee && (!nzchar(gee_project) || grepl("insert", gee_project)))
  stop("has_gee_account = TRUE: paste your GEE project id in gee_project ",
       "(e.g. \"ee-yourname\"), or set has_gee_account <- FALSE to use Zenodo.")
cat("[ERA5] route:", if (use_gee) paste0("GEE download + resample to 5 km (project ", gee_project, ")")
    else "Zenodo download (ready 5-km files)", "\n")

# working folders: temporary (deleted when R closes; no path on your computer)
work_dir <- file.path(tempdir(), "ERA5_pipeline")
dirs <- list(native = file.path(work_dir, "1_native_annual"),   # GEE downloads
             res5km = file.path(work_dir, "2_annual_5km"),      # 2000-2025 on 5 km
             out    = file.path(work_dir, "3_final"),           # forecasts 2026-2030
             zip    = file.path(work_dir, "zenodo"),            # Zenodo zips
             logs   = file.path(work_dir, "logs"))
invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))

#   VARIABLE TABLE + HELPER FUNCTIONS

LAND <- "ECMWF/ERA5_LAND/MONTHLY_AGGR"   # ~11 km
ERA5 <- "ECMWF/ERA5/HOURLY"              # ~28 km
vt <- tibble::tribble(
  ~variable,                            ~collection, ~band,                                   ~agg,   ~mult, ~add,
  "2m_temperature",                     LAND, "temperature_2m",                          "mean", 1,     -273.15,
  "2m_dewpoint_temperature",            LAND, "dewpoint_temperature_2m",                 "mean", 1,     -273.15,
  "skin_temperature",                   LAND, "skin_temperature",                        "mean", 1,     -273.15,
  "surface_pressure",                   LAND, "surface_pressure",                        "mean", 0.01,  0,
  "volumetric_soil_water_layer_1",      LAND, "volumetric_soil_water_layer_1",           "mean", 1,     0,
  "volumetric_soil_water_layer_2",      LAND, "volumetric_soil_water_layer_2",           "mean", 1,     0,
  "volumetric_soil_water_layer_3",      LAND, "volumetric_soil_water_layer_3",           "mean", 1,     0,
  "volumetric_soil_water_layer_4",      LAND, "volumetric_soil_water_layer_4",           "mean", 1,     0,
  "leaf_area_index_high_vegetation",    LAND, "leaf_area_index_high_vegetation",         "mean", 1,     0,
  "leaf_area_index_low_vegetation",     LAND, "leaf_area_index_low_vegetation",          "mean", 1,     0,
  "total_precipitation",                LAND, "total_precipitation_sum",                 "sum",  1000,  0,
  "total_evaporation",                  LAND, "total_evaporation_sum",                   "sum",  1000,  0,
  "potential_evaporation",              LAND, "potential_evaporation_sum",               "sum",  1000,  0,
  "runoff",                             LAND, "runoff_sum",                              "sum",  1000,  0,
  "sub_surface_runoff",                 LAND, "sub_surface_runoff_sum",                  "sum",  1000,  0,
  "surface_solar_radiation_downwards",  LAND, "surface_solar_radiation_downwards_sum",   "sum",  1e-6,  0,
  "surface_net_solar_radiation",        LAND, "surface_net_solar_radiation_sum",         "sum",  1e-6,  0,
  "10m_u_component_of_wind",            ERA5, "u_component_of_wind_10m",                 "mean", 1,     0,
  "10m_v_component_of_wind",            ERA5, "v_component_of_wind_10m",                 "mean", 1,     0,
  "boundary_layer_height",              ERA5, "boundary_layer_height",                   "mean", 1,     0,
  "total_cloud_cover",                  ERA5, "total_cloud_cover",                       "mean", 1,     0,
  "total_column_water_vapour",          ERA5, "total_column_water_vapour",               "mean", 1,     0)
vt$scale_m <- ifelse(vt$collection == LAND, 11132, 27830)   # native pixel size (m)

# physical limits (applied after resampling and after forecasting)
limits <- list(total_precipitation = c(0, NA), runoff = c(0, NA), sub_surface_runoff = c(0, NA),
               surface_solar_radiation_downwards = c(0, NA), surface_net_solar_radiation = c(0, NA),
               volumetric_soil_water_layer_1 = c(0, 1), volumetric_soil_water_layer_2 = c(0, 1),
               volumetric_soil_water_layer_3 = c(0, 1), volumetric_soil_water_layer_4 = c(0, 1),
               total_cloud_cover = c(0, 1), boundary_layer_height = c(0, NA),
               total_column_water_vapour = c(0, NA),
               leaf_area_index_high_vegetation = c(0, NA), leaf_area_index_low_vegetation = c(0, NA))
# plausible national means (the script stops if a step produced wrong values)
plausible <- list(total_precipitation = c(200, 4000), total_evaporation = c(-3000, 3000),
                  potential_evaporation = c(-6000, 0), runoff = c(0, 3000), sub_surface_runoff = c(0, 2000),
                  surface_solar_radiation_downwards = c(3000, 10000), surface_net_solar_radiation = c(2000, 9000),
                  `2m_temperature` = c(5, 40), `2m_dewpoint_temperature` = c(-10, 30), skin_temperature = c(-10, 50),
                  surface_pressure = c(600, 1050), total_cloud_cover = c(0, 1), boundary_layer_height = c(50, 3000),
                  total_column_water_vapour = c(1, 80), `10m_u_component_of_wind` = c(-20, 20),
                  `10m_v_component_of_wind` = c(-20, 20))

name_mean <- function(v, yr)    sprintf("ETH_%s_%d.tif", v, yr)
name_unc  <- function(v, yr, b) sprintf("ETH_%s_%d_%s.tif", v, yr, b)     # b = lower95 / upper95
year_of   <- function(f) {                                                # last 19xx/20xx in a name
  m <- regmatches(basename(f), gregexpr("(19|20)\\d{2}", basename(f)))
  vapply(m, function(v) if (length(v)) as.integer(v[length(v)]) else NA_integer_, integer(1))
}
in_mem <- function(r) {                                                   # read into RAM
  if (exists("toMemory", where = asNamespace("terra"), inherits = FALSE)) terra::toMemory(r)
  else r + 0
}
clamp_lim <- function(r, v) {
  l <- limits[[v]]; if (is.null(l)) return(r)
  if (!is.na(l[1]) && grepl("leaf_area_index", v)) r[r < l[1]] <- NA     # LAI fill values -> NoData
  clamp(r, lower = ifelse(is.na(l[1]), -Inf, l[1]),
        upper = ifelse(is.na(l[2]),  Inf, l[2]), values = TRUE)
}
write_tif <- function(r, f) {
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(f, ".tmp.tif")
  writeRaster(r, tmp, overwrite = TRUE, datatype = "FLT4S", NAflag = -9999,
              gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3"))
  if (file.exists(f)) file.remove(f)
  file.rename(tmp, f)
}
readable <- function(f) isTRUE(tryCatch({ v <- values(rast(f)); any(is.finite(v)) },
                                        error = function(e) FALSE))
to_template <- function(r) {
  if (!terra::compareGeom(r, tmpl, stopOnError = FALSE)) {
    message("  geometry differs -> resampling to template")
    r <- terra::mask(terra::project(r, tmpl, method = "bilinear"), tmpl)
  }
  r
}
# start Earth Engine (GEE route only)
if (use_gee) {
  reticulate::py_require(c("earthengine-api", "numpy"))
  suppressPackageStartupMessages(library(rgee))
  ee <- reticulate::import("ee")
  tryCatch(ee$Initialize(project = gee_project), error = function(e) {
    ee$Authenticate(auth_mode = "localhost"); ee$Initialize(project = gee_project)
  })
}
if (use_gee) {
  #   WITH GEE ACCOUNT: DOWNLOAD (native resolution, lon/lat)
  # Earth Engine needs lon/lat degrees (EPSG:4326); +0.5 degree buffer for edge cells
  e4326  <- ext(project(as.polygons(ext(tmpl), crs = crs(tmpl)), "EPSG:4326"))
  region <- ee$Geometry$Rectangle(c(e4326$xmin - 0.5, e4326$ymin - 0.5,
                                    e4326$xmax + 0.5, e4326$ymax + 0.5))
  annual_image <- function(spec, yr) {
    s <- ee$Date$fromYMD(as.integer(yr), 1L, 1L); e <- s$advance(1L, "year")
    col <- ee$ImageCollection(spec$collection)$select(spec$band)
    if (spec$agg == "sum") {
      img <- col$filterDate(s, e)$sum()                              # sum of 12 monthly totals
    } else {
      months <- ee$List$sequence(0L, 11L)                            # day-weighted annual mean
      mm <- ee$ImageCollection$fromImages(months$map(ee_utils_pyfunc(function(m) {
        ms <- s$advance(m, "month"); me <- ms$advance(1L, "month")
        col$filterDate(ms, me)$mean()$multiply(me$difference(ms, "day"))
      })))
      img <- mm$sum()$divide(e$difference(s, "day"))
    }
    img$multiply(spec$mult)$add(spec$add)$rename(spec$variable)$toFloat()
  }
  for (i in seq_len(nrow(vt))) {
    spec <- vt[i, ]; v <- spec$variable
    vdir <- file.path(dirs$native, v); dir.create(vdir, showWarnings = FALSE)
    for (yr in hist_years) {
      f <- file.path(vdir, sprintf("%s_%d_native.tif", v, yr))
      if (file.exists(f) && readable(f)) next
      ok <- FALSE
      for (attempt in 1:3) {
        url <- tryCatch(annual_image(spec, yr)$getDownloadURL(list(
          region = region, scale = spec$scale_m, crs = "EPSG:4326", format = "GEO_TIFF")),
          error = function(e) { message("  GEE error: ", conditionMessage(e)); NULL })
        if (!is.null(url)) {
          try(download.file(url, f, mode = "wb", quiet = TRUE), silent = TRUE)
          if (file.exists(f) && readable(f)) { ok <- TRUE; break }
        }
        if (file.exists(f)) file.remove(f)
        Sys.sleep(5 * attempt)
      }
      cat(sprintf("%-36s %d %s\n", v, yr, if (ok) "downloaded" else "FAILED (re-run)"))
    }
  }
  #   WITH GEE ACCOUNT: RESAMPLE TO THE 5-KM TEMPLATE + CHECKS
  for (v in vt$variable) {
    nat  <- file.path(dirs$native, v, sprintf("%s_%d_native.tif", v, hist_years))
    miss <- hist_years[!file.exists(nat)]
    if (length(miss)) stop(v, ": native files missing for ", paste(miss, collapse = ", "),
                           " - run the chunk again (finished years are kept)")
    vdir <- file.path(dirs$res5km, v); dir.create(vdir, showWarnings = FALSE)
    for (k in seq_along(hist_years)) {
      f5 <- file.path(vdir, name_mean(v, hist_years[k]))
      if (!file.exists(f5)) {
        r <- mask(project(rast(nat[k]), tmpl, method = "bilinear"), tmpl)
        r <- clamp_lim(r, v); names(r) <- paste0(v, "_", hist_years[k])
        write_tif(r, f5)
      }
    }
    gm <- global(rast(file.path(vdir, name_mean(v, hist_years))), "mean", na.rm = TRUE)[, 1]
    rg <- plausible[[v]]
    if (!is.null(rg) && (mean(gm) < rg[1] || mean(gm) > rg[2]))
      stop(sprintf("%s: national mean %.2f outside [%g, %g]", v, mean(gm), rg[1], rg[2]))
    cat(sprintf("%-36s 5 km OK, national mean %.3f\n", v, mean(gm)))
  }
  
} else {

  # WITHOUT GEE ACCOUNT: DOWNLOAD READY 5-KM FILES FROM ZENODO
  #           HISTORICAL 2000-2025 ONLY (already on the 5-km grid -> no resampling)
  #           2026-2030 is NOT taken from Zenodo; it is forecast below
  
  # use the record you released (24542787); do NOT jump to "latest"
  rec_id    <- zenodo_record_id
  rec       <- jsonlite::fromJSON(sprintf("https://zenodo.org/api/records/%s", rec_id),
                                  simplifyVector = FALSE)
  rec_files <- vapply(rec$files, function(f) f$key, character(1))
  rec_sizes <- setNames(vapply(rec$files, function(f) as.numeric(f$size %||% NA), numeric(1)), rec_files)
  message("Zenodo record: ", rec_id, " | ", length(rec_files), " files")
  
  # a zip is usable only if it is complete (size as on Zenodo) and opens
  zip_ok <- function(f, size) {
    file.exists(f) && file.size(f) > 0 &&
      (is.na(size) || file.size(f) == size) &&
      !inherits(try(utils::unzip(f, list = TRUE), silent = TRUE), "try-error")
  }
  # download with retries; a broken or partial file is deleted, never reused
  zenodo_download <- function(zname, dest, tries = 3) {
    size <- rec_sizes[[zname]]
    if (zip_ok(dest, size)) return(invisible(dest))
    unlink(dest)
    url  <- sprintf("https://zenodo.org/records/%s/files/%s?download=1", rec_id, zname)
    part <- paste0(dest, ".part")
    for (i in seq_len(tries)) {
      message(sprintf("Downloading %s (%.0f MB), attempt %d", zname, size / 1e6, i))
      res <- tryCatch(utils::download.file(url, part, mode = "wb", quiet = TRUE, method = "libcurl"),
                      error = function(e) { message("  ", conditionMessage(e)); 1L },
                      warning = function(w) { message("  ", conditionMessage(w)); 1L })
      if (identical(as.integer(res), 0L) && zip_ok(part, size)) {
        file.rename(part, dest); return(invisible(dest))
      }
      message(sprintf("  incomplete download (%.0f of %.0f MB) - retrying",
                      if (file.exists(part)) file.size(part) / 1e6 else 0, size / 1e6))
      unlink(part); Sys.sleep(10 * i)
    }
    stop("Could not download ", zname, " from Zenodo after ", tries, " attempts. ",
         "Check the internet connection and run the chunk again.")
  }
  
  for (v in vt$variable) {                                        # ERA5 only (22)
    # flexible match: <variable>_5km_v<any version>.zip, any case (v1.0.0, V1.0.0, v1.1.0)
    pat   <- paste0("^", gsub("([.])", "\\\\\\1", v), "_5km_v[0-9.]+\\.zip$")
    zname <- rec_files[grepl(pat, rec_files, ignore.case = TRUE)]
    if (!length(zname)) { cat(sprintf("%-36s NOT FOUND on Zenodo\n", v)); next }
    zname     <- sort(zname, decreasing = TRUE)[1]
    local_zip <- file.path(dirs$zip, zname)
    zenodo_download(zname, local_zip)
    
    # historical mean files only: 2000-2025, not lower/upper/sd/uncertainty
    ent  <- utils::unzip(local_zip, list = TRUE)$Name
    ent  <- ent[grepl("\\.tif$", ent, ignore.case = TRUE) &
                  !grepl("lower|upper|_sd|uncert|_ci", ent, ignore.case = TRUE)]
    if (any(grepl("(^|/)mean/", ent, ignore.case = TRUE)))        # prefer mean/ folder if present
      ent <- ent[grepl("(^|/)mean/", ent, ignore.case = TRUE)]
    yrs  <- year_of(ent)
    ok   <- !is.na(yrs) & yrs %in% hist_years & !duplicated(yrs)
    keep <- ent[ok]
    if (!length(keep)) {
      cat(sprintf("%-36s no 2000-2025 tif inside %s. First entries:\n", v, zname))
      print(head(utils::unzip(local_zip, list = TRUE)$Name, 10)); next
    }
    
    tmp  <- tempfile(); utils::unzip(local_zip, files = keep, exdir = tmp)
    vdir <- file.path(dirs$res5km, v); dir.create(vdir, recursive = TRUE, showWarnings = FALSE)
    for (e in keep) {
      r <- terra::rast(file.path(tmp, e))
      r <- terra::mask(to_template(r), tmpl)        # same grid + same land mask as template
      names(r) <- paste0(v, "_", year_of(e))
      write_tif(r, file.path(vdir, name_mean(v, year_of(e))))
    }
    unlink(tmp, recursive = TRUE)
    
    n_ok <- sum(file.exists(file.path(vdir, name_mean(v, hist_years))))
    cat(sprintf("%-36s %2d / %d historical years from Zenodo\n", v, n_ok, length(hist_years)))
  }
}

# Fill the few missing land cells (lakes / border)
read_safe <- function(f, tries = 5) {            # retry if Windows/OneDrive locks the file
  for (i in seq_len(tries)) {
    r <- tryCatch({ x <- terra::rast(f); x + 0 }, error = function(e) NULL)  # read into memory
    if (!is.null(r)) return(r)
    Sys.sleep(3 * i)
  }
  stop("Cannot read ", f, " - close other programs and re-run")
}
fill_gaps <- function(r, max_iter = 10) {
  for (i in seq_len(max_iter)) {
    if (terra::global(!is.na(tmpl) & is.na(r), "sum", na.rm = TRUE)[1, 1] == 0) break
    r <- terra::focal(r, w = 3, fun = "mean", na.policy = "only", na.rm = TRUE)
  }
  terra::mask(r, tmpl)
}
for (v in vt$variable) {
  n_fixed <- 0
  for (yr in hist_years) {
    f <- file.path(dirs$res5km, v, name_mean(v, yr))
    if (!file.exists(f)) next
    r <- read_safe(f)
    if (terra::global(!is.na(tmpl) & is.na(r), "sum", na.rm = TRUE)[1, 1] == 0) next
    r <- clamp_lim(fill_gaps(r), v) + 0; names(r) <- paste0(v, "_", yr)
    write_tif(r, f); n_fixed <- n_fixed + 1
  }
  cat(sprintf("%-36s %2d years gap-filled\n", v, n_fixed))
}

# FORECAST 2026-2030

miss_hist <- vt$variable[!vapply(vt$variable, function(v)
  all(file.exists(file.path(dirs$res5km, v, name_mean(v, hist_years)))), logical(1))]
if (length(miss_hist))
  stop("Missing 2000-2025 files for: ", paste(miss_hist, collapse = ", "),
       " - run the chunk again before forecasting")

forecast_var <- function(stack) {
  library(INLA); library(fmesher)
  t0 <- stack[[1]]; cells <- which(complete.cases(values(stack)))
  xy <- xyFromCell(t0, cells); Y <- values(stack)[cells, , drop = FALSE]
  mu <- mean(Y); sdv <- sd(as.vector(Y)); Z <- (Y - mu) / sdv
  t_hist <- (hist_years - 2000) / 10; t_fc <- (forecast_years - 2000) / 10
  n <- length(cells)
  mesh <- fm_mesh_2d_inla(loc = xy, max.edge = c(80000, 200000),
                          cutoff = 20000, offset = c(150000, 250000))
  spde_u <- inla.spde2.pcmatern(mesh, alpha = 2, prior.range = c(50000, 0.5),
                                prior.sigma = c(1, 0.01), constr = TRUE)
  spde_v <- inla.spde2.pcmatern(mesh, alpha = 2, prior.range = c(50000, 0.5),
                                prior.sigma = c(0.5, 0.01), constr = TRUE)
  A1 <- inla.spde.make.A(mesh, loc = xy); t_obs <- rep(t_hist, each = n)
  A_u <- do.call(rbind, rep(list(A1), length(t_hist)))
  A_v <- Diagonal(x = t_obs) %*% A_u                     # slope field weighted by time
  stk_tr <- inla.stack(data = list(z = as.vector(Z)), A = list(A_u, A_v, 1),
                       effects = list(u = 1:spde_u$n.spde, v = 1:spde_v$n.spde,
                                      data.frame(Intercept = 1, t = t_obs)), tag = "train")
  stk_pr <- lapply(seq_along(t_fc), function(k)
    inla.stack(data = list(z = rep(NA_real_, n)), A = list(A1, A1 * t_fc[k], 1),
               effects = list(u = 1:spde_u$n.spde, v = 1:spde_v$n.spde,
                              data.frame(Intercept = 1, t = rep(t_fc[k], n))),
               tag = paste0("pred", forecast_years[k])))
  stk <- do.call(inla.stack, c(list(stk_tr), stk_pr))
  fit <- inla(z ~ -1 + Intercept + t + f(u, model = spde_u) + f(v, model = spde_v),
              family = "gaussian", data = inla.stack.data(stk),
              control.predictor = list(A = inla.stack.A(stk), compute = TRUE),
              control.inla = list(strategy = "gaussian", int.strategy = "eb"),
              verbose = FALSE)
  tau <- fit$summary.hyperpar["Precision for the Gaussian observations", "mean"]
  mk <- function(vals) { r <- rast(t0); values(r) <- NA; r[cells] <- vals * sdv + mu; r }
  out <- lapply(seq_along(forecast_years), function(k) {
    sf <- fit$summary.fitted.values[inla.stack.index(stk, paste0("pred", forecast_years[k]))$data, ]
    sd_pred <- sqrt(sf$sd^2 + 1 / tau)
    list(mean  = mk(sf$mean),
         lower = mk(sf$mean - qnorm(0.975) * sd_pred),
         upper = mk(sf$mean + qnorm(0.975) * sd_pred))
  })
  names(out) <- forecast_years
  list(fc = out, mu = mu, sd = sdv, resid_sd = sdv / sqrt(tau),
       fixed = fit$summary.fixed, hyper = fit$summary.hyperpar)
}

{
  INLA::inla.setOption(num.threads = "4:1")
  fc_rows <- list(); corr_rows <- list(); par_rows <- list()
  for (v in vt$variable) {
    cat("\n==========", v, "==========\n"); t_start <- Sys.time()
    res  <- forecast_var(rast(file.path(dirs$res5km, v, name_mean(v, hist_years))))
    vout <- file.path(dirs$out, v)
    for (yr in forecast_years) {
      f  <- res$fc[[as.character(yr)]]
      m  <- clamp_lim(f$mean, v); lo <- clamp_lim(f$lower, v); up <- clamp_lim(f$upper, v)
      write_tif(m,  file.path(vout, "mean",        name_mean(v, yr)))
      write_tif(lo, file.path(vout, "uncertainty", name_unc(v, yr, "lower95")))
      write_tif(up, file.path(vout, "uncertainty", name_unc(v, yr, "upper95")))
      fc_rows[[length(fc_rows) + 1]] <- data.frame(
        variable = v, year = yr,
        mean    = global(m,  "mean", na.rm = TRUE)[1, 1],
        lower95 = global(lo, "mean", na.rm = TRUE)[1, 1],
        upper95 = global(up, "mean", na.rm = TRUE)[1, 1])
    }
    r26 <- values(rast(file.path(vout, "mean", name_mean(v, min(forecast_years)))))
    r30 <- values(rast(file.path(vout, "mean", name_mean(v, max(forecast_years)))))
    cr  <- suppressWarnings(cor(r26, r30, use = "complete.obs"))
    corr_rows[[v]] <- data.frame(variable = v, corr_first_last = as.numeric(cr), resid_sd = res$resid_sd)
    # was: write.csv(...) to a folder -> tables kept in memory
    par_rows[[v]] <- list(
      fixed   = cbind(variable = v, parameter = rownames(res$fixed), res$fixed),
      hyper   = cbind(variable = v, parameter = rownames(res$hyper), res$hyper),
      scaling = data.frame(variable = v, pooled_mean = res$mu, pooled_sd = res$sd,
                           resid_sd = res$resid_sd))
    cat(sprintf("done | corr(%d, %d) = %.4f | residual SD = %.4f | %.1f min\n",
                min(forecast_years), max(forecast_years), as.numeric(cr), res$resid_sd,
                as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
    rm(res); gc()
  }
  ERA5_forecast_summary <- bind_rows(fc_rows)
  ERA5_forecast_checks  <- bind_rows(corr_rows)
  ERA5_forecast_params  <- list(fixed   = bind_rows(lapply(par_rows, `[[`, "fixed")),
                                hyper   = bind_rows(lapply(par_rows, `[[`, "hyper")),
                                scaling = bind_rows(lapply(par_rows, `[[`, "scaling")))
  cat("\n===== Forecast national means (lower95 < mean < upper95) =====\n")
  print(as.data.frame(ERA5_forecast_summary %>% mutate(across(where(is.numeric), ~ round(.x, 3)))))
}

# LOAD INTO MEMORY (same for both routes) -> then standardisation

all_rasters   <- list()
all_forecasts <- list(); all_forecasts_lower95 <- list(); all_forecasts_upper95 <- list()
for (v in vt$variable) {
  fh <- file.path(dirs$res5km, v, name_mean(v, hist_years))
  ff <- file.path(dirs$out, v, "mean", name_mean(v, forecast_years))
  fl <- file.path(dirs$out, v, "uncertainty", name_unc(v, forecast_years, "lower95"))
  fu <- file.path(dirs$out, v, "uncertainty", name_unc(v, forecast_years, "upper95"))
  if (all(file.exists(fh))) {
    r <- in_mem(to_template(rast(fh))); names(r) <- paste0(v, "_", hist_years)
    all_rasters[[v]] <- r
  } else warning(v, ": missing historical years")
  if (all(file.exists(ff))) {
    r <- in_mem(to_template(rast(ff))); names(r) <- paste0(v, "_", forecast_years)
    all_forecasts[[v]] <- r
    all_forecasts_lower95[[v]] <- in_mem(rast(fl)); all_forecasts_upper95[[v]] <- in_mem(rast(fu))
  } else warning(v, ": missing forecast years")
}
cat(sprintf("\nIn memory: all_rasters = %d / 22, all_forecasts = %d / 22\n",
            length(all_rasters), length(all_forecasts)))


#  STANDARDIZE ERA5 (2000-2030)
#   Inputs : all_rasters (2000-2025), all_forecasts (2026-2030)
#   Output : all_standardized[[var]] - 31 layers each
#   a) transform chosen by skewness on the 2000-2025 values: raw / log1p / sqrt
#   b) z = (transformed - mean) / SD, mean and SD pooled over ALL land pixels
#      and ALL 2000-2025 years (same rule as CHIRPS / GHSL / NDVI / MERRA-2)

years_hist <- hist_years
years_fc   <- forecast_years
has_fc <- exists("all_forecasts") && length(all_forecasts) > 0
if (!has_fc) warning("all_forecasts empty - historical only")

select_best_transform <- function(stack_hist, sample_size = 50000) {
  vals <- as.vector(values(stack_hist)); vals <- vals[is.finite(vals)]
  if (length(vals) == 0) return(list(transform = "raw", suf = "_standardized", skew_raw = NA))
  set.seed(ERA5_seed)                                   # reproducible sample
  if (length(vals) > sample_size) vals <- sample(vals, sample_size)
  skewness <- function(x) { m2 <- mean((x - mean(x))^2); m3 <- mean((x - mean(x))^3)
  if (m2 == 0) 0 else m3 / m2^1.5 }
  s_raw <- abs(skewness(vals)); can_pos <- min(vals) >= 0
  opts  <- c(raw = s_raw)
  if (can_pos) opts <- c(opts, log1p = abs(skewness(log1p(vals))), sqrt = abs(skewness(sqrt(vals))))
  best  <- names(opts)[which.min(opts)]
  if (s_raw < 0.5 || (best != "raw" && (s_raw - min(opts)) < 0.2))
    return(list(transform = "raw", suf = "_standardized", skew_raw = s_raw))
  list(transform = best, suf = paste0("_", best, "_standardized"), skew_raw = s_raw)
}

all_standardized <- list()
std_rows <- list()
for (var in names(all_rasters)) {
  cat("\n[STD]", var, "\n")
  hist_stack <- all_rasters[[var]]
  h_years    <- year_of(names(hist_stack))
  if (anyNA(h_years)) next
  h_ok <- h_years %in% years_hist
  if (!all(h_ok)) { hist_stack <- hist_stack[[which(h_ok)]]; h_years <- h_years[h_ok] }
  fc_stack <- NULL; f_years <- numeric(0)
  if (has_fc && !is.null(all_forecasts[[var]])) {
    fc_stack <- all_forecasts[[var]]
    f_years  <- year_of(names(fc_stack))
    if (anyNA(f_years)) { fc_stack <- NULL; f_years <- numeric(0) }
    else { f_ok <- f_years %in% years_fc
    if (!all(f_ok)) { fc_stack <- fc_stack[[which(f_ok)]]; f_years <- f_years[f_ok] } }
  }
  combined     <- if (!is.null(fc_stack)) c(hist_stack, fc_stack) else hist_stack
  combined_yrs <- c(h_years, f_years)
  ord <- order(combined_yrs)
  combined <- combined[[ord]]; combined_yrs <- combined_yrs[ord]
  combined_clean <- terra::ifel(is.finite(combined), combined, NA)   # Inf / NaN -> NA
  
  hist_idx <- which(combined_yrs %in% years_hist)
  if (length(hist_idx) < 2) next
  tr <- select_best_transform(combined_clean[[hist_idx]])
  chosen <- tr$transform
  if (chosen != "raw" && min(global(combined_clean, "min", na.rm = TRUE)[, 1]) < 0) {
    warning(var, ": negative values in 2000-2030 (forecast) - using raw.")
    chosen <- "raw"; tr$suf <- "_standardized"
  }
  combined_trans <- switch(chosen, log1p = log1p(combined_clean),
                           sqrt = sqrt(combined_clean), combined_clean)
  # pooled baseline mean / SD over all land pixels and all 2000-2025 years
  bv <- as.vector(values(combined_trans[[hist_idx]])); bv <- bv[is.finite(bv)]
  hist_mean <- mean(bv); hist_sd <- stats::sd(bv); rm(bv)
  if (!is.finite(hist_sd) || hist_sd == 0) next
  
  combined_std <- (combined_trans - hist_mean) / hist_sd
  # names match the covariate registry (COV_CAT), e.g. ETH_runoff_2005_log1p_standardized
  names(combined_std) <- paste0("ETH_", var, "_", combined_yrs, tr$suf)
  all_standardized[[var]] <- in_mem(combined_std)
  
  chk <- as.vector(values(combined_std[[hist_idx]])); chk <- chk[is.finite(chk)]
  std_rows[[var]] <- data.frame(variable = var, transform = chosen,
                                baseline = paste(range(years_hist), collapse = "-"),
                                mean = hist_mean, sd = hist_sd, skew_raw = tr$skew_raw,
                                check_z_mean = round(mean(chk), 4), check_z_sd = round(sd(chk), 4),
                                n_layers = nlyr(combined_std),
                                years = paste(range(combined_yrs), collapse = "-"))
  cat(sprintf("  %s: %d layers (%d-%d) transform=%s\n",
              var, nlyr(combined_std), min(combined_yrs), max(combined_yrs), chosen))
}
ERA5_std_table <- bind_rows(std_rows); rm(std_rows)
print(ERA5_std_table, row.names = FALSE)
stopifnot(all(abs(ERA5_std_table$check_z_mean) < 1e-3),
          all(abs(ERA5_std_table$check_z_sd - 1) < 1e-3),
          all(vapply(all_standardized, compareGeom, logical(1), y = tmpl, stopOnError = FALSE)))

if (!isTRUE(ERA5_keep_temp)) unlink(work_dir, recursive = TRUE)   # remove temporary files now
cat("\n[ERA5 STD] Complete:", length(all_standardized), "variables\n")
for (nm in names(all_standardized))
  cat(sprintf("  %-36s : %d layers\n", nm, nlyr(all_standardized[[nm]])))
message("ERA5 done - results are in memory (all_rasters, all_forecasts, all_standardized).")



#===============================================================================
#  3. TERRAIN (elevation + slope) - static: download  resample  transform standardise
#===============================================================================


if (!exists("template_5km")) stop("template_5km not in memory - run Chunk 1 first.")
if (!exists("national_boundary")) {
  if (exists("natinal_boundary")) national_boundary <- natinal_boundary
  else stop("national boundary not in memory - run Chunk 1 first.")
}
tmpl      <- template_5km
TER_area  <- if (exists("area") && is.character(area)) toupper(area) else "ETH"
TER_tmp   <- file.path(tempdir(), "TERRAIN")          # temporary download folder
dir.create(TER_tmp, recursive = TRUE, showWarnings = FALSE)
in_mem <- function(r) {
  if (exists("toMemory", where = asNamespace("terra"), inherits = FALSE)) terra::toMemory(r) else r + 0
}

# DIRECT DOWNLOAD (SRTM 30 arc-sec, no account) + slope at native res
elev_raw  <- geodata::elevation_30s(country = TER_area, path = TER_tmp)
bnd_buf   <- terra::buffer(national_boundary, 10000)          # 10 km buffer: valid slope at border
elev_raw  <- terra::mask(terra::crop(elev_raw, bnd_buf), bnd_buf)
slope_raw <- terra::terrain(elev_raw, v = "slope", unit = "degrees")
names(elev_raw) <- "elevation_m"; names(slope_raw) <- "slope_deg"
elev_raw <- in_mem(elev_raw); slope_raw <- in_mem(slope_raw)
cat("[TERRAIN] downloaded and slope computed (in memory)\n")

# RESAMPLE TO 5-KM TEMPLATE + fill few border cells
fill_gaps <- function(r, max_iter = 10) {
  for (i in seq_len(max_iter)) {
    if (terra::global(!is.na(tmpl) & is.na(r), "sum", na.rm = TRUE)[1, 1] == 0) break
    r <- terra::focal(r, w = 3, fun = "mean", na.policy = "only", na.rm = TRUE)
  }
  terra::mask(r, tmpl)
}
terrain_items <- setNames(list(elev_raw, slope_raw),
                          paste0(TER_area, c("_elevation", "_slope")))
terrain_5km <- list(); terrain_log <- list()
for (v in names(terrain_items)) {
  r <- terra::mask(terra::project(terrain_items[[v]], tmpl, method = "bilinear"), tmpl)
  n_gap <- terra::global(!is.na(tmpl) & is.na(r), "sum", na.rm = TRUE)[1, 1]
  r <- fill_gaps(r)
  if (grepl("_slope$", v)) r <- terra::clamp(r, lower = 0, values = TRUE)
  names(r) <- v
  terrain_5km[[v]] <- in_mem(r)                     # was: writeRaster(...) + rast(f5)
  terrain_log[[v]] <- data.frame(
    variable    = v, gap_filled = n_gap,
    geometry_ok = terra::compareGeom(terrain_5km[[v]], tmpl, stopOnError = FALSE),
    land_cells  = terra::global(!is.na(terrain_5km[[v]]), "sum")[1, 1],
    min  = terra::global(terrain_5km[[v]], "min",  na.rm = TRUE)[1, 1],
    mean = terra::global(terrain_5km[[v]], "mean", na.rm = TRUE)[1, 1],
    max  = terra::global(terrain_5km[[v]], "max",  na.rm = TRUE)[1, 1])
}
RESAMPLE_LOG_TERRAIN <- do.call(rbind, terrain_log)
print(RESAMPLE_LOG_TERRAIN, row.names = FALSE)
n_land <- terra::global(!is.na(tmpl), "sum")[1, 1]
if (!all(RESAMPLE_LOG_TERRAIN$geometry_ok) || any(RESAMPLE_LOG_TERRAIN$land_cells != n_land))
  stop("Terrain check failed - see table above")

# TRANSFORM (by skewness) + STANDARDISE (z-score over land cells)
skew <- function(x) { m <- mean(x); m2 <- mean((x - m)^2)
if (m2 == 0) 0 else mean((x - m)^3) / m2^1.5 }
if (!exists("all_standardized_static")) all_standardized_static <- list()
terrain_params <- list()
for (v in names(terrain_5km)) {
  r    <- terrain_5km[[v]]
  vals <- terra::values(r, mat = FALSE); vals <- vals[is.finite(vals)]
  opts <- c(raw = abs(skew(vals)))
  if (min(vals) >= 0)
    opts <- c(opts, log1p = abs(skew(log1p(vals))), sqrt = abs(skew(sqrt(vals))))
  best <- names(opts)[which.min(opts)]
  if (opts["raw"] < 0.5 || (best != "raw" && opts["raw"] - min(opts) < 0.2)) best <- "raw"
  rt  <- switch(best, log1p = log1p(r), sqrt = sqrt(r), r)
  mu  <- terra::global(rt, "mean", na.rm = TRUE)[1, 1]
  sdv <- terra::global(rt, "sd",   na.rm = TRUE)[1, 1]
  rz  <- (rt - mu) / sdv
  names(rz) <- paste0(v, "_", best, "_standardized")   # e.g. ETH_elevation_raw_standardized
  all_standardized_static[[v]] <- in_mem(rz)            # key unchanged: ETH_elevation / ETH_slope
  terrain_params[[v]] <- data.frame(variable = v, transform = best, mean = mu, sd = sdv,
                                    skew_raw = unname(opts["raw"]),
                                    check_z_mean = round(terra::global(rz, "mean", na.rm = TRUE)[1, 1], 4),
                                    check_z_sd   = round(terra::global(rz, "sd",   na.rm = TRUE)[1, 1], 4))
  cat(sprintf("  %-14s transform = %-5s | mean = %.3f | sd = %.3f\n", v, best, mu, sdv))
}
TERRAIN_std_table <- do.call(rbind, terrain_params)   # was: write.csv(...) -> table in memory
print(TERRAIN_std_table, row.names = FALSE)
stopifnot(all(abs(TERRAIN_std_table$check_z_mean) < 1e-3),
          all(abs(TERRAIN_std_table$check_z_sd - 1) < 1e-3))

unlink(TER_tmp, recursive = TRUE)                     # remove the temporary download
rm(elev_raw, slope_raw, terrain_items)

terra::plot(c(terrain_5km[[1]], terrain_5km[[2]],
              all_standardized_static[[names(terrain_5km)[1]]],
              all_standardized_static[[names(terrain_5km)[2]]]),
            main = c("Elevation (m)", "Slope (deg)", "Elevation (std)", "Slope (std)"))



#===============================================================================
#  4. GHSL
# ==============================================================================

#  INPUTS FROM MEMORY

options(timeout = max(1800, getOption("timeout")))   # up to 30 min per tile
if (!exists("template_5km")) stop("template_5km not in memory - run the template chunk first.")
if (!exists("national_boundary")) {
  if (exists("natinal_boundary")) national_boundary <- natinal_boundary
  else stop("national boundary not in memory - run the template chunk first.")
}
if (terra::ncell(template_5km) == 0 || is.na(terra::crs(template_5km)) || !nzchar(terra::crs(template_5km)))
  stop("template_5km is empty or has no CRS.")
GHSL_area <- if (exists("area") && is.character(area)) toupper(area) else "ETH"
in_mem <- function(r) {
  if (exists("toMemory", where = asNamespace("terra"), inherits = FALSE)) terra::toMemory(r) else r + 0
}


# SETTINGS

GHSL_years    <- 2000:2030                    # output years
GHSL_epochs   <- seq(2000, 2030, by = 5)      # available GHSL epochs
GHSL_baseline <- 2000:2025                    # years used for mean / SD (model layers)
GHSL_products <- c("BUILT", "SMOD")

# Year -> epoch rule
#   "nearest"       : each year uses the closest epoch (2003 -> 2005, 2002 -> 2000)
#                     = the rule used for the released covariate stack
#   "carry_forward" : each year uses the most recent epoch <= year
EPOCH_RULE <- "nearest"

# Resampling from ~1 km to 5 km
#   BUILT: "average" (area-weighted fraction; recommended) or "bilinear"
#   SMOD : "near" (current choice) or "mode" (most frequent class)
RESAMPLE_METHOD <- c(BUILT = "average", SMOD = "near")

# Standardisation of log1p(BUILT) for MODEL use (raw layers are kept as well)
#   "global": one mean and SD over all land pixels and baseline years
#   "pixel" : a mean and SD per pixel over baseline years (SD = 0 -> z = 0)
STANDARDIZE <- "global"

GHSL_keep_temp <- FALSE    # TRUE: keep downloaded tiles until R closes (a re-run skips them)

# temporary download folder (no path on your computer)
GHSL_raw_dir  <- file.path(tempdir(), "GHSL_raw")
dir.create(GHSL_raw_dir, recursive = TRUE, showWarnings = FALSE)
GHSL_base_url <- "https://jeodpp.jrc.ec.europa.eu/ftp/jrc-opendata/GHSL/"


#  GHSL HELPERS

# GHSL WGS84 30-arcsec tiles are 10 x 10 degrees:
#   row R1 = 90N-80N, ... ; column C1 = 180W-170W, ...   (Ethiopia -> R8-R9, C22-C23)
GHSL_tiles_for <- function(boundary) {
  e    <- terra::ext(terra::project(boundary, "EPSG:4326"))
  rows <- seq(floor((90 - e$ymax) / 10) + 1, floor((90 - e$ymin) / 10) + 1)
  cols <- seq(floor((e$xmin + 180) / 10) + 1, floor((e$xmax + 180) / 10) + 1)
  as.vector(outer(rows, cols, function(r, c) sprintf("R%d_C%d", r, c)))
}
GHSL_tiles <- GHSL_tiles_for(national_boundary)
cat("[GHSL] tiles for", GHSL_area, ":", paste(GHSL_tiles, collapse = ", "), "\n")

# Tile URLs for one product and epoch (file names follow a fixed JRC pattern)
GHSL_tile_urls <- function(product, epoch) {
  spec <- switch(product,
                 BUILT = list(dir = "GHS_BUILT_S_GLOBE_R2023A", prefix = "GHS_BUILT_S",
                              vdir = "V1-0", vfile = "V1_0"),
                 SMOD  = list(dir = "GHS_SMOD_GLOBE_R2023A",    prefix = "GHS_SMOD",
                              vdir = "V2-0", vfile = "V2_0"),
                 stop("Unknown GHSL product: ", product))
  dataset   <- paste0(spec$prefix, "_E", epoch, "_GLOBE_R2023A_4326_30ss")
  directory <- paste0(GHSL_base_url, spec$dir, "/", dataset, "/", spec$vdir, "/tiles/")
  files     <- paste0(dataset, "_", spec$vfile, "_", GHSL_tiles, ".zip")
  stats::setNames(paste0(directory, files), GHSL_tiles)
}

# one download (separate so it is easy to change if the server moves)
GHSL_fetch <- function(url, destfile)
  utils::download.file(url, destfile, mode = "wb", quiet = TRUE, method = "libcurl")

# Download one file with retries; skip if a valid copy is already there.
# Returns the path, or NULL if the tile does not exist on the server (ocean tile).
download_with_retry <- function(url, destfile, tries = 3) {
  is_valid_zip <- function(f) file.exists(f) && file.size(f) > 0 &&
    !inherits(try(utils::unzip(f, list = TRUE), silent = TRUE), "try-error")
  if (is_valid_zip(destfile)) return(invisible(destfile))
  for (i in seq_len(tries)) {
    msg <- ""
    ok <- tryCatch({ GHSL_fetch(url, destfile); is_valid_zip(destfile) },
                   error   = function(e) { msg <<- conditionMessage(e); FALSE },
                   warning = function(w) { msg <<- conditionMessage(w); FALSE })
    if (isTRUE(ok)) return(invisible(destfile))
    unlink(destfile)
    if (grepl("404|Not Found", msg)) return(NULL)             # tile not on server -> skip
    message("  attempt ", i, " failed (", msg, "); retrying...")
    Sys.sleep(5 * i)
  }
  stop("Download failed after ", tries, " attempts: ", url)
}

# Download + unzip all tiles for one epoch; return the GeoTIFF paths
GHSL_get_epoch_tifs <- function(product, epoch) {
  urls      <- GHSL_tile_urls(product, epoch)
  epoch_dir <- file.path(GHSL_raw_dir, product, as.character(epoch))
  dir.create(epoch_dir, recursive = TRUE, showWarnings = FALSE)
  tifs <- character()
  for (tile in names(urls)) {
    zip_file <- file.path(epoch_dir, basename(urls[[tile]]))
    message("  ", product, " ", epoch, " ", tile)
    if (is.null(download_with_retry(urls[[tile]], zip_file))) {
      message("    tile ", tile, " not on the server (ocean) - skipped"); next
    }
    tif_name <- grep("\\.tif$", utils::unzip(zip_file, list = TRUE)$Name,
                     value = TRUE, ignore.case = TRUE)
    if (!all(file.exists(file.path(epoch_dir, tif_name))))
      utils::unzip(zip_file, files = tif_name, exdir = epoch_dir)
    tifs <- c(tifs, file.path(epoch_dir, tif_name))
  }
  if (length(tifs) == 0) stop("No GeoTIFFs found for ", product, " ", epoch)
  tifs
}

# Mosaic -> crop/mask to the study area -> onto the 5-km template (in memory)
GHSL_process_epoch <- function(product, epoch) {
  tifs   <- GHSL_get_epoch_tifs(product, epoch)
  mosaic <- if (length(tifs) == 1) terra::rast(tifs) else
    terra::merge(terra::sprc(lapply(tifs, terra::rast)))
  boundary_src <- terra::project(national_boundary, terra::crs(mosaic))
  src <- terra::mask(terra::crop(mosaic, boundary_src, snap = "out"), boundary_src)
  if (product == "BUILT") {
    src <- src / terra::cellSize(src, unit = "m")       # m2 built-up -> fraction of cell
  } else {
    src[src < 10] <- NA                                 # SMOD classes are 10-30
  }
  out <- terra::project(src, template_5km, method = RESAMPLE_METHOD[[product]])
  out <- terra::mask(out, template_5km)
  if (product == "BUILT") out <- terra::clamp(out, 0, 1, values = TRUE)
  names(out) <- paste0(product, "_E", epoch)
  in_mem(out)
}

#  PROCESS ALL EPOCHS

GHSL_epoch_data <- list()
for (product in GHSL_products) {
  GHSL_epoch_data[[product]] <- list()
  for (epoch in GHSL_epochs) {
    message("GHSL ", product, " | epoch ", epoch)
    GHSL_epoch_data[[product]][[as.character(epoch)]] <-
      GHSL_process_epoch(product, epoch)
    if (!isTRUE(GHSL_keep_temp))                        # free disk space as we go
      unlink(file.path(GHSL_raw_dir, product, as.character(epoch)), recursive = TRUE)
  }
}

#  ANNUAL LAYERS (year -> epoch)

epoch_for_year <- vapply(GHSL_years, function(y) {
  if (EPOCH_RULE == "nearest") GHSL_epochs[which.min(abs(GHSL_epochs - y))]
  else if (EPOCH_RULE == "carry_forward") max(GHSL_epochs[GHSL_epochs <= y])
  else stop("EPOCH_RULE must be 'nearest' or 'carry_forward'")
}, numeric(1))
print(data.frame(year = GHSL_years, epoch = epoch_for_year))

build_annual_stack <- function(product, prefix) {
  layers <- lapply(epoch_for_year,
                   function(e) GHSL_epoch_data[[product]][[as.character(e)]])
  s <- terra::rast(unname(layers))
  names(s) <- paste0(prefix, GHSL_years)
  s
}
GHSL_BUILT_annual <- build_annual_stack("BUILT", "GHSL_BUILT_")   # raw fraction 0-1
GHSL_SMOD_annual  <- build_annual_stack("SMOD",  "GHSL_SMOD_")    # raw class 10-30


# FOR MODELLING: log1p + STANDARDISATION (2000-2025 baseline)

GHSL_standardize <- function(annual, prefix_out) {
  lg <- log1p(annual)
  base_layers <- which(GHSL_years %in% GHSL_baseline)
  if (STANDARDIZE == "global") {
    bv <- as.vector(terra::values(lg[[base_layers]])); bv <- bv[is.finite(bv)]
    m <- mean(bv); s <- stats::sd(bv); rm(bv)
    z <- (lg - m) / s
    tab <- data.frame(standardization = "global", mean = m, sd = s)
  } else if (STANDARDIZE == "pixel") {
    px_mean <- terra::app(lg[[base_layers]], mean, na.rm = TRUE)
    px_sd   <- terra::app(lg[[base_layers]], sd,   na.rm = TRUE)
    z <- terra::ifel(px_sd == 0, 0, (lg - px_mean) / px_sd)
    z <- terra::mask(z, template_5km)
    tab <- data.frame(standardization = "pixel", mean = NA, sd = NA)
  } else stop("STANDARDIZE must be 'global' or 'pixel'")
  names(z) <- paste0(GHSL_area, "_", prefix_out, "_", GHSL_years, "_log1p_standardized")
  list(z = in_mem(z), tab = tab)
}

b <- GHSL_standardize(GHSL_BUILT_annual, "BUILT")
GHSL_BUILT_z <- b$z            # e.g. ETH_BUILT_2005_log1p_standardized
# SMOD is a class code (10-30); standardized the same way so it can enter the
# models as an ordered urbanisation level (the IRS forecast uses "smod")
s <- GHSL_standardize(GHSL_SMOD_annual, "SMOD")
GHSL_SMOD_z  <- s$z            # e.g. ETH_SMOD_2005_log1p_standardized

std_table <- rbind(
  cbind(covariate = "GHSL_BUILT", transform = "log1p",
        baseline = paste(range(GHSL_baseline), collapse = "-"), b$tab),
  cbind(covariate = "GHSL_SMOD",  transform = "log1p",
        baseline = paste(range(GHSL_baseline), collapse = "-"), s$tab))
rm(b, s)


#  CHECKS

stopifnot(terra::compareGeom(GHSL_BUILT_annual, template_5km, stopOnError = FALSE),
          terra::compareGeom(GHSL_SMOD_annual,  template_5km, stopOnError = FALSE),
          terra::nlyr(GHSL_BUILT_annual) == length(GHSL_years),
          terra::nlyr(GHSL_BUILT_z) == length(GHSL_years),
          terra::nlyr(GHSL_SMOD_z)  == length(GHSL_years))
rng <- terra::global(GHSL_BUILT_annual, "range", na.rm = TRUE)
if (min(rng[, 1]) < 0 || max(rng[, 2]) > 1) stop("BUILT fraction outside [0, 1]")
if (STANDARDIZE == "global") {               # baseline z must have mean 0 and SD 1
  base_layers <- which(GHSL_years %in% GHSL_baseline)
  for (z in list(GHSL_BUILT_z, GHSL_SMOD_z)) {
    v <- as.vector(terra::values(z[[base_layers]])); v <- v[is.finite(v)]
    stopifnot(abs(mean(v)) < 1e-3, abs(stats::sd(v) - 1) < 1e-3)
  }
  std_table$check_z <- "mean 0 / SD 1 OK"
}
print(std_table, row.names = FALSE)
print(round(terra::global(GHSL_BUILT_annual[[c(1, 26, 31)]], c("mean", "max"), na.rm = TRUE), 4))
print(terra::freq(GHSL_SMOD_annual[["GHSL_SMOD_2020"]]))

if (!isTRUE(GHSL_keep_temp)) unlink(GHSL_raw_dir, recursive = TRUE)
message("GHSL done - in memory: GHSL_BUILT_annual, GHSL_SMOD_annual (raw), ",
        "GHSL_BUILT_z, GHSL_SMOD_z (standardized). Nothing saved.")



#==============================================================================
#  5. CHIRPS ANNUAL RAINFALL & SPI-3 - ANNUAL 5-KM COVARIATES, 2000-2030
#     Your code and method; only these changes:
#     - switch: TRUE  = download CHIRPS monthly files + resample to template_5km
#               FALSE = skip, download ready 5-km annual files from Zenodo (no resampling)
#     - in memory: downloads go to a temporary folder (deleted); no cache files written
#     - standardized names <ISO3>_rainfall_annual_<year>_<transform>_standardized and
#       <ISO3>_SPI3_annual_<year>_<transform>_standardized (forecast registry)
#==============================================================================

# SETTINGS (the only part a user changes)
#   TRUE  -> download CHIRPS v2.0 monthly rainfall (free, no account) and resample
#   FALSE -> skip, download ready 5-km annual rainfall + SPI-3 from Zenodo (Ethiopia)
chirps_direct_download <- TRUE


# PACKAGES + INPUTS FROM MEMORY
suppressPackageStartupMessages(library(terra))
options(timeout = max(1800, getOption("timeout")))   # 30 min per download

if (!exists("template_5km"))
  stop("template_5km not in memory - run the template chunk first.")
if (!exists("national_boundary")) {
  if (exists("natinal_boundary")) national_boundary <- natinal_boundary  # old spelling
  else stop("national_boundary not in memory - run the template chunk first.")
}
CHIRPS_area <- if (exists("area") && is.character(area)) toupper(area) else "ETH"
`%||%` <- function(a, b) if (is.null(a)) b else a
CHIRPS_in_mem <- function(r)                         # works with old and new terra
  if (exists("toMemory", where = asNamespace("terra"), inherits = FALSE)) terra::toMemory(r) else r + 0


# SETTINGS  (edit here only)
CHIRPS_rainfall_years          <- 2000:2024   # observed annual rainfall
CHIRPS_rainfall_forecast_years <- 2025:2030   # historical-analog years
CHIRPS_SPI_years               <- 2000:2025   # observed SPI-3
CHIRPS_SPI_baseline_years      <- 2000:2025   # Gamma fitting period
CHIRPS_SPI_forecast_years      <- 2026:2030   # historical-analog years
CHIRPS_SPI_lower               <- -3
CHIRPS_SPI_upper               <-  2
CHIRPS_forecast_seed           <- 20260829
CHIRPS_resample_method         <- "bilinear"
CHIRPS_zenodo_record           <- if (exists("zenodo_record_id")) zenodo_record_id else "24542787"

# Annual rainfall source:
#   "monthly": sum of the 12 monthly totals (the monthly files are downloaded
#              for SPI-3 anyway, so this needs no extra downloads)
#   "annual" : CHC global annual files
CHIRPS_annual_source <- "monthly"

# Server layout: CHIRPS v2.0 moved from /products/CHIRPS-2.0/ (now 404)
CHIRPS_roots <- c("https://data.chc.ucsb.edu/products/CHIRPS/v2.0/")
CHIRPS_tries <- 8      # attempts per file; waits 30 s, 60 s, 2 min ... (max 10 min)
CHIRPS_min_bytes <- 1e5                       # smaller = failed download

# The SPI is fitted on the baseline and reported for the same years
stopifnot(identical(CHIRPS_SPI_years, CHIRPS_SPI_baseline_years))

# temporary download folder (deleted at the end; nothing kept on your computer)
CHIRPS_raw_dir <- file.path(tempdir(), "CHIRPS_raw")
dir.create(CHIRPS_raw_dir, recursive = TRUE, showWarnings = FALSE)
cat("[CHIRPS] route:", if (isTRUE(chirps_direct_download))
  "CHIRPS download + resample to 5 km" else "Zenodo download (ready 5-km files, no resampling)", "\n")


# HELPERS

# Is a downloaded file a complete, readable raster? Opens it with GDAL and
# reads its LAST row, which fails if the download was cut off part-way.
# Returns TRUE, or a character string giving the reason the file is bad.
CHIRPS_file_ok <- function(path) {
  if (!file.exists(path)) return("file missing")
  if (file.size(path) < CHIRPS_min_bytes)
    return(paste("file too small:", file.size(path), "bytes"))
  tryCatch({
    r <- CHIRPS_open(path)
    invisible(r[terra::ncell(r)])                 # last cell: needs the file's end
    TRUE
  }, error = function(e) paste0("unreadable (", file.size(path), " bytes): ",
                                conditionMessage(e)))
}

# Download one CHIRPS file, trying each server layout and file extension,
# with retries. A cached file is reused only if it passes CHIRPS_file_ok().
# Stops with the real server message for every URL tried.
CHIRPS_download <- function(subdir, stem, exts, tries = CHIRPS_tries) {
  errs <- character()
  for (ext in exts) {
    dest <- file.path(CHIRPS_raw_dir, paste0(stem, ext))
    if (isTRUE(CHIRPS_file_ok(dest))) return(dest)
    unlink(dest)                                   # remove broken leftovers
    for (root in CHIRPS_roots) {
      url <- paste0(root, subdir, stem, ext)
      for (i in seq_len(tries)) {
        tmp <- paste0(dest, ".part")              # never cache a partial file
        errs[url] <- NA_character_
        ok <- tryCatch({
          utils::download.file(url, tmp, mode = "wb", quiet = TRUE,
                               method = "libcurl")
          file.rename(tmp, dest)
          chk <- CHIRPS_file_ok(dest)
          if (!isTRUE(chk)) {
            # compare with the size the server reports, to tell a cut-off
            # download from a bad file on the server
            hdr <- tryCatch(curlGetHeaders(url), error = function(e) character())
            len <- sub("(?i)^content-length:\\s*", "",
                       grep("(?i)^content-length:", hdr, value = TRUE, perl = TRUE),
                       perl = TRUE)
            errs[url] <<- paste0(chk, if (length(len))
              paste0(" | server size: ", trimws(len[length(len)]), " bytes"))
          }
          isTRUE(chk)
        },
        error   = function(e) { errs[url] <<- conditionMessage(e); FALSE },
        warning = function(w) { errs[url] <<- conditionMessage(w); FALSE })
        unlink(tmp)
        if (isTRUE(ok)) { message("  downloaded ", url); return(dest) }
        unlink(dest)
        if (is.na(errs[url])) errs[url] <- "unknown failure"
        if (grepl("404|Not Found", errs[url])) break  # wrong path: try next root
        message("  attempt ", i, " failed for ", basename(url), ": ", errs[url])
        Sys.sleep(min(600, 30 * 2^(i - 1)))   # wait for the connection to return
      }
    }
  }
  stop("Could not download ", stem, ":\n",
       paste0("  ", names(errs), "\n    -> ", errs, collapse = "\n"),
       "\nOpen https://data.chc.ucsb.edu/products/ in a browser and update ",
       "CHIRPS_roots if the folder has moved.")
}

# Open a local CHIRPS file (.tif or .tif.gz) without unzipping it to disk
CHIRPS_open <- function(path) {
  if (grepl("\\.gz$", path, ignore.case = TRUE))
    terra::rast(paste0("/vsigzip/", normalizePath(path, winslash = "/")))
  else
    terra::rast(path)
}

# Crop/mask to the study area and resample onto the 5-km template
CHIRPS_to_5km <- function(source_raster, method = CHIRPS_resample_method) {
  boundary_src <- terra::project(national_boundary, terra::crs(source_raster))
  src <- terra::crop(source_raster, boundary_src, snap = "out")
  src <- terra::mask(src, boundary_src)
  src <- terra::classify(src, cbind(-Inf, -1, NA))      # -9999 fill -> NA
  out <- terra::project(src, template_5km, method = method)
  terra::mask(out, template_5km)
}

# Get one 5-km layer: download + resample, held in memory; the global file is deleted
CHIRPS_layer_5km <- function(subdir, stem, exts, layer_name) {
  raw_file <- CHIRPS_download(subdir, stem, exts)
  r <- CHIRPS_in_mem(CHIRPS_to_5km(CHIRPS_open(raw_file)))
  names(r) <- layer_name
  unlink(raw_file)                                # nothing kept on disk
  r
}

# Stack a list of single-layer rasters (unname() avoids the do.call() error)
stack_list <- function(x) terra::rast(unname(x))


if (isTRUE(chirps_direct_download)) {          # ===== DIRECT DOWNLOAD ROUTE =====

#  MONTHLY RAINFALL Nov 1999 - Dec 2025 (Nov-Dec 1999 for Jan 2000 SPI-3)

CHIRPS_monthly_dates <- seq(as.Date("1999-11-01"),
                            as.Date(paste0(max(CHIRPS_SPI_years), "-12-01")),
                            by = "month")
CHIRPS_month_keys <- format(CHIRPS_monthly_dates, "%Y-%m")

CHIRPS_monthly_rainfall <- list()
for (i in seq_along(CHIRPS_monthly_dates)) {   # seq_along keeps the Date class
  key <- CHIRPS_month_keys[i]
  message("Monthly rainfall: ", key)
  CHIRPS_monthly_rainfall[[key]] <- CHIRPS_layer_5km(
    subdir     = "global_monthly/tifs/",
    stem       = paste0("chirps-v2.0.", format(CHIRPS_monthly_dates[i], "%Y.%m")),
    exts       = c(".tif.gz", ".tif"),
    layer_name = paste0("CHIRPS_Monthly_", key))
}

#  ANNUAL RAINFALL 2000-2024 (mm/year)
#     "monthly": sum of the 12 monthly totals; "annual": CHC annual files

CHIRPS_annual_rainfall <- list()
for (year in CHIRPS_rainfall_years) {
  layer_name <- paste0("CHIRPS_Rainfall_", year)
  if (CHIRPS_annual_source == "monthly") {
    keys <- paste0(year, "-", sprintf("%02d", 1:12))
    r <- sum(stack_list(CHIRPS_monthly_rainfall[keys]))
    names(r) <- layer_name
  } else {
    message("Annual rainfall: ", year)
    r <- CHIRPS_layer_5km(subdir = "global_annual/tifs/",
                          stem   = paste0("chirps-v2.0.", year),
                          exts   = c(".tif", ".tif.gz"),
                          layer_name = layer_name)
  }
  CHIRPS_annual_rainfall[[as.character(year)]] <- r
}

# ROLLING 3-MONTH RAINFALL (total of the month and the two before it)

CHIRPS_3month_accumulation <- list()
for (i in 3:length(CHIRPS_month_keys)) {
  keys <- CHIRPS_month_keys[(i - 2):i]
  r <- CHIRPS_monthly_rainfall[[keys[1]]] +
    CHIRPS_monthly_rainfall[[keys[2]]] +
    CHIRPS_monthly_rainfall[[keys[3]]]
  names(r) <- paste0("CHIRPS_3month_", keys[3])
  CHIRPS_3month_accumulation[[keys[3]]] <- r
}


# SPI-3
#  Per pixel and calendar month, over the baseline years:
#    1. probability of zero rainfall, q0
#    2. Gamma(shape, scale) for positive totals, method of moments
#    3. H(x) = q0 + (1 - q0) * G(x), then SPI = qnorm(H), capped to [-3, +2]

CHIRPS_SPI_function <- function(x) {
  output <- rep(NA_real_, length(x))
  valid  <- is.finite(x)
  if (sum(valid) < 10) return(output)
  
  xv <- pmax(x[valid], 0)                        # rainfall cannot be negative
  positive <- xv[xv > 0]
  if (length(positive) < 2) { output[valid] <- 0; return(output) }
  
  q0 <- mean(xv == 0)
  gamma_mean     <- mean(positive)
  gamma_variance <- stats::var(positive)
  if (!is.finite(gamma_variance) || gamma_variance <= 0) {
    output[valid] <- 0
    return(output)
  }
  shape <- gamma_mean^2 / gamma_variance
  scale <- gamma_variance / gamma_mean
  if (!is.finite(shape) || !is.finite(scale) || shape <= 0 || scale <= 0)
    return(output)
  
  probability <- rep(q0, length(xv))
  pos <- xv > 0
  probability[pos] <- q0 + (1 - q0) * stats::pgamma(xv[pos], shape = shape, scale = scale)
  probability <- pmin(pmax(probability, 1e-6), 1 - 1e-6)   # no infinite scores
  
  output[valid] <- pmax(CHIRPS_SPI_lower, pmin(CHIRPS_SPI_upper, stats::qnorm(probability)))
  output
}

CHIRPS_SPI3_monthly <- list()
for (month in 1:12) {
  month_string <- sprintf("%02d", month)
  month_keys   <- paste0(CHIRPS_SPI_baseline_years, "-", month_string)
  message("SPI-3 for calendar month ", month_string)
  
  spi_stack <- terra::app(stack_list(CHIRPS_3month_accumulation[month_keys]),
                          fun = CHIRPS_SPI_function)
  names(spi_stack) <- paste0("CHIRPS_SPI3_", month_keys)
  
  # Layer j of spi_stack is baseline year j (same years as CHIRPS_SPI_years)
  for (j in seq_along(month_keys))
    CHIRPS_SPI3_monthly[[month_keys[j]]] <- spi_stack[[j]]
}


# ANNUAL SPI-3 2000-2025 = mean of the 12 monthly SPI-3 values

CHIRPS_annual_SPI3 <- list()
for (year in CHIRPS_SPI_years) {
  keys <- paste0(year, "-", sprintf("%02d", 1:12))
  r <- terra::app(stack_list(CHIRPS_SPI3_monthly[keys]), fun = mean, na.rm = TRUE)
  r <- terra::clamp(r, lower = CHIRPS_SPI_lower, upper = CHIRPS_SPI_upper, values = TRUE)
  names(r) <- paste0("CHIRPS_SPI3_", year)
  CHIRPS_annual_SPI3[[as.character(year)]] <- r
}

rm(CHIRPS_3month_accumulation)                 # free memory (monthly layers no longer needed)

} else {                                        # ===== ZENODO ROUTE =====

  if (CHIRPS_area != "ETH")
    stop("The Zenodo CHIRPS files cover Ethiopia only (study area: ", CHIRPS_area,
         "). Set chirps_direct_download <- TRUE.")
  rec <- jsonlite::fromJSON(sprintf("https://zenodo.org/api/records/%s", CHIRPS_zenodo_record),
                            simplifyVector = FALSE)
  rec_files <- vapply(rec$files, function(f) f$key, character(1))
  rec_sizes <- setNames(vapply(rec$files, function(f) as.numeric(f$size %||% NA), numeric(1)), rec_files)
  zips      <- rec_files[grepl("\\.zip$", rec_files, ignore.case = TRUE)]
  zip_spi   <- zips[grepl("spi", zips, ignore.case = TRUE)]
  zip_rain  <- zips[grepl("chirps|rain", zips, ignore.case = TRUE) & !grepl("spi", zips, ignore.case = TRUE)]
  if (!length(zip_rain) || !length(zip_spi))
    stop("CHIRPS rainfall / SPI-3 zips not found in Zenodo record ", CHIRPS_zenodo_record,
         ". Files in the record:\n  ", paste(rec_files, collapse = "\n  "),
         "\nSet chirps_direct_download <- TRUE to download from CHIRPS instead.")

  # download that continues where it stopped (unstable connections), then checks the zip
  CHIRPS_zip_ok <- function(f, size) file.exists(f) && (is.na(size) || file.size(f) == size) &&
    !inherits(try(utils::unzip(f, list = TRUE), silent = TRUE), "try-error")
  CHIRPS_zenodo_download <- function(zname, tries = 15) {
    dest <- file.path(CHIRPS_raw_dir, zname); size <- rec_sizes[[zname]]
    url  <- sprintf("https://zenodo.org/records/%s/files/%s?download=1", CHIRPS_zenodo_record, zname)
    part <- paste0(dest, ".part")
    for (i in seq_len(tries)) {
      if (CHIRPS_zip_ok(part, size)) break
      have <- if (file.exists(part)) file.size(part) else 0
      message(sprintf("Downloading %s: %.1f of %.1f MB, attempt %d", zname, have / 1e6, size / 1e6, i))
      h <- curl::new_handle(connecttimeout = 60, low_speed_limit = 500, low_speed_time = 60)
      if (have > 0) curl::handle_setopt(h, resume_from_large = have)
      chunk <- paste0(part, ".chunk"); con <- file(chunk, open = "wb")
      tryCatch(curl::curl_fetch_stream(url, function(x) writeBin(x, con), handle = h),
               error = function(e) message("  connection dropped - continuing"),
               finally = close(con))
      if (identical(curl::handle_data(h)$status_code, 206L) && have > 0) {
        out <- file(part, open = "ab"); writeBin(readBin(chunk, "raw", file.size(chunk)), out); close(out)
      } else if (file.size(chunk) > 0) file.rename(chunk, part)
      unlink(chunk)
      if (!is.na(size) && file.exists(part) && file.size(part) > size) unlink(part)
      if (!CHIRPS_zip_ok(part, size)) Sys.sleep(min(30, 3 * i))
    }
    if (!CHIRPS_zip_ok(part, size))
      stop("Could not download ", zname, " from Zenodo. Check the connection and run again.")
    file.rename(part, dest); dest
  }
  # historical mean layers only (mean/ folder if present), already on the 5-km grid
  CHIRPS_from_zip <- function(zname, years, prefix) {
    zf  <- CHIRPS_zenodo_download(zname)
    ent <- utils::unzip(zf, list = TRUE)$Name
    ent <- ent[grepl("\\.tif$", ent, ignore.case = TRUE) &
                 !grepl("lower|upper|_sd|uncert|_ci|std", ent, ignore.case = TRUE)]
    if (any(grepl("(^|/)mean/", ent, ignore.case = TRUE)))
      ent <- ent[grepl("(^|/)mean/", ent, ignore.case = TRUE)]
    yr  <- vapply(regmatches(basename(ent), gregexpr("(19|20)\\d{2}", basename(ent))),
                  function(v) if (length(v)) as.integer(v[length(v)]) else NA_integer_, integer(1))
    ok  <- !is.na(yr) & yr %in% years & !duplicated(yr)
    if (!all(years %in% yr[ok]))
      stop(zname, ": missing years ", paste(setdiff(years, yr[ok]), collapse = ", "))
    ex <- file.path(CHIRPS_raw_dir, sub("\\.zip$", "", zname))
    utils::unzip(zf, files = ent[ok], exdir = ex)
    out <- list()
    for (k in which(ok)) {
      r <- terra::rast(file.path(ex, ent[k]))[[1]]
      if (!terra::compareGeom(r, template_5km, stopOnError = FALSE))
        r <- terra::project(r, template_5km, method = CHIRPS_resample_method)
      r <- CHIRPS_in_mem(terra::mask(r, template_5km))
      names(r) <- paste0(prefix, yr[k])
      out[[as.character(yr[k])]] <- r
    }
    unlink(c(zf, ex), recursive = TRUE)
    out[as.character(years)]
  }
  CHIRPS_annual_rainfall <- CHIRPS_from_zip(sort(zip_rain, decreasing = TRUE)[1],
                                            CHIRPS_rainfall_years, "CHIRPS_Rainfall_")
  CHIRPS_annual_SPI3     <- CHIRPS_from_zip(sort(zip_spi,  decreasing = TRUE)[1],
                                            CHIRPS_SPI_years, "CHIRPS_SPI3_")
}

# HISTORICAL MEAN AND SD

CHIRPS_rainfall_historical_stack <- stack_list(
  CHIRPS_annual_rainfall[as.character(CHIRPS_rainfall_years)])
CHIRPS_rainfall_historical_mean <- terra::app(CHIRPS_rainfall_historical_stack, mean, na.rm = TRUE)
CHIRPS_rainfall_historical_sd   <- terra::app(CHIRPS_rainfall_historical_stack, sd,   na.rm = TRUE)

CHIRPS_SPI3_historical_stack <- stack_list(
  CHIRPS_annual_SPI3[as.character(CHIRPS_SPI_years)])
CHIRPS_SPI3_historical_mean <- terra::app(CHIRPS_SPI3_historical_stack, mean, na.rm = TRUE)
CHIRPS_SPI3_historical_sd   <- terra::app(CHIRPS_SPI3_historical_stack, sd,   na.rm = TRUE)


# HISTORICAL-ANALOG SCENARIOS
#  Each future year = one observed year drawn at random (with replacement).
#  Band = historical mean +/- 1.96 SD (same for every future year).

CHIRPS_analog <- function(observed, years_observed, years_future,
                          hist_mean, hist_sd, lower, upper, prefix) {
  set.seed(CHIRPS_forecast_seed)
  sampled <- sample(years_observed, size = length(years_future), replace = TRUE)
  names(sampled) <- years_future
  
  lower95 <- terra::clamp(hist_mean - 1.96 * hist_sd, lower = lower, upper = upper, values = TRUE)
  upper95 <- terra::clamp(hist_mean + 1.96 * hist_sd, lower = lower, upper = upper, values = TRUE)
  
  forecast <- list()
  for (fy in as.character(years_future)) {
    r <- terra::clamp(observed[[as.character(sampled[[fy]])]],
                      lower = lower, upper = upper, values = TRUE)
    names(r) <- paste0(prefix, fy)
    forecast[[fy]] <- r
  }
  list(forecast = forecast, sampled = sampled, lower95 = lower95, upper95 = upper95)
}

CHIRPS_rainfall_scenario <- CHIRPS_analog(
  CHIRPS_annual_rainfall, CHIRPS_rainfall_years, CHIRPS_rainfall_forecast_years,
  CHIRPS_rainfall_historical_mean, CHIRPS_rainfall_historical_sd,
  lower = 0, upper = Inf, prefix = "CHIRPS_Rainfall_")

CHIRPS_SPI3_scenario <- CHIRPS_analog(
  CHIRPS_annual_SPI3, CHIRPS_SPI_years, CHIRPS_SPI_forecast_years,
  CHIRPS_SPI3_historical_mean, CHIRPS_SPI3_historical_sd,
  lower = CHIRPS_SPI_lower, upper = CHIRPS_SPI_upper, prefix = "CHIRPS_SPI3_")


# FULL 2000-2030 SERIES + CHECKS

CHIRPS_Rainfall_2000_2030 <- stack_list(c(CHIRPS_annual_rainfall,
                                          CHIRPS_rainfall_scenario$forecast))
CHIRPS_SPI3_2000_2030     <- stack_list(c(CHIRPS_annual_SPI3,
                                          CHIRPS_SPI3_scenario$forecast))
names(CHIRPS_Rainfall_2000_2030) <- paste0("CHIRPS_Rainfall_", 2000:2030)
names(CHIRPS_SPI3_2000_2030)     <- paste0("CHIRPS_SPI3_",     2000:2030)

stopifnot(terra::nlyr(CHIRPS_Rainfall_2000_2030) == 31,
          terra::nlyr(CHIRPS_SPI3_2000_2030)     == 31,
          terra::compareGeom(CHIRPS_Rainfall_2000_2030, template_5km, stopOnError = FALSE),
          terra::compareGeom(CHIRPS_SPI3_2000_2030,     template_5km, stopOnError = FALSE))

print(round(terra::global(CHIRPS_Rainfall_2000_2030[[c(1, 25, 31)]],
                          c("min", "mean", "max"), na.rm = TRUE), 1))
print(round(terra::global(CHIRPS_SPI3_2000_2030[[c(1, 26, 31)]],
                          c("min", "mean", "max"), na.rm = TRUE), 2))


#  STANDARDIZATION (2000-2030) FOR MODELLING


CHIRPS_rainfall_std_baseline <- 2000:2024   # observed rainfall years
CHIRPS_SPI3_std_baseline     <- 2000:2025   # observed SPI-3 years
CHIRPS_std_sample_size       <- 50000

# Sample skewness (moment estimator)
CHIRPS_skewness <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2) return(0)
  m2 <- mean((x - mean(x))^2)
  if (!is.finite(m2) || m2 <= 0) return(0)
  mean((x - mean(x))^3) / m2^1.5
}

# Choose the transform from baseline values; returns the choice + skewness
CHIRPS_select_transform <- function(baseline_stack, sample_size = CHIRPS_std_sample_size) {
  set.seed(CHIRPS_forecast_seed)                    # reproducible sample
  vals <- as.vector(as.matrix(terra::spatSample(
    baseline_stack, size = sample_size, method = "random", na.rm = TRUE)))
  vals <- vals[is.finite(vals)]
  if (length(vals) < 2) return(list(transform = "raw", skew = c(raw = NA)))
  
  skew <- c(raw = abs(CHIRPS_skewness(vals)))
  if (min(vals) >= 0)
    skew <- c(skew, log1p = abs(CHIRPS_skewness(log1p(vals))),
              sqrt  = abs(CHIRPS_skewness(sqrt(vals))))
  best <- names(skew)[which.min(skew)]
  if (skew[["raw"]] < 0.5 || (best != "raw" && skew[["raw"]] - min(skew) < 0.2))
    best <- "raw"
  list(transform = best, skew = skew)
}

# Pooled mean and SD over all pixel-years of a stack
CHIRPS_pooled_statistics <- function(s) {
  m <- terra::global(s, "mean", na.rm = TRUE)[, 1]
  v <- terra::global(s, "sd",   na.rm = TRUE)[, 1]
  n <- terra::global(!is.na(s), "sum", na.rm = TRUE)[, 1]
  ok <- is.finite(m) & n > 0
  m <- m[ok]; v <- v[ok]; n <- n[ok]
  if (sum(n) < 2) return(list(mean = NA_real_, sd = NA_real_))
  pooled_mean <- sum(n * m) / sum(n)
  within_ss   <- sum(pmax(n - 1, 0) * ifelse(is.finite(v), v^2, 0))
  between_ss  <- sum(n * (m - pooled_mean)^2)
  list(mean = pooled_mean, sd = sqrt((within_ss + between_ss) / (sum(n) - 1)))
}

# Standardize a 2000-2030 stack against its baseline years
CHIRPS_standardize_variable <- function(stack, years, baseline_years, variable_name) {
  message("\n[CHIRPS standardization] ", variable_name)
  stopifnot(terra::nlyr(stack) == length(years), !anyDuplicated(years))
  baseline_idx <- which(years %in% baseline_years)
  if (length(baseline_idx) < 2)
    stop("Fewer than 2 baseline layers for ", variable_name)
  
  # Inf / NaN -> NA
  stack <- terra::app(stack, function(x) { x[!is.finite(x)] <- NA; x })
  
  sel <- CHIRPS_select_transform(stack[[baseline_idx]])
  chosen <- sel$transform
  if (chosen != "raw") {
    all_min <- min(terra::global(stack, "min", na.rm = TRUE)[, 1], na.rm = TRUE)
    if (all_min < 0) {
      warning(variable_name, ": negative values in 2000-2030; using raw.")
      chosen <- "raw"
    }
  }
  transformed <- switch(chosen, log1p = log1p(stack), sqrt = sqrt(stack), stack)
  
  stats <- CHIRPS_pooled_statistics(transformed[[baseline_idx]])
  if (!is.finite(stats$mean) || !is.finite(stats$sd) || stats$sd <= 0)
    stop("Invalid baseline mean or SD for ", variable_name)
  
  z <- CHIRPS_in_mem((transformed - stats$mean) / stats$sd)
  # registry name, e.g. ETH_rainfall_annual_2005_sqrt_standardized (raw -> ..._standardized)
  names(z) <- paste0(CHIRPS_area, "_", variable_name, "_", years,
                     if (chosen == "raw") "_standardized" else paste0("_", chosen, "_standardized"))
  
  message("  transform: ", chosen,
          " | |skewness|: ", paste(names(sel$skew), round(sel$skew, 3),
                                   sep = "=", collapse = ", "))
  message("  baseline ", min(baseline_years), "-", max(baseline_years),
          ": mean = ", signif(stats$mean, 6), ", SD = ", signif(stats$sd, 6))
  
  list(raster = z, variable = variable_name, transform = chosen, skew = sel$skew,
       baseline_mean = stats$mean, baseline_sd = stats$sd,
       baseline_years = baseline_years, years = years)
}

CHIRPS_Rainfall_standardization <- CHIRPS_standardize_variable(
  CHIRPS_Rainfall_2000_2030, 2000:2030, CHIRPS_rainfall_std_baseline, "rainfall_annual")
CHIRPS_SPI3_standardization <- CHIRPS_standardize_variable(
  CHIRPS_SPI3_2000_2030, 2000:2030, CHIRPS_SPI3_std_baseline, "SPI3_annual")

CHIRPS_Rainfall_standardized <- CHIRPS_Rainfall_standardization$raster
CHIRPS_SPI3_standardized     <- CHIRPS_SPI3_standardization$raster

# Check: pooled over the baseline years, z must have mean 0 and SD 1
for (res in list(CHIRPS_Rainfall_standardization, CHIRPS_SPI3_standardization)) {
  chk <- CHIRPS_pooled_statistics(res$raster[[which(res$years %in% res$baseline_years)]])
  message(sprintf("  %s baseline z: mean = %.4f, SD = %.4f",
                  res$variable, chk$mean, chk$sd))
  stopifnot(abs(chk$mean) < 1e-3, abs(chk$sd - 1) < 1e-3)
}

CHIRPS_std_table <- do.call(rbind, lapply(
  list(CHIRPS_Rainfall_standardization, CHIRPS_SPI3_standardization), function(res)
    data.frame(variable = res$variable, transform = res$transform,
               baseline = paste(range(res$baseline_years), collapse = "-"),
               mean = res$baseline_mean, sd = res$baseline_sd, layers = terra::nlyr(res$raster),
               check_z = "mean 0 / SD 1 OK")))
print(CHIRPS_std_table, row.names = FALSE)

unlink(CHIRPS_raw_dir, recursive = TRUE)               # temporary folder removed
message("CHIRPS done - in memory: CHIRPS_Rainfall_2000_2030, CHIRPS_SPI3_2000_2030 (raw), ",
        "CHIRPS_Rainfall_standardized, CHIRPS_SPI3_standardized. Nothing saved.")

#=================================================================================
#  6.   Night time light
#=================================================================================

#   TRUE  -> download the harmonized NTL from figshare and resample to template_5km
#   FALSE -> skip figshare, download ready 5-km files from Zenodo (2000-2023)
ntl_direct_download <- TRUE

NTL_hist_years     <- 2000:2023      # observed NTL (released files end in 2023)
NTL_forecast_years <- 2024:2030
NTL_all_years      <- 2000:2030
NTL_train_years    <- 2000:2018      # model comparison: train
NTL_test_years     <- 2019:2023      #                   test
NTL_seed           <- 20260829
NTL_figshare_id    <- 9828827L
NTL_zenodo_record  <- if (exists("zenodo_record_id")) zenodo_record_id else "24542787"
NTL_resample       <- "average"      # ~1 km -> 5 km: mean of all 1-km cells
NTL_n_bins         <- 30             # rw2 covariate bins (INLA models)
NTL_vif_max        <- 10
NTL_cor_max        <- 0.8
NTL_threads        <- 4
NTL_keep_temp      <- FALSE          # TRUE: keep downloads until R closes (a re-run skips them)


#  INPUTS FROM MEMORY + PACKAGES

if (!exists("template_5km")) stop("template_5km not in memory - run Chunk 1 first.")
if (!exists("national_boundary")) {
  if (exists("natinal_boundary")) national_boundary <- natinal_boundary
  else stop("national_boundary not in memory - run Chunk 1 first.")
}
suppressPackageStartupMessages({
  library(terra); library(dplyr); library(ranger); library(INLA)
})
`%||%` <- function(a, b) if (is.null(a)) b else a
options(timeout = max(3600, getOption("timeout")))
set.seed(NTL_seed)
tmpl       <- template_5km
NTL_area   <- if (exists("area") && is.character(area)) toupper(area) else "ETH"
NTL_prefix <- paste0(NTL_area, "_ntl")             # e.g. ETH_ntl
NTL_in_mem <- function(r)
  if (exists("toMemory", where = asNamespace("terra"), inherits = FALSE)) terra::toMemory(r) else r + 0
NTL_fill_gaps <- function(r, max_iter = 10) {      # fill land cells without a value
  for (i in seq_len(max_iter)) {
    if (terra::global(!is.na(tmpl) & is.na(r), "sum", na.rm = TRUE)[1, 1] == 0) break
    r <- terra::focal(r, w = 3, fun = "mean", na.policy = "only", na.rm = TRUE)
  }
  terra::mask(r, tmpl)
}
NTL_tmp <- file.path(tempdir(), "NTL_raw")
dir.create(NTL_tmp, recursive = TRUE, showWarnings = FALSE)

# a downloaded file is usable only if complete (size as listed) and readable
NTL_download <- function(url, dest, size = NA, check, tries = 3) {
  if (file.exists(dest) && (is.na(size) || file.size(dest) == size) && check(dest)) return(invisible(dest))
  part <- paste0(dest, ".part")
  for (i in seq_len(tries)) {
    res <- tryCatch(utils::download.file(url, part, mode = "wb", quiet = TRUE, method = "libcurl"),
                    error = function(e) { message("  ", conditionMessage(e)); 1L },
                    warning = function(w) { message("  ", conditionMessage(w)); 1L })
    if (identical(as.integer(res), 0L) && (is.na(size) || file.size(part) == size) && check(part)) {
      file.rename(part, dest); return(invisible(dest))
    }
    message("  incomplete download - retrying (", i, "/", tries, ")")
    unlink(part); Sys.sleep(10 * i)
  }
  stop("Could not download ", basename(dest), " after ", tries, " attempts. ",
       "Check the internet connection and run the chunk again.")
}
tif_ok <- function(f) !inherits(try(terra::rast(f), silent = TRUE), "try-error")
zip_ok <- function(f) !inherits(try(utils::unzip(f, list = TRUE), silent = TRUE), "try-error")


#   HISTORICAL NTL 2000-2023 ON THE 5-KM GRID

NTL_list <- list()

if (isTRUE(ntl_direct_download)) {
  
  # DIRECT: figshare (free, no account) -> crop -> average to 5 km
  cat("[NTL] route: figshare download + resample to 5 km\n")
  meta     <- jsonlite::fromJSON(paste0("https://api.figshare.com/v2/articles/", NTL_figshare_id))
  files_df <- meta$files
  # study-area window in lon/lat (template extent + margin, so edge cells are complete)
  e4326 <- terra::ext(terra::project(terra::as.polygons(terra::ext(tmpl), crs = terra::crs(tmpl)),
                                     "EPSG:4326")) + 0.2
  
  for (yr in NTL_hist_years) {
    idx <- grep(paste0("^Harmonized_DN_NTL_", yr, "_.*\\.tif$"), files_df$name)
    if (length(idx) == 0) { warning("NTL ", yr, ": no file on figshare - skipped"); next }
    fname <- files_df$name[idx[1]]
    dest  <- file.path(NTL_tmp, fname)
    message(sprintf("NTL %d: %s (%.0f MB)", yr, fname, files_df$size[idx[1]] / 1e6))
    NTL_download(files_df$download_url[idx[1]], dest, files_df$size[idx[1]], tif_ok)
    
    r <- terra::rast(dest)
    if (is.na(terra::crs(r)) || !nzchar(terra::crs(r))) {
      warning("NTL ", yr, ": source has no CRS - skipping"); unlink(dest); next
    }
    if (!terra::is.lonlat(r)) r <- terra::project(r, "EPSG:4326", method = "bilinear")
    r <- terra::crop(r, e4326)
    r <- terra::project(r, tmpl, method = NTL_resample)        # resample to the 5-km template
    r <- terra::mask(r, tmpl)
    if (terra::global(r, "notNA")[1, 1] == 0) { warning("NTL ", yr, ": empty - skipped"); unlink(dest); next }
    names(r) <- paste0(NTL_prefix, "_", yr)
    NTL_list[[as.character(yr)]] <- NTL_in_mem(r)
    if (!isTRUE(NTL_keep_temp)) unlink(dest)                  # nothing kept on disk
  }
  
} else {
  
  # ZENODO: ready 5-km files (already on the template grid -> no resampling)
  cat("[NTL] route: Zenodo download (ready 5-km files, no resampling)\n")
  if (NTL_area != "ETH")
    stop("The Zenodo NTL files cover Ethiopia only (study area: ", NTL_area,
         "). Set ntl_direct_download <- TRUE.")
  rec       <- jsonlite::fromJSON(sprintf("https://zenodo.org/api/records/%s", NTL_zenodo_record),
                                  simplifyVector = FALSE)
  rec_files <- vapply(rec$files, function(f) f$key, character(1))
  rec_sizes <- setNames(vapply(rec$files, function(f) as.numeric(f$size %||% NA), numeric(1)), rec_files)
  zname <- sort(rec_files[grepl("^ntl_5km_v[0-9.]+\\.zip$", rec_files, ignore.case = TRUE)],
                decreasing = TRUE)[1]
  if (is.na(zname))
    stop("ntl_5km_v*.zip not found in Zenodo record ", NTL_zenodo_record,
         ". Files in the record:\n  ", paste(rec_files, collapse = "\n  "))
  zip_path <- file.path(NTL_tmp, zname)
  message(sprintf("Downloading %s (%.0f MB) from Zenodo record %s", zname,
                  rec_sizes[[zname]] / 1e6, NTL_zenodo_record))
  NTL_download(sprintf("https://zenodo.org/records/%s/files/%s?download=1", NTL_zenodo_record, zname),
               zip_path, rec_sizes[[zname]], zip_ok)
  
  contents  <- utils::unzip(zip_path, list = TRUE)$Name
  mean_tifs <- contents[grepl("(^|/)mean/", contents) & grepl("\\.tif$", contents, ignore.case = TRUE)]
  yrs       <- suppressWarnings(as.numeric(sub(".*_(\\d{4})\\.[Tt][Ii][Ff]$", "\\1", basename(mean_tifs))))
  keep      <- !is.na(yrs) & yrs %in% NTL_hist_years & !duplicated(yrs)
  if (!any(keep)) stop("No historical NTL years (", min(NTL_hist_years), "-", max(NTL_hist_years),
                       ") in ", zname)
  ex_dir <- file.path(NTL_tmp, "unzipped")
  utils::unzip(zip_path, files = mean_tifs[keep], exdir = ex_dir, overwrite = TRUE)
  for (k in which(keep)) {
    r <- terra::rast(file.path(ex_dir, mean_tifs[k]))
    if (!terra::compareGeom(r, tmpl, stopOnError = FALSE)) r <- terra::project(r, tmpl, method = "bilinear")
    r <- terra::mask(r, tmpl)
    names(r) <- paste0(NTL_prefix, "_", yrs[k])
    NTL_list[[as.character(yrs[k])]] <- NTL_in_mem(r)
  }
  unlink(c(zip_path, ex_dir), recursive = TRUE)
}

miss <- setdiff(as.character(NTL_hist_years), names(NTL_list))
if (length(miss)) stop("Missing NTL years: ", paste(miss, collapse = ", "))

# fill empty land cells; NTL is a DN (0-63), never negative
for (yr in names(NTL_list)) {
  r <- terra::clamp(NTL_fill_gaps(NTL_list[[yr]]), lower = 0, values = TRUE)
  names(r) <- paste0(NTL_prefix, "_", yr); NTL_list[[yr]] <- NTL_in_mem(r)
}
ntl_stack <- terra::rast(unname(NTL_list[as.character(NTL_hist_years)]))
rm(NTL_list)
all_rasters_ntl <- stats::setNames(list(ntl_stack), NTL_prefix)     # all_rasters_ntl$ETH_ntl

valid_cells <- which(!is.na(terra::values(tmpl, mat = FALSE)))
coords      <- terra::xyFromCell(tmpl, valid_cells)
n_pixels    <- length(valid_cells)
cat(sprintf("\n[NTL] Loaded %d layers (%d-%d), %d valid pixels\n",
            terra::nlyr(ntl_stack), min(NTL_hist_years), max(NTL_hist_years), n_pixels))
print(round(terra::global(ntl_stack[[c(1, length(NTL_hist_years))]], c("mean", "max"), na.rm = TRUE), 3))


#     INDEPENDENT COVARIATES (standardized, from memory)
#     obj = object made by an earlier chunk; key = element (NULL = the object itself)

covariate_sources <- list(
  spi3  = list(obj = "CHIRPS_SPI3_standardized", key = NULL,                                static = FALSE, cat = "Climate"),
  temp  = list(obj = "all_standardized",         key = "2m_temperature",                    static = FALSE, cat = "Climate"),
  soilw = list(obj = "all_standardized",         key = "volumetric_soil_water_layer_1",     static = FALSE, cat = "Climate"),
  srad  = list(obj = "all_standardized",         key = "surface_solar_radiation_downwards", static = FALSE, cat = "Climate"),
  lai   = list(obj = "all_standardized",         key = "leaf_area_index_low_vegetation",    static = FALSE, cat = "Vegetation"),
  built = list(obj = "GHSL_BUILT_z",             key = NULL,                                static = FALSE, cat = "Settlement"),
  elev  = list(obj = "all_standardized_static",  key = paste0(NTL_area, "_elevation"),      static = TRUE,  cat = "Terrain"),
  slope = list(obj = "all_standardized_static",  key = paste0(NTL_area, "_slope"),          static = TRUE,  cat = "Terrain")
)

align_to_ntl <- function(r) {
  if (!terra::compareGeom(r[[1]], tmpl, stopOnError = FALSE))
    r <- terra::project(r, tmpl, method = "bilinear")
  r
}

cov_hist <- list(); cov_fc <- list(); cov_available <- character(0); cov_is_static <- list()
cat("\n[COV] Loading", length(covariate_sources), "candidate covariates...\n")

for (nm in names(covariate_sources)) {
  src <- covariate_sources[[nm]]
  obj <- tryCatch(get(src$obj, envir = globalenv()), error = function(e) NULL)
  if (is.null(obj)) { cat("  Skip", nm, "-", src$obj, "not in memory\n"); next }
  r <- if (is.null(src$key)) obj else obj[[src$key]]
  if (is.null(r)) { cat("  Skip", nm, "-", src$key, "not in", src$obj, "\n"); next }
  if (is.list(r) && !inherits(r, "SpatRaster")) r <- terra::rast(unname(r))
  
  r <- align_to_ntl(r)
  r_yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
  
  if (src$static) {
    v <- terra::values(r[[1]])[valid_cells]
    if (sum(!is.na(v)) == 0) { cat("  Skip", nm, "- all NA\n"); next }
    cov_hist[[nm]] <- v; cov_fc[[nm]] <- v
    cov_available <- c(cov_available, nm); cov_is_static[[nm]] <- TRUE
    cat(sprintf("  %-6s : static (1 layer)         [%s]\n", nm, src$cat)); next
  }
  
  if (any(is.na(r_yrs))) { cat("  Skip", nm, "- cannot parse years\n"); next }
  h_pos <- match(NTL_hist_years, r_yrs); f_pos <- match(NTL_forecast_years, r_yrs)
  if (any(is.na(h_pos))) { cat("  Skip", nm, "- missing historical years\n"); next }
  if (any(is.na(f_pos))) { cat("  Skip", nm, "- missing forecast years\n");  next }
  h_mat <- terra::values(r[[h_pos]])[valid_cells, , drop = FALSE]
  f_mat <- terra::values(r[[f_pos]])[valid_cells, , drop = FALSE]
  if (sum(!is.na(h_mat[, 1])) == 0) { cat("  Skip", nm, "- all NA\n"); next }
  
  cov_hist[[nm]] <- h_mat; cov_fc[[nm]] <- f_mat
  cov_available <- c(cov_available, nm); cov_is_static[[nm]] <- FALSE
  cat(sprintf("  %-6s : %d historical + %d forecast  [%s]\n", nm, length(h_pos), length(f_pos), src$cat))
}
cat(sprintf("\n[COV] Available for modelling: %d of %d\n", length(cov_available), length(covariate_sources)))
cat("     ", paste(cov_available, collapse = ", "), "\n")
if (length(cov_available) < 2) stop("Fewer than 2 covariates in memory - run ERA5, Terrain, GHSL, CHIRPS first.")


#   PANEL + VIF + CORRELATION SELECTION

ntl_vals <- terra::values(all_rasters_ntl[[NTL_prefix]])[valid_cells, , drop = FALSE]
panel_list <- vector("list", length(NTL_hist_years))
for (i in seq_along(NTL_hist_years)) {
  df <- data.frame(pixel_id = seq_len(n_pixels), x = coords[, 1], y = coords[, 2],
                   year = NTL_hist_years[i], ntl = ntl_vals[, i])
  for (nm in cov_available) df[[nm]] <- if (cov_is_static[[nm]]) cov_hist[[nm]] else cov_hist[[nm]][, i]
  panel_list[[i]] <- df
}
panel <- dplyr::bind_rows(panel_list) %>% dplyr::filter(!is.na(ntl))
for (nm in cov_available) panel <- panel[!is.na(panel[[nm]]), ]
panel <- panel %>%
  dplyr::group_by(pixel_id) %>% dplyr::arrange(year, .by_group = TRUE) %>%
  dplyr::mutate(ntl_lag = dplyr::lag(ntl, 1)) %>% dplyr::ungroup() %>%
  dplyr::filter(!is.na(ntl_lag)) %>% as.data.frame()
panel$year_id <- panel$year - min(NTL_all_years) + 1
panel$time    <- panel$year - min(NTL_hist_years)
cat(sprintf("\n[PANEL] %d rows | %d pixels | %d years\n",
            nrow(panel), dplyr::n_distinct(panel$pixel_id), dplyr::n_distinct(panel$year)))

cat("\n--- VIF selection (threshold >", NTL_vif_max, ") ---\n")
vif_data <- panel[, cov_available, drop = FALSE]
vif_data <- vif_data[stats::complete.cases(vif_data), , drop = FALSE]
if (nrow(vif_data) > 10000) { set.seed(NTL_seed); vif_data <- vif_data[sample.int(nrow(vif_data), 10000), , drop = FALSE] }
remaining   <- cov_available
vif_history <- data.frame(variable = character(), VIF = numeric(), action = character(), stringsAsFactors = FALSE)
repeat {
  if (length(remaining) <= 2) break
  df_vif <- vif_data[, remaining, drop = FALSE]
  df_vif$.dummy <- seq_len(nrow(df_vif))
  v <- car::vif(stats::lm(.dummy ~ ., data = df_vif))
  max_vif <- max(v); max_var <- names(v)[which.max(v)]
  vif_history <- rbind(vif_history, data.frame(variable = max_var, VIF = round(max_vif, 2),
                                               action = if (max_vif > NTL_vif_max) "drop" else "keep", stringsAsFactors = FALSE))
  if (max_vif <= NTL_vif_max) break
  remaining <- setdiff(remaining, max_var)
  cat(sprintf("  Drop %-8s (VIF = %.2f)\n", max_var, max_vif))
}
cat("  Surviving after VIF:", paste(remaining, collapse = ", "), "\n")

cat("\n--- Correlation selection (threshold |r| >", NTL_cor_max, ") ---\n")
cor_mat    <- stats::cor(vif_data[, remaining, drop = FALSE], use = "pairwise.complete.obs")
high_pairs <- which(abs(cor_mat) > NTL_cor_max & abs(cor_mat) < 1, arr.ind = TRUE)
dropped_corr <- character(0)
if (nrow(high_pairs) > 0) {
  high_pairs <- high_pairs[order(-abs(cor_mat[high_pairs])), , drop = FALSE]
  for (k in seq_len(nrow(high_pairs))) {
    v1 <- rownames(cor_mat)[high_pairs[k, 1]]; v2 <- colnames(cor_mat)[high_pairs[k, 2]]
    if (v1 == v2 || !v1 %in% remaining || !v2 %in% remaining) next
    vif_v1 <- vif_history$VIF[vif_history$variable == v1][1]; if (is.na(vif_v1)) vif_v1 <- 1
    vif_v2 <- vif_history$VIF[vif_history$variable == v2][1]; if (is.na(vif_v2)) vif_v2 <- 1
    drop <- if (vif_v1 >= vif_v2) v1 else v2
    cat(sprintf("  Drop %-8s (r = %.2f with %s)\n", drop, cor_mat[v1, v2], setdiff(c(v1, v2), drop)))
    dropped_corr <- c(dropped_corr, drop); remaining <- setdiff(remaining, drop)
  }
} else cat("  No pairs exceed |r| =", NTL_cor_max, "\n")
selected_covs <- remaining
cat(sprintf("\n[SELECTION] Final covariates (%d): %s\n", length(selected_covs), paste(selected_covs, collapse = ", ")))


#   MODEL COMPARISON (train 2000-2018, test 2019-2023) + FORECAST 2024-2030
#   M1 = INLA: ntl_lag + rw2(cov bins) + ar1(year)
#   M2 = INLA: rw2(cov bins) + ar1(year)            (no lag)
#   M3 = INLA: ntl_lag + rw2(cov bins) + linear time (time capped)
#   M5 = Random Forest (quantile RF for the 95% band)
#   M6 = Linear regression (bootstrap for the 95% band)
#   SPDE model excluded (the mesh did not converge on this panel) - documented.

panel_train <- panel[panel$year %in% NTL_train_years, ]
panel_test  <- panel[panel$year %in% NTL_test_years,  ]

bin_train <- panel_train; bin_test <- panel_test
for (v in selected_covs) {
  breaks_v <- unique(stats::quantile(bin_train[[v]], probs = seq(0, 1, length.out = NTL_n_bins + 1), na.rm = TRUE))
  bin_train[[paste0(v, "_bin")]] <- cut(bin_train[[v]], breaks_v, include.lowest = TRUE, labels = FALSE)
  bin_test[[paste0(v, "_bin")]]  <- cut(bin_test[[v]],  breaks_v, include.lowest = TRUE, labels = FALSE)
  bin_train[[paste0(v, "_bin")]][is.na(bin_train[[paste0(v, "_bin")]])] <- 1
  bin_test[[paste0(v, "_bin")]][is.na(bin_test[[paste0(v, "_bin")]])]   <- 1
}

bin_terms  <- paste(sprintf("f(%s_bin, model='rw2', scale.model=TRUE)", selected_covs), collapse = " + ")
formula_m1 <- stats::as.formula(paste0("response ~ -1 + Intercept + ntl_lag + ", bin_terms,
                                       " + f(year_id, model='ar1', values = 1:", length(NTL_all_years), ")"))
formula_m2 <- stats::as.formula(paste0("response ~ -1 + Intercept + ", bin_terms,
                                       " + f(year_id, model='ar1', values = 1:", length(NTL_all_years), ")"))
formula_m3 <- stats::as.formula(paste0("response ~ -1 + Intercept + ntl_lag + time + ", bin_terms))
rf_formula <- stats::as.formula(paste("ntl ~ ntl_lag +", paste(selected_covs, collapse = " + "), "+ time"))
lm_formula <- rf_formula

score_by_year <- function(out) {
  rmse <- out %>% dplyr::group_by(year) %>%
    dplyr::summarise(RMSE = sqrt(mean((ntl - pred)^2, na.rm = TRUE)), .groups = "drop")
  r2 <- out %>% dplyr::group_by(year) %>%
    dplyr::summarise(R2 = 1 - sum((ntl - pred)^2, na.rm = TRUE) /
                       sum((ntl - mean(ntl, na.rm = TRUE))^2, na.rm = TRUE), .groups = "drop")
  list(rmse = rmse$RMSE, r2 = r2$R2, mean_rmse = mean(rmse$RMSE), mean_r2 = mean(r2$R2))
}
inla_effects <- function(d) {
  fx <- data.frame(Intercept = 1, year_id = d$year_id, ntl_lag = d$ntl_lag, time = d$time)
  for (v in selected_covs) fx[[paste0(v, "_bin")]] <- d[[paste0(v, "_bin")]]
  fx
}
inla_run <- function(formula, stk)
  inla(formula, family = "gaussian", data = inla.stack.data(stk),
       control.predictor = list(A = inla.stack.A(stk), compute = TRUE),
       control.compute   = list(config = FALSE),
       control.inla      = list(strategy = "gaussian", int.strategy = "eb"),
       verbose = FALSE, num.threads = NTL_threads)

eval_inla <- function(formula, train_df, test_df) {
  stk_tr  <- inla.stack(data = list(response = train_df$ntl), A = list(1),
                        effects = list(inla_effects(train_df)), tag = "train")
  stk_te  <- inla.stack(data = list(response = NA), A = list(1),
                        effects = list(inla_effects(test_df)), tag = "pred")
  stk_all <- inla.stack(stk_tr, stk_te)
  fit <- inla_run(formula, stk_all)
  out <- test_df; out$pred <- fit$summary.fitted.values[inla.stack.index(stk_all, "pred")$data, "mean"]
  score_by_year(out)
}
eval_ml <- function(model_type, train_df, test_df) {
  if (model_type == "rf") {
    fit  <- ranger(rf_formula, data = train_df, num.trees = 500, seed = 123, verbose = FALSE)
    pred <- predict(fit, data = test_df)$predictions
  } else {
    fit  <- stats::lm(lm_formula, data = train_df)
    pred <- stats::predict(fit, newdata = test_df)
  }
  out <- test_df; out$pred <- pred
  score_by_year(out)
}

cat("\n[NTL] 5-model comparison (train ", min(NTL_train_years), "-", max(NTL_train_years),
    ", test ", min(NTL_test_years), "-", max(NTL_test_years), ")...\n", sep = "")
results <- list()
results[["M1 (Lag + AR1)"]]         <- eval_inla(formula_m1, bin_train, bin_test)
results[["M2 (No Lag + AR1)"]]      <- eval_inla(formula_m2, bin_train, bin_test)
results[["M3 (Lag + Linear Time)"]] <- eval_inla(formula_m3, bin_train, bin_test)
results[["M5 (Random Forest)"]]     <- eval_ml("rf", panel_train, panel_test)
results[["M6 (Linear Regression)"]] <- eval_ml("lm", panel_train, panel_test)

comparison_df <- data.frame(Model     = names(results),
                            Mean_RMSE = sapply(results, `[[`, "mean_rmse"),
                            Mean_R2   = sapply(results, `[[`, "mean_r2"),
                            stringsAsFactors = FALSE) %>% dplyr::arrange(Mean_RMSE)
cat("\n=== Model comparison ===\n"); print(comparison_df, row.names = FALSE)
best_model_name <- comparison_df$Model[1]
best_model_type <- dplyr::case_when(grepl("M1", best_model_name) ~ "m1", grepl("M2", best_model_name) ~ "m2",
                                    grepl("M3", best_model_name) ~ "m3", grepl("M5", best_model_name) ~ "rf",
                                    TRUE ~ "lm")
cat("\n[Best model]", best_model_name, "(type:", best_model_type, ")\n")

# Refit best model on all historical years
panel_hist <- panel[panel$year %in% NTL_hist_years, ]
bin_hist   <- panel_hist; train_breaks <- list()
for (v in selected_covs) {
  b <- unique(stats::quantile(bin_hist[[v]], probs = seq(0, 1, length.out = NTL_n_bins + 1), na.rm = TRUE))
  train_breaks[[v]] <- b
  bin_hist[[paste0(v, "_bin")]] <- cut(bin_hist[[v]], b, include.lowest = TRUE, labels = FALSE)
  bin_hist[[paste0(v, "_bin")]][is.na(bin_hist[[paste0(v, "_bin")]])] <- 1
}
time_cap <- max(panel_hist$time, na.rm = TRUE)

if (best_model_type %in% c("m1", "m2", "m3")) {
  formula_final <- switch(best_model_type, m1 = formula_m1, m2 = formula_m2, m3 = formula_m3)
  stk_hist  <- inla.stack(data = list(response = bin_hist$ntl), A = list(1),
                          effects = list(inla_effects(bin_hist)), tag = "hist")
  fit_final <- inla_run(formula_final, stk_hist)
} else if (best_model_type == "rf") {
  fit_final <- ranger(rf_formula, data = panel_hist, num.trees = 1000, seed = 123,
                      verbose = FALSE, quantreg = TRUE)
} else {
  fit_final <- stats::lm(lm_formula, data = panel_hist)
}

# Recursive forecast 2024-2030 (each year's forecast is next year's lag)
to_rast <- function(v, nm) { r <- tmpl; terra::values(r) <- NA; r[valid_cells] <- v; names(r) <- nm; r }
last_ntl <- data.frame(pixel_id = seq_len(n_pixels), ntl_lag = ntl_vals[, length(NTL_hist_years)])
fc_list  <- list()
for (k in seq_along(NTL_forecast_years)) {
  yr <- NTL_forecast_years[k]
  cat(sprintf("\n[NTL] Forecasting %d...\n", yr))
  df <- data.frame(pixel_id = seq_len(n_pixels), x = coords[, 1], y = coords[, 2], year = yr)
  for (nm in cov_available) df[[nm]] <- if (cov_is_static[[nm]]) cov_fc[[nm]] else cov_fc[[nm]][, k]
  df <- dplyr::left_join(df, last_ntl, by = "pixel_id")
  df <- df[stats::complete.cases(df[, c("ntl_lag", selected_covs)]), ]
  df$year_id <- pmin(yr - min(NTL_all_years) + 1, length(NTL_hist_years))   # AR1 kept in observed range
  df$time    <- pmin(yr - min(NTL_hist_years), time_cap)                     # time capped
  for (v in selected_covs) {
    df[[paste0(v, "_bin")]] <- cut(df[[v]], train_breaks[[v]], include.lowest = TRUE, labels = FALSE)
    df[[paste0(v, "_bin")]][is.na(df[[paste0(v, "_bin")]])] <- 1
  }
  
  if (best_model_type %in% c("m1", "m2", "m3")) {
    stk_p   <- inla.stack(data = list(response = NA), A = list(1), effects = list(inla_effects(df)), tag = "pred")
    stk_all <- inla.stack(stk_hist, stk_p)
    pred    <- inla_run(formula_final, stk_all)
    sv <- pred$summary.fitted.values[inla.stack.index(stk_all, "pred")$data, ]
    df$fit_mean <- sv[, "mean"]; df$fit_sd <- sv[, "sd"]
    df$fit_lower <- sv[, "0.025quant"]; df$fit_upper <- sv[, "0.975quant"]
  } else if (best_model_type == "rf") {
    pred_data   <- df[, c("ntl_lag", selected_covs, "time")]
    df$fit_mean <- predict(fit_final, data = pred_data)$predictions
    q <- predict(fit_final, data = pred_data, type = "quantiles", quantiles = c(0.025, 0.5, 0.975))$predictions
    df$fit_lower <- q[, 1]; df$fit_upper <- q[, 3]
    df$fit_sd    <- (df$fit_upper - df$fit_lower) / (2 * stats::qnorm(0.975))
  } else {
    df$fit_mean <- stats::predict(fit_final, newdata = df)
    set.seed(123)
    y_hat <- as.numeric(stats::model.matrix(lm_formula, data = transform(df, ntl = 0)) %*% stats::coef(fit_final))
    res   <- stats::residuals(fit_final)
    boot  <- replicate(100L, {
      y_b   <- y_hat + sample(res, length(y_hat), replace = TRUE)
      fit_b <- stats::lm(lm_formula, data = data.frame(ntl = y_b, df[, c("ntl_lag", selected_covs, "time")]))
      as.numeric(stats::predict(fit_b, newdata = df))
    })
    df$fit_sd    <- apply(boot, 1, stats::sd)
    df$fit_lower <- apply(boot, 1, stats::quantile, 0.025, na.rm = TRUE)
    df$fit_upper <- apply(boot, 1, stats::quantile, 0.975, na.rm = TRUE)
  }
  # NTL cannot be negative
  df$fit_mean  <- pmax(df$fit_mean, 0); df$fit_lower <- pmax(df$fit_lower, 0)
  df$fit_upper <- pmax(df$fit_upper, df$fit_mean)
  
  fill_v <- function(col) { v <- rep(NA_real_, n_pixels); v[df$pixel_id] <- df[[col]]; v }
  r_mean <- NTL_fill_gaps(to_rast(fill_v("fit_mean"),  paste0(NTL_prefix, "_", yr)))
  r_sd   <- NTL_fill_gaps(to_rast(fill_v("fit_sd"),    paste0(NTL_prefix, "_", yr, "_sd")))
  r_lo   <- NTL_fill_gaps(to_rast(fill_v("fit_lower"), paste0(NTL_prefix, "_", yr, "_lower95")))
  r_hi   <- NTL_fill_gaps(to_rast(fill_v("fit_upper"), paste0(NTL_prefix, "_", yr, "_upper95")))
  fc_list[[as.character(yr)]] <- lapply(list(mean = r_mean, sd = r_sd, lower = r_lo, upper = r_hi), NTL_in_mem)
  
  # next year's lag = this year's (gap-filled) forecast for every land cell
  last_ntl <- data.frame(pixel_id = seq_len(n_pixels), ntl_lag = terra::values(r_mean)[valid_cells])
}

all_forecasts_ntl <- stats::setNames(list(
  terra::rast(lapply(fc_list, `[[`, "mean")),  terra::rast(lapply(fc_list, `[[`, "sd")),
  terra::rast(lapply(fc_list, `[[`, "lower")), terra::rast(lapply(fc_list, `[[`, "upper"))),
  paste0(NTL_prefix, c("", "_sd", "_lower", "_upper")))

par(mfrow = c(1, length(NTL_forecast_years)), mar = c(2, 2, 2.5, 2))
for (k in seq_along(NTL_forecast_years)) {
  r <- fc_list[[k]]$mean; rng <- terra::global(r, c("min", "max"), na.rm = TRUE)[1, ]
  terra::plot(r, main = paste0("NTL - ", NTL_forecast_years[k]), col = hcl.colors(100, "Inferno"),
              axes = FALSE, box = FALSE, legend = FALSE)
  legend("bottomright", bty = "n", cex = 0.7, inset = 0.01, legend = sprintf("%.2f - %.2f", rng$min, rng$max))
}
par(mfrow = c(1, 1))

# results kept in memory (no csv / rds written)
NTL_model_comparison <- comparison_df
NTL_forecast_results <- list(
  comparison_df = comparison_df, best_model_name = best_model_name, best_model_type = best_model_type,
  vif_history = vif_history, dropped_corr = dropped_corr, selected_covs = selected_covs,
  n_bins = NTL_n_bins, time_cap = time_cap, forecast_years = NTL_forecast_years,
  historical_years = NTL_hist_years, train_years = NTL_train_years, test_years = NTL_test_years,
  forecast_summary = data.frame(
    year       = NTL_forecast_years,
    mean_mean  = sapply(fc_list, function(x) terra::global(x$mean,  "mean", na.rm = TRUE)[1, 1]),
    sd_mean    = sapply(fc_list, function(x) terra::global(x$sd,    "mean", na.rm = TRUE)[1, 1]),
    lower_mean = sapply(fc_list, function(x) terra::global(x$lower, "mean", na.rm = TRUE)[1, 1]),
    upper_mean = sapply(fc_list, function(x) terra::global(x$upper, "mean", na.rm = TRUE)[1, 1]),
    row.names = NULL),
  model_exclusion_note = paste0("SPDE model excluded from the comparison: fmesher mesh failed to converge ",
                                "on the NTL panel. Documented in the release metadata as a known limitation."))
cat("\n=== NTL forecast national means ===\n")
print(round(NTL_forecast_results$forecast_summary, 4), row.names = FALSE)


#  STANDARDIZE 2000-2030 (transform by skewness; baseline 2000-2023)

clean_raster <- function(r) { r[!is.finite(r)] <- NA; r }
select_best_transform <- function(stack_hist, sample_size = 50000) {
  vals <- as.vector(terra::values(stack_hist)); vals <- vals[is.finite(vals)]
  if (!length(vals)) return(list(transform = "raw", suf = "_standardized"))
  set.seed(NTL_seed)
  if (length(vals) > sample_size) vals <- sample(vals, sample_size)
  skewness <- function(x) { m2 <- mean((x - mean(x))^2); m3 <- mean((x - mean(x))^3)
  if (m2 == 0) 0 else m3 / m2^1.5 }
  s_raw <- abs(skewness(vals)); can_pos <- min(vals, na.rm = TRUE) >= 0
  opts  <- c(raw = s_raw)
  if (can_pos) opts <- c(opts, log1p = abs(skewness(log1p(vals))), sqrt = abs(skewness(sqrt(vals))))
  best  <- names(opts)[which.min(opts)]
  if (s_raw < 0.5 || (best != "raw" && (s_raw - min(opts)) < 0.2))
    return(list(transform = "raw", suf = "_standardized"))
  list(transform = best, suf = paste0("_", best, "_standardized"))
}

all_standardized_ntl <- list(); NTL_std_table <- NULL
for (var in names(all_rasters_ntl)) {
  cat("\n[NTL-STD]", var, "\n")
  hist_stack <- all_rasters_ntl[[var]]
  hist_yrs   <- as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(hist_stack)))
  fc_stack   <- all_forecasts_ntl[[var]]
  fc_yrs     <- as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(fc_stack)))
  combined   <- c(hist_stack, fc_stack); combined_yrs <- c(hist_yrs, fc_yrs)
  ord <- order(combined_yrs); combined <- combined[[ord]]; combined_yrs <- combined_yrs[ord]
  combined_clean <- terra::app(combined, clean_raster)
  
  hist_idx <- which(combined_yrs %in% NTL_hist_years)
  tr <- select_best_transform(combined_clean[[hist_idx]])
  combined_trans <- switch(tr$transform,
                           "log1p" = terra::app(combined_clean, log1p),
                           "sqrt"  = terra::app(combined_clean, sqrt),
                           combined_clean)
  # one mean and SD pooled over all land pixels and all baseline years
  bv <- as.vector(terra::values(combined_trans[[hist_idx]])); bv <- bv[is.finite(bv)]
  hist_mean <- mean(bv); hist_sd <- stats::sd(bv); rm(bv)
  if (!is.finite(hist_sd) || hist_sd == 0) stop(var, ": SD is 0 - cannot standardize")
  
  combined_std <- NTL_in_mem((combined_trans - hist_mean) / hist_sd)
  names(combined_std) <- paste0(var, "_", combined_yrs, tr$suf)   # e.g. ETH_ntl_2010_log1p_standardized
  bz <- as.vector(terra::values(combined_std[[hist_idx]])); bz <- bz[is.finite(bz)]
  stopifnot(abs(mean(bz)) < 1e-3, abs(stats::sd(bz) - 1) < 1e-3); rm(bz)
  all_standardized_ntl[[var]] <- combined_std
  NTL_std_table <- rbind(NTL_std_table, data.frame(
    covariate = var, transform = tr$transform,
    baseline = paste(range(NTL_hist_years), collapse = "-"),
    mean = hist_mean, sd = hist_sd, layers = terra::nlyr(combined_std), check_z = "mean 0 / SD 1 OK"))
}
stopifnot(terra::nlyr(all_standardized_ntl[[NTL_prefix]]) == length(NTL_all_years),
          terra::compareGeom(all_standardized_ntl[[NTL_prefix]], tmpl, stopOnError = FALSE))
print(NTL_std_table, row.names = FALSE)

# tidy: remove temporary folder and working objects (keeps names free for later chunks)
if (!isTRUE(NTL_keep_temp)) unlink(NTL_tmp, recursive = TRUE)
rm(list = intersect(ls(), c("panel", "panel_list", "panel_train", "panel_test", "panel_hist",
                            "bin_train", "bin_test", "bin_hist", "df", "df_vif", "vif_data", "cov_hist", "cov_fc",
                            "results", "fit_final", "stk_hist", "stk_all", "stk_p", "pred", "fc_list", "last_ntl",
                            "ntl_vals", "combined", "combined_clean", "combined_trans", "combined_std", "hist_stack",
                            "fc_stack", "r", "r_mean", "r_sd", "r_lo", "r_hi", "q", "boot", "sv")))
message("NTL done - in memory: all_rasters_ntl (2000-2023), all_forecasts_ntl (2024-2030 mean/sd/lower/upper), ",
        "all_standardized_ntl (2000-2030), NTL_forecast_results, NTL_std_table. Nothing saved.")





#==============================================================================
#  7. NDVI HISTORICAL 2000-2025, 5 km  
#==============================================================================

# Google Earth Engine account
#   TRUE  -> download MODIS NDVI from GEE and resample to template_5km
#   FALSE -> skip GEE, download ready 5-km files from Zenodo (2000-2025)
#   Free account + project id: https://code.earthengine.google.com/register
has_gee_account <- FALSE
gee_project     <- "if-TRUE-insert-project-id-starting-with-ee-"   # <- paste YOUR project id, e.g. "ee-yourname"

if (!exists("template_5km")) stop("template_5km not in memory - run Chunk 1 first.")
if (!exists("national_boundary")) {
  if (exists("natinal_boundary")) national_boundary <- natinal_boundary
  else stop("national_boundary not in memory - run Chunk 1 first.")
}
use_gee <- isTRUE(has_gee_account)
if (use_gee && (!nzchar(gee_project) || grepl("insert", gee_project)))
  stop("has_gee_account = TRUE: paste your GEE project id in gee_project ",
       "(e.g. \"ee-yourname\"), or set has_gee_account <- FALSE to use Zenodo.")
cat("[NDVI] route:", if (use_gee) paste0("GEE download + resample to 5 km (project ", gee_project, ")")
    else "Zenodo download (ready 5-km files, no resampling)", "\n")
`%||%` <- function(a, b) if (is.null(a)) b else a
options(timeout = max(3600, getOption("timeout")))
tmpl <- template_5km
# ISO3 from Chunk 1 ("area" is also a terra function, so check it is text)
NDVI_area   <- if (exists("area") && is.character(area)) toupper(area) else "ETH"
NDVI_prefix <- paste0(NDVI_area, "_NDVI")


#  SETTINGS  (edit here only)

NDVI_version        <- "v1.1.0"
NDVI_hist_years     <- 2000:2025
NDVI_forecast_years <- 2026:2030
NDVI_all_years      <- 2000:2030
NDVI_baseline_years <- 2000:2025
NDVI_seed           <- 20260829
NDVI_limits         <- c(-0.2, 1)   # physical NDVI range for 5-km annual means

# GEE route
NDVI_gee_collection <- "MODIS/061/MOD13A2"   # 16-day, 1 km
NDVI_gee_scale_m    <- 1000
NDVI_gee_max_qa     <- 1L                     # SummaryQA: 0 good, 1 marginal
NDVI_resample       <- "average"              # 1 km -> 5 km: mean of all 1-km cells

# Zenodo route: historical 5-km NDVI (2000-2025 are used)
NDVI_zenodo_record  <- if (exists("zenodo_record_id")) zenodo_record_id else "24542787"
NDVI_zenodo_file    <- "ndvi_5km_v1.0.0.zip"   # contains mean/ETH_NDVI_5km_<year>.tif

# Temporary download folder (deleted at the end; nothing is kept on disk)
NDVI_tmp <- file.path(tempdir(), paste0("NDVI_", Sys.getpid()))
dir.create(NDVI_tmp, recursive = TRUE, showWarnings = FALSE)


# HELPERS

last_year  <- function(x) {                       # last 19xx/20xx in a name
  m <- regmatches(x, gregexpr("(19|20)\\d{2}", x))
  vapply(m, function(v) if (length(v)) as.integer(v[length(v)]) else NA_integer_, integer(1))
}
NDVI_readable <- function(f) isTRUE(tryCatch(any(is.finite(terra::values(terra::rast(f)))),
                                             error = function(e) FALSE))
NDVI_in_mem <- function(r)                              # works with old and new terra
  if (exists("toMemory", where = asNamespace("terra"), inherits = FALSE)) terra::toMemory(r) else r + 0
NDVI_to_template <- function(r, method = "bilinear") {   # result held in memory
  if (!terra::compareGeom(r, tmpl, stopOnError = FALSE))
    r <- terra::project(r, tmpl, method = method)
  NDVI_in_mem(terra::mask(r, tmpl))
}
NDVI_clamp <- function(r) terra::clamp(r, NDVI_limits[1], NDVI_limits[2], values = TRUE)
NDVI_fill_gaps <- function(r, max_iter = 10) {
  for (i in seq_len(max_iter)) {
    if (terra::global(!is.na(tmpl) & is.na(r), "sum", na.rm = TRUE)[1, 1] == 0) break
    r <- terra::focal(r, w = 3, fun = "mean", na.policy = "only", na.rm = TRUE)
  }
  terra::mask(r, tmpl)
}
# NDVI stored as integers x 10000 (MODIS convention) -> NDVI units
NDVI_fix_scale <- function(r) {
  mx <- terra::global(r, "max", na.rm = TRUE)[1, 1]
  if (is.finite(mx) && mx > 1.5) r <- r * 1e-4
  r
}


#  STEP 1 - HISTORICAL NDVI 2000-2025 (download only the historical years)
NDVI_hist_list <- list()

if (use_gee) {
  
  # WITH GEE ACCOUNT: annual mean of good-quality 16-day composites
  # (MODIS starts 18 Feb 2000, so the 2000 mean has no January composites)
  reticulate::py_require(c("earthengine-api", "numpy"))
  suppressPackageStartupMessages(library(rgee))
  ee <- reticulate::import("ee")
  tryCatch(ee$Initialize(project = gee_project), error = function(e) {
    ee$Authenticate(auth_mode = "localhost"); ee$Initialize(project = gee_project)
  })
  
  e4326  <- terra::ext(terra::project(terra::as.polygons(terra::ext(tmpl), crs = terra::crs(tmpl)),
                                      "EPSG:4326"))
  region <- ee$Geometry$Rectangle(c(e4326$xmin - 0.5, e4326$ymin - 0.5,
                                    e4326$xmax + 0.5, e4326$ymax + 0.5))
  
  NDVI_annual_image <- function(yr) {
    s <- ee$Date$fromYMD(as.integer(yr), 1L, 1L); e <- s$advance(1L, "year")
    ee$ImageCollection(NDVI_gee_collection)$filterDate(s, e)$
      map(ee_utils_pyfunc(function(img)
        img$select("NDVI")$updateMask(img$select("SummaryQA")$lte(NDVI_gee_max_qa))))$
      mean()$multiply(0.0001)$rename("NDVI")$toFloat()
  }
  
  # GEE computes each annual mean (~23 composites at 1 km) on request: ~1-3 min per year,
  # so 26 years take roughly 30-60 min. Progress is printed for every year.
  t_all <- Sys.time()
  for (yr in NDVI_hist_years) {
    f  <- file.path(NDVI_tmp, sprintf("NDVI_%d_native.tif", yr))
    ok <- FALSE; t_yr <- Sys.time()
    message(sprintf("NDVI %d: GEE is computing the annual mean ...", yr))
    for (attempt in 1:3) {
      url <- tryCatch(NDVI_annual_image(yr)$getDownloadURL(list(
        region = region, scale = NDVI_gee_scale_m, crs = "EPSG:4326", format = "GEO_TIFF")),
        error = function(e) { message("  GEE error: ", conditionMessage(e)); NULL })
      if (!is.null(url)) {
        try(utils::download.file(url, f, mode = "wb", quiet = TRUE, method = "libcurl"), silent = TRUE)
        if (file.exists(f) && NDVI_readable(f)) { ok <- TRUE; break }
      }
      if (file.exists(f)) file.remove(f)
      Sys.sleep(5 * attempt)
    }
    if (!ok) stop("NDVI ", yr, ": GEE download failed after 3 attempts - re-run.")
    r <- NDVI_clamp(NDVI_to_template(terra::rast(f), method = NDVI_resample))
    names(r) <- paste0(NDVI_prefix, "_", yr)
    NDVI_hist_list[[as.character(yr)]] <- r
    unlink(f)                                          # nothing kept on disk
    n_done <- which(NDVI_hist_years == yr)
    el     <- as.numeric(difftime(Sys.time(), t_all, units = "mins"))
    cat(sprintf("NDVI %d downloaded (GEE) in %.1f min | %d/%d done | about %.0f min left\n",
                yr, as.numeric(difftime(Sys.time(), t_yr, units = "mins")), n_done,
                length(NDVI_hist_years), el / n_done * (length(NDVI_hist_years) - n_done)))
  }
  
} else {
  
  # WITHOUT GEE ACCOUNT: ready 5-km files from Zenodo (Ethiopia only)
  if (NDVI_area != "ETH")
    stop("The Zenodo NDVI files cover Ethiopia only (study area here: ", NDVI_area,
         "). Set has_gee_account <- TRUE and gee_project to download NDVI ",
         "for this area from Google Earth Engine.")
  rec <- jsonlite::fromJSON(sprintf("https://zenodo.org/api/records/%s", NDVI_zenodo_record),
                            simplifyVector = FALSE)
  rec_files <- vapply(rec$files, function(f) f$key, character(1))
  rec_sizes <- setNames(vapply(rec$files, function(f) as.numeric(f$size %||% NA), numeric(1)), rec_files)
  if (!NDVI_zenodo_file %in% rec_files)
    stop(NDVI_zenodo_file, " not found in Zenodo record ", NDVI_zenodo_record,
         ". Files in the record:\n  ", paste(rec_files, collapse = "\n  "))
  zip_file <- file.path(NDVI_tmp, NDVI_zenodo_file)
  
  # same download helper as ERA5 (zip_ok + zenodo_download), with one addition:
  # if the connection drops, the next attempt continues from where it stopped
  rec_id <- NDVI_zenodo_record
  zip_ok <- function(f, size) {
    file.exists(f) && file.size(f) > 0 && (is.na(size) || file.size(f) == size) &&
      !inherits(try(utils::unzip(f, list = TRUE), silent = TRUE), "try-error")
  }
  zenodo_download <- function(zname, dest, tries = 15) {
    size <- rec_sizes[[zname]]
    if (zip_ok(dest, size)) return(invisible(dest))
    url  <- sprintf("https://zenodo.org/records/%s/files/%s?download=1", rec_id, zname)
    part <- paste0(dest, ".part")
    for (i in seq_len(tries)) {
      have <- if (file.exists(part)) file.size(part) else 0
      message(sprintf("Downloading %s: %.1f of %.1f MB, attempt %d", zname, have / 1e6, size / 1e6, i))
      h <- curl::new_handle(connecttimeout = 60, low_speed_limit = 500, low_speed_time = 60)
      if (have > 0) curl::handle_setopt(h, resume_from_large = have)   # ask only for the rest
      chunk <- paste0(part, ".chunk"); con <- file(chunk, open = "wb")
      tryCatch(curl::curl_fetch_stream(url, function(x) writeBin(x, con), handle = h),
               error = function(e) message("  connection dropped - continuing"),
               finally = close(con))                 # always closed, even if interrupted
      if (identical(curl::handle_data(h)$status_code, 206L) && have > 0) {
        out <- file(part, open = "ab"); writeBin(readBin(chunk, "raw", file.size(chunk)), out); close(out)
      } else if (file.size(chunk) > 0) file.rename(chunk, part)
      unlink(chunk)
      if (zip_ok(part, size)) { file.rename(part, dest); return(invisible(dest)) }
      if (!is.na(size) && file.size(part) > size) unlink(part)       # broken -> start again
      Sys.sleep(min(30, 3 * i))
    }
    unlink(part)
    stop("Could not download ", zname, " from Zenodo after ", tries, " attempts. ",
         "Check the internet connection and run the chunk again.")
  }
  zenodo_download(NDVI_zenodo_file, zip_file)
  
  # Zenodo can only send the whole zip; from it ONLY the historical mean rasters
  # (.../mean/ETH_NDVI_5km_<2000-2025>.tif) are unzipped - lower/upper/sd/forecast are ignored
  ent  <- utils::unzip(zip_file, list = TRUE)$Name
  ent  <- ent[grepl("(^|/)mean/.*\\.tif$", ent, ignore.case = TRUE)]
  yrs  <- last_year(basename(ent))
  keep <- ent[!is.na(yrs) & yrs %in% NDVI_hist_years]
  keep <- keep[!duplicated(last_year(basename(keep)))]
  if (!length(keep)) {
    print(head(utils::unzip(zip_file, list = TRUE)$Name, 10))
    stop("No mean/ETH_NDVI_5km_<2000-2025>.tif inside ", NDVI_zenodo_file)
  }
  ex_dir <- file.path(NDVI_tmp, "unzipped")
  utils::unzip(zip_file, files = keep, exdir = ex_dir)
  for (e in keep) {
    yr <- last_year(basename(e))
    r  <- NDVI_clamp(NDVI_to_template(NDVI_fix_scale(terra::rast(file.path(ex_dir, e)))))
    names(r) <- paste0(NDVI_prefix, "_", yr)
    NDVI_hist_list[[as.character(yr)]] <- r
  }
  unlink(c(zip_file, ex_dir), recursive = TRUE)        # nothing kept on disk
}

miss <- setdiff(as.character(NDVI_hist_years), names(NDVI_hist_list))
if (length(miss)) stop("Missing NDVI years: ", paste(miss, collapse = ", "))
cat(sprintf("NDVI historical: %d / %d years on the 5-km grid (in memory)\n",
            length(NDVI_hist_list), length(NDVI_hist_years)))


#  FILL MISSING LAND CELLS + PLAUSIBILITY CHECK

n_fixed <- 0
for (yr in as.character(NDVI_hist_years)) {
  r <- NDVI_hist_list[[yr]]
  if (terra::global(!is.na(tmpl) & is.na(r), "sum", na.rm = TRUE)[1, 1] == 0) next
  r <- NDVI_clamp(NDVI_fill_gaps(r)); names(r) <- paste0(NDVI_prefix, "_", yr)
  NDVI_hist_list[[yr]] <- r; n_fixed <- n_fixed + 1
}
cat(sprintf("NDVI: %d years gap-filled\n", n_fixed))

NDVI_hist <- terra::rast(unname(NDVI_hist_list[as.character(NDVI_hist_years)]))
names(NDVI_hist) <- paste0(NDVI_prefix, "_", NDVI_hist_years)
rm(NDVI_hist_list)
gm <- terra::global(NDVI_hist, "mean", na.rm = TRUE)[, 1]
cat(sprintf("NDVI national mean 2000-2025: %.3f (range of years %.3f - %.3f)\n",
            mean(gm), min(gm), max(gm)))
if (mean(gm) < 0.02 || mean(gm) > 0.9)       # wide enough for deserts and forests
  stop("NDVI national mean outside [0.02, 0.90] - check units / scale factor.")

#  NDVI FORECAST 2026-2030 + STANDARDIZATION, 5 km

#  INPUTS FROM MEMORY

suppressPackageStartupMessages({ library(terra); library(Matrix) })
if (!all(vapply(c("NDVI_hist", "NDVI_fill_gaps", "NDVI_clamp", "last_year", "NDVI_prefix"),
                exists, logical(1))))
  stop("NDVI_hist not in memory - run the NDVI historical part above first.")
if (!exists("template_5km")) stop("template_5km not in memory - run Chunk 1 first.")
tmpl <- template_5km
stopifnot(terra::nlyr(NDVI_hist) == length(NDVI_hist_years),
          terra::compareGeom(NDVI_hist, tmpl, stopOnError = FALSE))


#   FORECAST + STANDARDIZATION SETTINGS  (edit here only)
# Forecast model
NDVI_vif_max        <- 10      # drop covariates with VIF above this (one at a time)
NDVI_backtest       <- TRUE    # fit 2000-2020, predict 2021-2025, report skill
NDVI_backtest_split <- 2020
NDVI_threads        <- "4:1"

# Standardization: "global" (one mean/SD over all land pixel-years, like
# CHIRPS and GHSL) or "pixel" (per-pixel mean/SD; removes spatial contrast)
NDVI_STANDARDIZE    <- "global"
NDVI_z_cap          <- 5       # cap |z| (applied to all years)

# Standardized covariates used to forecast NDVI.
#   obj    = object in memory; key = element of that object (NULL = the object)
#   static = TRUE -> one layer, repeated for every year
#   Each non-static covariate must give 31 layers for 2000-2030.
NDVI_covariate_defs <- list(
  temp   = list(obj = "all_standardized", key = "2m_temperature",                    static = FALSE),
  dewpt  = list(obj = "all_standardized", key = "2m_dewpoint_temperature",           static = FALSE),
  skin   = list(obj = "all_standardized", key = "skin_temperature",                  static = FALSE),
  soil1  = list(obj = "all_standardized", key = "volumetric_soil_water_layer_1",     static = FALSE),
  soil2  = list(obj = "all_standardized", key = "volumetric_soil_water_layer_2",     static = FALSE),
  soil3  = list(obj = "all_standardized", key = "volumetric_soil_water_layer_3",     static = FALSE),
  soil4  = list(obj = "all_standardized", key = "volumetric_soil_water_layer_4",     static = FALSE),
  srad   = list(obj = "all_standardized", key = "surface_solar_radiation_downwards", static = FALSE),
  sp     = list(obj = "all_standardized", key = "surface_pressure",                  static = FALSE),
  laih   = list(obj = "all_standardized", key = "leaf_area_index_high_vegetation",   static = FALSE),
  lail   = list(obj = "all_standardized", key = "leaf_area_index_low_vegetation",    static = FALSE),
  tprec  = list(obj = "all_standardized", key = "total_precipitation",               static = FALSE),
  evap   = list(obj = "all_standardized", key = "total_evaporation",                 static = FALSE),
  runoff = list(obj = "all_standardized", key = "runoff",                            static = FALSE),
  blh    = list(obj = "all_standardized", key = "boundary_layer_height",             static = FALSE),
  tcwv   = list(obj = "all_standardized", key = "total_column_water_vapour",         static = FALSE),
  u10    = list(obj = "all_standardized", key = "10m_u_component_of_wind",           static = FALSE),
  v10    = list(obj = "all_standardized", key = "10m_v_component_of_wind",           static = FALSE),
  tcc    = list(obj = "all_standardized", key = "total_cloud_cover",                 static = FALSE),
  chirps = list(obj = "CHIRPS_Rainfall_standardized", key = NULL,                    static = FALSE),
  spi3   = list(obj = "CHIRPS_SPI3_standardized",     key = NULL,                    static = FALSE),
  elev   = list(obj = "all_standardized_static", key = paste0(NDVI_area, "_elevation"), static = TRUE),
  slope  = list(obj = "all_standardized_static", key = paste0(NDVI_area, "_slope"),     static = TRUE),
  ntl    = list(obj = "all_standardized_ntl",    key = paste0(NDVI_area, "_ntl"),       static = FALSE),
  built  = list(obj = "GHSL_BUILT_z",            key = NULL,                         static = FALSE)
)
NDVI_skip_missing_covariates <- TRUE   # FALSE = stop if any covariate is missing


#  FORECAST 2026-2030 FROM THE STANDARDIZED COVARIATES
#  Collect covariates as 31-layer stacks (2000-2030) 
NDVI_get_covariate <- function(def, years = NDVI_all_years) {
  if (!exists(def$obj, envir = .GlobalEnv)) return(NULL)
  o <- get(def$obj, envir = .GlobalEnv)
  r <- if (is.null(def$key)) o else o[[def$key]]
  if (is.null(r)) return(NULL)
  if (is.list(r) && !inherits(r, "SpatRaster")) r <- terra::rast(unname(r))
  if (!terra::compareGeom(r, tmpl, stopOnError = FALSE))
    r <- terra::project(r, tmpl, method = "bilinear")
  r <- terra::mask(r, tmpl)
  if (isTRUE(def$static)) return(terra::rast(rep(list(r[[1]]), length(years))))
  yrs <- last_year(names(r))
  if (!anyNA(yrs) && all(years %in% yrs)) r <- r[[match(years, yrs)]]  # order by year
  if (terra::nlyr(r) != length(years))
    stop(def$obj, if (!is.null(def$key)) paste0("$", def$key), ": ", terra::nlyr(r),
         " layers, need ", length(years), " (", min(years), "-", max(years), ")")
  r
}

NDVI_cov <- list(); missing_cov <- character()
for (nm in names(NDVI_covariate_defs)) {
  r <- NDVI_get_covariate(NDVI_covariate_defs[[nm]])
  if (is.null(r)) missing_cov <- c(missing_cov, nm) else NDVI_cov[[nm]] <- r
}
if (length(missing_cov)) {
  msg <- paste0("Covariates not in memory: ", paste(missing_cov, collapse = ", "))
  if (NDVI_skip_missing_covariates) warning(msg, " - forecasting without them.") else stop(msg)
}
if (length(NDVI_cov) < 2) stop("Fewer than 2 covariates available for the NDVI forecast.")
cat("NDVI forecast covariates available:", paste(names(NDVI_cov), collapse = ", "), "\n")

# Long table: one row per land cell x year 
land_cells <- which(!is.na(terra::values(tmpl, mat = FALSE)))
xy_land    <- terra::xyFromCell(tmpl, land_cells)
NDVI_long <- function(years) {
  idx <- match(years, NDVI_all_years)
  X <- sapply(NDVI_cov, function(r) as.vector(terra::values(r[[idx]])[land_cells, ]))
  data.frame(cell = rep(seq_along(land_cells), times = length(years)),
             year = rep(years, each = length(land_cells)), X)
}
ndvi_vals <- as.vector(terra::values(NDVI_hist)[land_cells, ])
D_hist    <- NDVI_long(NDVI_hist_years)
D_hist$ndvi <- ndvi_vals
D_fc      <- NDVI_long(NDVI_forecast_years)

#  VIF screening on the historical data (drop the worst one at a time) 
NDVI_vif <- function(d, vars) {
  vapply(vars, function(v) {
    r2 <- summary(stats::lm(stats::reformulate(setdiff(vars, v), v), data = d))$r.squared
    1 / max(1 - r2, 1e-8)
  }, numeric(1))
}
set.seed(NDVI_seed)
vif_sample <- D_hist[sample(nrow(D_hist), min(nrow(D_hist), 2e5)), ]
vif_sample <- vif_sample[stats::complete.cases(vif_sample), ]
keep_vars  <- names(NDVI_cov)
keep_vars  <- keep_vars[vapply(keep_vars, function(v) stats::sd(vif_sample[[v]]) > 0, logical(1))]
vif_log    <- list()
repeat {
  if (length(keep_vars) < 2) break
  vif <- NDVI_vif(vif_sample, keep_vars)
  vif_log[[length(vif_log) + 1]] <- data.frame(step = length(vif_log) + 1,
                                               variable = names(vif), vif = round(vif, 2))
  if (max(vif) <= NDVI_vif_max) break
  message(sprintf("  VIF: dropping %-8s (VIF = %.1f)", names(which.max(vif)), max(vif)))
  keep_vars <- setdiff(keep_vars, names(which.max(vif)))
}
NDVI_vif_steps <- do.call(rbind, vif_log)
cat("NDVI forecast covariates after VIF <=", NDVI_vif_max, ":",
    paste(keep_vars, collapse = ", "), "\n")

#   Spatial regression: z_NDVI = b0 + X b + u(s) + e  (R-INLA SPDE) 
NDVI_fit_predict <- function(train, pred, vars) {
  suppressPackageStartupMessages({ library(INLA); library(fmesher) })
  train <- train[stats::complete.cases(train[, c("ndvi", vars)]), ]
  pred  <- pred[stats::complete.cases(pred[, vars]), ]
  mu <- mean(train$ndvi); sdv <- stats::sd(train$ndvi)
  train$z <- (train$ndvi - mu) / sdv
  
  mesh <- fm_mesh_2d_inla(loc = xy_land, max.edge = c(80000, 200000),
                          cutoff = 20000, offset = c(150000, 250000))
  spde <- inla.spde2.pcmatern(mesh, alpha = 2, prior.range = c(50000, 0.5),
                              prior.sigma = c(1, 0.01))
  A_all <- inla.spde.make.A(mesh, loc = xy_land)
  stk_tr <- inla.stack(data = list(z = train$z), A = list(A_all[train$cell, ], 1),
                       effects = list(u = seq_len(spde$n.spde),
                                      data.frame(Intercept = 1, train[, vars, drop = FALSE])),
                       tag = "train")
  stk_pr <- inla.stack(data = list(z = rep(NA_real_, nrow(pred))),
                       A = list(A_all[pred$cell, ], 1),
                       effects = list(u = seq_len(spde$n.spde),
                                      data.frame(Intercept = 1, pred[, vars, drop = FALSE])),
                       tag = "pred")
  stk <- inla.stack(stk_tr, stk_pr)
  form <- stats::as.formula(paste("z ~ -1 + Intercept +", paste(vars, collapse = " + "),
                                  "+ f(u, model = spde)"))
  INLA::inla.setOption(num.threads = NDVI_threads)
  fit <- inla(form, family = "gaussian", data = inla.stack.data(stk, spde = spde),
              control.predictor = list(A = inla.stack.A(stk), compute = TRUE),
              control.inla = list(strategy = "gaussian", int.strategy = "eb"),
              verbose = FALSE)
  tau <- fit$summary.hyperpar["Precision for the Gaussian observations", "mean"]
  sf  <- fit$summary.fitted.values[inla.stack.index(stk, "pred")$data, ]
  sd_pred <- sqrt(sf$sd^2 + 1 / tau)
  pred$mean  <- sf$mean * sdv + mu
  pred$lower <- (sf$mean - stats::qnorm(0.975) * sd_pred) * sdv + mu
  pred$upper <- (sf$mean + stats::qnorm(0.975) * sd_pred) * sdv + mu
  list(pred = pred, fixed = fit$summary.fixed, hyper = fit$summary.hyperpar,
       mu = mu, sd = sdv, resid_sd = sdv / sqrt(tau))
}

# Back-test: fit on 2000-split, predict split+1 - 2025 (held-out observed NDVI)
if (isTRUE(NDVI_backtest)) {
  cat("\n========== NDVI back-test: fit 2000-", NDVI_backtest_split,
      ", predict ", NDVI_backtest_split + 1, "-", max(NDVI_hist_years), " ==========\n", sep = "")
  bt <- NDVI_fit_predict(D_hist[D_hist$year <= NDVI_backtest_split, ],
                         D_hist[D_hist$year >  NDVI_backtest_split, ], keep_vars)$pred
  NDVI_backtest_table <- do.call(rbind, lapply(split(bt, bt$year), function(d) data.frame(
    year = d$year[1],
    rmse = sqrt(mean((d$mean - d$ndvi)^2)),
    mae  = mean(abs(d$mean - d$ndvi)),
    bias = mean(d$mean - d$ndvi),
    corr = stats::cor(d$mean, d$ndvi),
    coverage95 = mean(d$ndvi >= d$lower & d$ndvi <= d$upper))))
  print(round(NDVI_backtest_table, 4), row.names = FALSE)
}

# Final model: fit 2000-2025, predict 2026-2030
cat("\n========== NDVI forecast 2026-2030 ==========\n"); t_start <- Sys.time()
NDVI_fc <- NDVI_fit_predict(D_hist, D_fc, keep_vars)
cat(sprintf("done | residual SD = %.4f NDVI | %.1f min\n", NDVI_fc$resid_sd,
            as.numeric(difftime(Sys.time(), t_start, units = "mins"))))

to_raster <- function(vals_by_cell) {
  r <- tmpl; terra::values(r) <- NA; r[land_cells] <- vals_by_cell; r
}
NDVI_forecast <- list(mean = list(), lower95 = list(), upper95 = list())
for (yr in NDVI_forecast_years) {
  d <- NDVI_fc$pred[NDVI_fc$pred$year == yr, ]
  for (b in names(NDVI_forecast)) {
    col <- c(mean = "mean", lower95 = "lower", upper95 = "upper")[[b]]
    v <- rep(NA_real_, length(land_cells)); v[d$cell] <- d[[col]]
    r <- NDVI_clamp(NDVI_fill_gaps(to_raster(v)))
    names(r) <- if (b == "mean") paste0(NDVI_prefix, "_", yr) else paste0(NDVI_prefix, "_", yr, "_", b)
    NDVI_forecast[[b]][[as.character(yr)]] <- r
  }
}
NDVI_forecast <- lapply(NDVI_forecast, function(x) terra::rast(unname(x)))

NDVI_forecast_summary <- data.frame(
  year    = NDVI_forecast_years,
  mean    = terra::global(NDVI_forecast$mean,    "mean", na.rm = TRUE)[, 1],
  lower95 = terra::global(NDVI_forecast$lower95, "mean", na.rm = TRUE)[, 1],
  upper95 = terra::global(NDVI_forecast$upper95, "mean", na.rm = TRUE)[, 1])
cat("\n===== NDVI forecast national means (lower95 < mean < upper95) =====\n")
print(round(NDVI_forecast_summary, 4), row.names = FALSE)
NDVI_model <- list(fixed = NDVI_fc$fixed, hyper = NDVI_fc$hyper,
                   pooled_mean = NDVI_fc$mu, pooled_sd = NDVI_fc$sd,
                   resid_sd = NDVI_fc$resid_sd, covariates = keep_vars)


#  ALL YEARS IN MEMORY: all_rasters_ndvi (<ISO3>_NDVI_2000 ... _2030)

all_rasters_ndvi <- c(NDVI_hist, NDVI_forecast$mean)
names(all_rasters_ndvi) <- paste0(NDVI_prefix, "_", NDVI_all_years)
stopifnot(terra::nlyr(all_rasters_ndvi) == length(NDVI_all_years),
          terra::compareGeom(all_rasters_ndvi, tmpl, stopOnError = FALSE))


#   STEP 4 - STANDARDIZE NDVI 2000-2030 (2000-2025 baseline)
ndvi_baseline <- all_rasters_ndvi[[paste0(NDVI_prefix, "_", NDVI_baseline_years)]]

if (NDVI_STANDARDIZE == "global") {
  bv <- as.vector(terra::values(ndvi_baseline)); bv <- bv[is.finite(bv)]
  ndvi_mean <- mean(bv); ndvi_sd <- stats::sd(bv); rm(bv)
  ndvi_standardized <- (all_rasters_ndvi - ndvi_mean) / ndvi_sd
  NDVI_std_table <- data.frame(covariate = NDVI_prefix, transform = "raw", standardization = "global",
                               baseline = paste(range(NDVI_baseline_years), collapse = "-"),
                               mean = ndvi_mean, sd = ndvi_sd, z_cap = NDVI_z_cap)
} else if (NDVI_STANDARDIZE == "pixel") {
  ndvi_mean <- terra::app(ndvi_baseline, mean, na.rm = TRUE)
  ndvi_sd   <- terra::app(ndvi_baseline, sd,   na.rm = TRUE)
  ndvi_sd   <- terra::ifel(is.finite(ndvi_sd) & ndvi_sd > 0, ndvi_sd, NA)
  ndvi_standardized <- (all_rasters_ndvi - ndvi_mean) / ndvi_sd
  NDVI_std_table <- data.frame(covariate = NDVI_prefix, transform = "raw", standardization = "pixel",
                               baseline = paste(range(NDVI_baseline_years), collapse = "-"),
                               mean = NA, sd = NA, z_cap = NDVI_z_cap)
} else stop("NDVI_STANDARDIZE must be 'global' or 'pixel'")

# check before the cap: baseline z must have mean 0 and SD 1
if (NDVI_STANDARDIZE == "global") {
  bz <- as.vector(terra::values(ndvi_standardized[[match(NDVI_baseline_years, NDVI_all_years)]]))
  bz <- bz[is.finite(bz)]
  stopifnot(abs(mean(bz)) < 1e-3, abs(stats::sd(bz) - 1) < 1e-3); rm(bz)
  NDVI_std_table$check_z <- "mean 0 / SD 1 OK"
}
ndvi_standardized <- terra::clamp(ndvi_standardized, -NDVI_z_cap, NDVI_z_cap, values = TRUE)
ndvi_standardized <- NDVI_in_mem(ndvi_standardized)
# registry name: <ISO3>_NDVI_<year>_standardized  (e.g. ETH_NDVI_2005_standardized)
names(ndvi_standardized) <- paste0(NDVI_prefix, "_", NDVI_all_years, "_standardized")

stopifnot(terra::nlyr(ndvi_standardized) == length(NDVI_all_years),
          terra::compareGeom(ndvi_standardized, tmpl, stopOnError = FALSE))
print(NDVI_std_table, row.names = FALSE)
print(round(terra::global(ndvi_standardized[[c(1, 26, 31)]], c("mean", "sd"), na.rm = TRUE), 3))

unlink(NDVI_tmp, recursive = TRUE)                   # temporary folder removed
message("NDVI done - in memory: NDVI_hist, NDVI_forecast, all_rasters_ndvi (raw), ",
        "ndvi_standardized (standardized). Nothing saved.")

# ============================================================

# 8. MERRA-2  CONSOLIDATED (aerosols + surface gases + O3), IN MEMORY
# ============================================================

#   SETTINGS (the only part a user changes)

# NASA Earthdata account
#   Free account: https://urs.earthdata.nasa.gov/users/new

has_nasa_account <- TRUE

hist_years       <- 2000:2025
zenodo_record_id <- "24542787"

#   CHECKS + PACKAGES

if (!exists("template_5km")) stop("template_5km not in memory - run Chunk 1 first.")
if (!exists("national_boundary") && !exists("natinal_boundary"))
  stop("national boundary not in memory - run Chunk 1 first.")
if (terra::ncell(template_5km) == 0) stop("template_5km has zero cells.")

for (p in c("terra", "httr", "jsonlite", "ncdf4", "tibble", "curl"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({
  library(terra); library(httr); library(jsonlite); library(ncdf4)
})
options(timeout = max(900, getOption("timeout")))
tmpl <- template_5km

# force a raster into RAM (so it survives deletion of the temporary file)
in_mem <- function(r) {
  if (exists("toMemory", where = asNamespace("terra"), inherits = FALSE)) terra::toMemory(r)
  else r + 0
}

#   EARTHDATA TOKEN (asked only when has_nasa_account is TRUE)

get_earthdata_token <- function() {
  token_expiry <- function(tok) {                       # tokens last 90 days
    p <- strsplit(tok, ".", fixed = TRUE)[[1]]
    if (length(p) < 2) return(NA)
    b <- chartr("-_", "+/", p[2])
    b <- paste0(b, strrep("=", (4 - nchar(b) %% 4) %% 4))
    pl <- tryCatch(jsonlite::fromJSON(rawToChar(jsonlite::base64_dec(b))),
                   error = function(e) NULL)
    if (is.null(pl$exp)) return(NA)
    as.POSIXct(pl$exp, origin = "1970-01-01")
  }
  check_token <- function(tok) {
    tok <- trimws(gsub('^"|"$', "", if (is.null(tok)) "" else tok))
    if (!nzchar(tok)) return("")
    if (!startsWith(tok, "eyJ") || nchar(tok) < 100) {
      cat("This does not look like an Earthdata token (it starts with eyJ and is long).\n")
      return("")
    }
    ex <- token_expiry(tok)
    if (!is.na(ex) && ex < Sys.time()) {
      cat("This token expired on", format(ex), "- generate a new one.\n"); return("")
    }
    cat("Earthdata token OK", if (!is.na(ex)) paste("(valid until", format(ex, "%Y-%m-%d)")), "\n")
    Sys.setenv(EARTHDATA_TOKEN = tok)                   # remember for this R session
    tok
  }
  
  # 1) already set in this session (or in the user's .Renviron)
  tok <- check_token(Sys.getenv("EARTHDATA_TOKEN"))
  if (nzchar(tok)) return(tok)
  
  # knitting / batch: no box can appear
  if (!interactive()) {
    cat("No EARTHDATA_TOKEN set and R is not interactive -> Zenodo will be used.\n")
    return("")
  }
  
  use_rs <- requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()
  ask <- function(title, msg, hidden = FALSE) {
    x <- if (use_rs) {
      if (hidden) rstudioapi::askForPassword(msg) else rstudioapi::showPrompt(title, msg, "")
    } else readline(paste0(msg, ": "))
    if (is.null(x)) "" else x
  }
  
  # 2) ask how the user gives the token
  cat("\nEarthdata token needed for NASA download.\n",
      " 1 = I will paste my token\n",
      "     (urs.earthdata.nasa.gov > log in > Generate Token > copy eyJ0...)\n",
      " 2 = Log in with my Earthdata username and password (R gets the token)\n",
      " 0 = Skip, use Zenodo\n")
  choice <- trimws(ask("Earthdata", "Type 1, 2 or 0  (1 = paste token)"))
  
  if (choice == "1")
    return(check_token(ask("Earthdata token",
                           "Paste your Earthdata token (starts with eyJ0...)")))
  
  if (choice == "2") {
    user <- trimws(ask("Earthdata", "Earthdata username"))
    pass <- ask("Earthdata", "Earthdata password", hidden = TRUE)
    if (!nzchar(user) || !nzchar(pass)) return("")
    r <- httr::POST("https://urs.earthdata.nasa.gov/api/users/find_or_create_token",
                    httr::authenticate(user, pass, type = "basic"))
    rm(pass)                                            # password is never kept
    if (httr::status_code(r) != 200) {
      cat("Login failed (HTTP ", httr::status_code(r), "). ",
          "Check username/password at https://urs.earthdata.nasa.gov\n", sep = "")
      return("")
    }
    return(check_token(httr::content(r)$access_token))
  }
  
  cat("Skipped -> Zenodo will be used.\n")
  ""
}

earthdata_token <- if (isTRUE(has_nasa_account)) get_earthdata_token() else ""
use_nasa        <- isTRUE(has_nasa_account) && nzchar(earthdata_token)
cat("[MERRA-2] route:", if (use_nasa) "NASA Earthdata download + resample to 5 km"
    else "Zenodo download (ready 5-km files)", "\n")

#   VARIABLE TABLE

mt <- tibble::tribble(
  ~variable, ~collection,  ~species,                                        ~mult, ~unit,
  "pm25",    "M2TMNXAER",  "DUSMASS25+OCSMASS+BCSMASS+SO4SMASS+SSSMASS25",  1e9,   "ug/m3",
  "bc",      "M2TMNXAER",  "BCSMASS",                                       1e9,   "ug/m3",
  "oc",      "M2TMNXAER",  "OCSMASS",                                       1e9,   "ug/m3",
  "so4",     "M2TMNXAER",  "SO4SMASS",                                      1e9,   "ug/m3",
  "dust",    "M2TMNXAER",  "DUSMASS25",                                     1e9,   "ug/m3",
  "ss",      "M2TMNXAER",  "SSSMASS25",                                     1e9,   "ug/m3",
  "so2",     "M2TMNXAER",  "SO2SMASS",                                      1e9,   "ug/m3",
  "co",      "M2TMNXCHM",  "COSC",                                          1e-3,  "ppm",  # COSC is ppbv
  "o3",      "M2TMNXCHM",  "TO3",                                           1,     "DU")   # TO3 is Dobsons
# NO2 is not in the standard MERRA-2 collections (needs MERRA-2 GMI) -> not included.

# plausible national means (stop if a step produced wrong values)
plausible <- list(pm25 = c(1, 150), bc = c(0, 10), oc = c(0, 50), so4 = c(0, 20),
                  dust = c(0, 100), ss = c(0, 20), co = c(0.01, 1),
                  so2 = c(0, 50), o3 = c(200, 350))

year_of <- function(f) as.integer(regmatches(basename(f),
                                             regexpr("(19|20)\\d{2}", basename(f))))
to_template <- function(r) {
  if (!terra::compareGeom(r, tmpl, stopOnError = FALSE))
    r <- terra::project(r, tmpl, method = "bilinear")
  terra::mask(r, tmpl)
}

#   ROUTE A - NASA: download monthly granules -> annual mean -> resample to 5 km
run_nasa <- function() {
  
  # Ethiopia template extent in lon/lat + 0.5 degree buffer for edge cells
  e4326  <- ext(project(as.polygons(ext(tmpl), crs = crs(tmpl)), "EPSG:4326"))
  region <- ext(e4326$xmin - 0.5, e4326$xmax + 0.5, e4326$ymin - 0.5, e4326$ymax + 0.5)
  bbox   <- paste(round(c(region$xmin, region$ymin, region$xmax, region$ymax), 3), collapse = ",")
  days   <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
  auth   <- add_headers(Authorization = paste("Bearer", earthdata_token))
  
  search_cmr <- function(collection, y1, y2) {
    q <- list(short_name = collection, bounding_box = bbox,
              temporal = sprintf("%d-01-01T00:00:00Z,%d-12-31T23:59:59Z", y1, y2),
              page_size = 2000, page_num = 1)
    r <- GET("https://cmr.earthdata.nasa.gov/search/granules.umm_json", query = q, auth)
    if (status_code(r) != 200) stop("CMR search failed: ", content(r, "text"))
    items <- fromJSON(content(r, "text", encoding = "UTF-8"), simplifyVector = FALSE)$items
    out <- lapply(items, function(g) {
      umm <- g$umm; ds <- umm$TemporalExtent$RangeDateTime$BeginningDateTime
      yr <- if (!is.null(ds)) as.integer(substr(ds, 1, 4)) else NA_integer_
      mo <- if (!is.null(ds)) as.integer(substr(ds, 6, 7)) else NA_integer_
      if (is.na(yr) || is.na(mo)) {
        m <- regmatches(umm$GranuleUR, regexpr("(19|20)\\d{2}(0[1-9]|1[0-2])", umm$GranuleUR))
        if (length(m)) { yr <- as.integer(substr(m, 1, 4)); mo <- as.integer(substr(m, 5, 6)) }
      }
      url <- NULL
      for (l in umm$RelatedUrls) if (l$Type %in% c("GET DATA", "DOWNLOAD")) { url <- l$URL; break }
      if (is.null(url) || is.na(yr) || is.na(mo)) return(NULL)
      data.frame(url = url, year = yr, month = mo, stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, out)
    if (is.null(out)) return(data.frame(url = character(), year = integer(), month = integer()))
    out[!duplicated(out[, c("year", "month")]), ]
  }
  download_with_token <- function(url, dest) {
    for (attempt in 1:3) {
      r <- tryCatch(GET(url, auth, write_disk(dest, overwrite = TRUE), timeout(1200)),
                    error = function(e) NULL)
      if (!is.null(r) && status_code(r) == 200) return(TRUE)
      if (!is.null(r) && status_code(r) %in% c(401, 403))
        stop("Earthdata refused the token (HTTP ", status_code(r), ")")
      if (file.exists(dest)) file.remove(dest)
      Sys.sleep(5 * attempt)
    }
    FALSE
  }
  read_var <- function(nc, s) {                          # scale / offset / fill value
    if (!s %in% names(nc$var)) stop("Variable '", s, "' not in file")
    sc <- ncatt_get(nc, s, "scale_factor"); of <- ncatt_get(nc, s, "add_offset")
    fv <- ncatt_get(nc, s, "_FillValue")
    x <- ncvar_get(nc, s)
    if (length(dim(x)) != 2) stop("'", s, "' is not 2-D")
    if (sc$hasatt || of$hasatt)
      x <- x * (if (sc$hasatt) sc$value else 1) + (if (of$hasatt) of$value else 0)
    if (fv$hasatt) x[x == fv$value] <- NA
    x
  }
  monthly_raster <- function(nc, spec) {                 # correctly oriented lon/lat raster
    lon <- nc$dim[["lon"]]$vals; lat <- nc$dim[["lat"]]$vals
    x <- Reduce(`+`, lapply(strsplit(spec$species, "+", fixed = TRUE)[[1]],
                            function(s) read_var(nc, s))) * spec$mult
    if (identical(dim(x), c(length(lon), length(lat)))) x <- t(x)          # -> (lat, lon)
    x  <- x[order(lat, decreasing = TRUE), order(lon), drop = FALSE]       # north row first
    dx <- median(diff(sort(lon))); dy <- median(diff(sort(lat)))
    r  <- rast(nrows = length(lat), ncols = length(lon),
               xmin = min(lon) - dx / 2, xmax = max(lon) + dx / 2,
               ymin = min(lat) - dy / 2, ymax = max(lat) + dy / 2, crs = "EPSG:4326")
    values(r) <- as.vector(t(x))
    in_mem(crop(r, region, snap = "out"))                # Ethiopia + buffer, in RAM
  }
  
  # download: annual means at native resolution, kept in memory 
  native  <- setNames(lapply(mt$variable, function(v) list()), mt$variable)
  tmp_nc  <- tempfile("merra2_"); dir.create(tmp_nc)
  on.exit(unlink(tmp_nc, recursive = TRUE), add = TRUE)
  
  for (col in unique(mt$collection)) {
    vars <- mt$variable[mt$collection == col]
    man  <- search_cmr(col, min(hist_years), max(hist_years))
    cat(sprintf("%-11s %d monthly files on NASA for %d-%d\n",
                col, nrow(man), min(hist_years), max(hist_years)))
    
    for (yr in hist_years) {
      m <- man[man$year == yr, ]
      if (length(unique(m$month)) < 12) {
        cat(sprintf("%-11s %d only %d/12 months available - skipped\n",
                    col, yr, length(unique(m$month)))); next
      }
      monthly <- setNames(lapply(vars, function(v) list()), vars)
      for (k in seq_len(nrow(m))) {
        f <- file.path(tmp_nc, sprintf("%s_%d%02d.nc4", col, yr, m$month[k]))
        if (!download_with_token(m$url[k], f)) next
        nc <- tryCatch(nc_open(f), error = function(e) NULL)
        if (!is.null(nc)) {
          for (v in vars) {
            r <- tryCatch(monthly_raster(nc, mt[mt$variable == v, ]), error = function(e) {
              message("  ", v, " ", yr, "-", m$month[k], ": ", conditionMessage(e)); NULL })
            if (!is.null(r)) monthly[[v]][[as.character(m$month[k])]] <- r
          }
          nc_close(nc)
        }
        unlink(f)                                          # temporary file deleted at once
      }
      for (v in vars) {
        mo <- as.integer(names(monthly[[v]]))
        if (length(unique(mo)) != 12) {
          cat(sprintf("%-6s %d FAILED (%d/12 months)\n", v, yr, length(mo))); next
        }
        ord <- order(mo); w <- days[mo[ord]] / sum(days[mo[ord]])   # day-weighted mean
        a <- app(rast(monthly[[v]][ord]), function(x) sum(x * w, na.rm = TRUE))
        names(a) <- paste0(v, "_", yr)
        native[[v]][[as.character(yr)]] <- in_mem(a)
      }
      cat(sprintf("%-11s %d downloaded (%s)\n", col, yr, paste(vars, collapse = ", ")))
    }
  }
  
  #   resample to the 5-km template (in memory) + checks 
  out <- list()
  for (v in mt$variable) {
    got  <- as.integer(names(native[[v]]))
    miss <- setdiff(hist_years, got)
    if (length(miss)) {
      warning(v, ": years missing after download: ", paste(miss, collapse = ", "),
              " - re-run the chunk"); next
    }
    nat <- rast(native[[v]][as.character(hist_years)])           # native, 26 layers
    r5  <- mask(project(nat, tmpl, method = "bilinear"), tmpl)   # RESAMPLE to template_5km
    r5  <- clamp(r5, lower = 0, values = TRUE)                   # no negative concentrations
    names(r5) <- paste0(v, "_", hist_years)
    out[[v]] <- in_mem(r5)
    
    gm <- global(out[[v]], "mean", na.rm = TRUE)[, 1]
    rg <- plausible[[v]]
    if (!is.null(rg) && (mean(gm) < rg[1] || mean(gm) > rg[2]))
      stop(sprintf("%s: national mean %.4f outside [%g, %g]", v, mean(gm), rg[1], rg[2]))
    cat(sprintf("%-6s resampled to 5 km, national mean %.4f %s\n",
                v, mean(gm), mt$unit[mt$variable == v]))
  }
  out
}

#    ZENODO: ready 5-km files, mean/ 2000-2025 only (no forecast)

run_zenodo <- function() {
  rec       <- jsonlite::fromJSON(sprintf("https://zenodo.org/api/records/%s", zenodo_record_id),
                                  simplifyVector = FALSE)
  rec_files <- vapply(rec$files, function(f) f$key, character(1))
  rec_sizes <- setNames(vapply(rec$files, function(f) as.numeric(if (is.null(f$size)) NA else f$size),
                               numeric(1)), rec_files)
  cat("Zenodo record:", zenodo_record_id, "|", length(rec_files), "files\n")

  # download that continues where it stopped (unstable connections), then checks the zip
  zip_ok <- function(f, size) file.exists(f) && (is.na(size) || file.size(f) == size) &&
    !inherits(try(utils::unzip(f, list = TRUE), silent = TRUE), "try-error")
  zenodo_download <- function(zname, dest, tries = 15) {
    size <- rec_sizes[[zname]]; part <- paste0(dest, ".part")
    url  <- sprintf("https://zenodo.org/records/%s/files/%s?download=1", zenodo_record_id, zname)
    for (i in seq_len(tries)) {
      if (zip_ok(part, size)) break
      have <- if (file.exists(part)) file.size(part) else 0
      message(sprintf("  %s: %.1f of %.1f MB, attempt %d", zname, have / 1e6, size / 1e6, i))
      h <- curl::new_handle(connecttimeout = 60, low_speed_limit = 500, low_speed_time = 60)
      if (have > 0) curl::handle_setopt(h, resume_from_large = have)
      chunk <- paste0(part, ".chunk"); con <- file(chunk, open = "wb")
      tryCatch(curl::curl_fetch_stream(url, function(x) writeBin(x, con), handle = h),
               error = function(e) message("    connection dropped - continuing"),
               finally = close(con))
      if (identical(curl::handle_data(h)$status_code, 206L) && have > 0) {
        o <- file(part, open = "ab"); writeBin(readBin(chunk, "raw", file.size(chunk)), o); close(o)
      } else if (file.size(chunk) > 0) file.rename(chunk, part)
      unlink(chunk)
      if (!is.na(size) && file.exists(part) && file.size(part) > size) unlink(part)
      if (!zip_ok(part, size)) Sys.sleep(min(30, 3 * i))
    }
    if (!zip_ok(part, size)) stop("Could not download ", zname, " from Zenodo. Check the connection and run again.")
    file.rename(part, dest); invisible(dest)
  }
  
  out <- list()
  for (v in mt$variable) {
    zname <- rec_files[grepl(paste0("^", v, "_5km_v[0-9.]+\\.zip$"), rec_files, ignore.case = TRUE)]
    if (!length(zname)) { cat(sprintf("%-6s not on Zenodo (NASA route only)\n", v)); next }
    zname <- sort(zname, decreasing = TRUE)[1]
    
    tmp <- tempfile("zen_"); dir.create(tmp)
    zip <- file.path(tmp, zname)
    zenodo_download(zname, zip)
    
    # historical mean files only: mean/ folder, 2000-2025, no uncertainty
    ent <- utils::unzip(zip, list = TRUE)$Name
    ent <- ent[grepl("\\.tif$", ent, ignore.case = TRUE) &
                 !grepl("lower|upper|_sd|uncert|_ci", ent, ignore.case = TRUE)]
    if (any(grepl("(^|/)mean/", ent, ignore.case = TRUE)))
      ent <- ent[grepl("(^|/)mean/", ent, ignore.case = TRUE)]
    yrs  <- vapply(ent, function(e) { y <- year_of(e); if (length(y)) y[1] else NA_integer_ },
                   integer(1))
    ok   <- !is.na(yrs) & yrs %in% hist_years & !duplicated(yrs)
    keep <- ent[ok]; yrs <- yrs[ok]
    if (!length(keep)) {
      cat(sprintf("%-6s no 2000-2025 files inside %s\n", v, zname))
      unlink(tmp, recursive = TRUE); next
    }
    
    utils::unzip(zip, files = keep, exdir = tmp)
    r <- rast(lapply(file.path(tmp, keep[order(yrs)]), rast))
    r <- in_mem(to_template(r))                          # read into RAM
    names(r) <- paste0(v, "_", sort(yrs))
    unlink(tmp, recursive = TRUE)                        # zip + tif deleted
    
    out[[v]] <- r
    cat(sprintf("%-6s %2d / %d historical years from Zenodo\n", v, nlyr(r), length(hist_years)))
  }
  out
}

#   RUN THE CHOSEN ROUTE (NASA falls back to Zenodo if the token is refused)

all_merra2 <- NULL
if (use_nasa) {
  all_merra2 <- tryCatch(run_nasa(), error = function(e) {
    if (grepl("refused the token", conditionMessage(e))) {
      cat("\n", conditionMessage(e),
          "\nCheck: token not expired and 'NASA GESDISC DATA ARCHIVE' approved",
          "(Profile > Applications > Authorized Apps).\n-> switching to Zenodo.\n")
      NULL
    } else stop(e)
  })
  if (is.null(all_merra2)) use_nasa <- FALSE
}
if (!use_nasa) all_merra2 <- run_zenodo()

#   FILL THE FEW MISSING LAND CELLS (lakes / border), in memory

fill_gaps <- function(r, max_iter = 10) {
  for (i in seq_len(max_iter)) {
    if (all(terra::global(!is.na(tmpl) & is.na(r), "sum", na.rm = TRUE)[, 1] == 0)) break
    r <- terra::focal(r, w = 3, fun = "mean", na.policy = "only", na.rm = TRUE)
  }
  terra::mask(r, tmpl)
}
for (v in names(all_merra2)) {
  r     <- all_merra2[[v]]
  n_gap <- terra::global(!is.na(tmpl) & is.na(r), "sum", na.rm = TRUE)[, 1]
  if (any(n_gap > 0)) {
    nm <- names(r)
    r  <- clamp(fill_gaps(r), lower = 0, values = TRUE); names(r) <- nm
    all_merra2[[v]] <- in_mem(r)
  }
  cat(sprintf("%-6s %2d years had gaps (max %d cells) -> filled\n",
              v, sum(n_gap > 0), max(n_gap)))
}

#   SUMMARY

merra2_summary <- do.call(rbind, lapply(names(all_merra2), function(v) {
  r  <- all_merra2[[v]]
  gm <- global(r, "mean", na.rm = TRUE)[, 1]
  data.frame(variable      = v,
             unit          = mt$unit[mt$variable == v],
             source        = if (use_nasa) "NASA (resampled)" else "Zenodo",
             n_years       = nlyr(r),
             years         = paste(range(year_of(paste0(names(r), ".x"))), collapse = "-"),
             national_mean = signif(mean(gm), 4),
             on_template   = compareGeom(r, tmpl, stopOnError = FALSE),
             missing_cells = max(global(!is.na(tmpl) & is.na(r), "sum", na.rm = TRUE)[, 1]))
}))
print(merra2_summary, row.names = FALSE)
cat(sprintf("\nIn memory: all_merra2 = %d / %d variables (2000-2025)%s\n",
            length(all_merra2), nrow(mt),
            if (!use_nasa) "  [ss, so2 come only from the NASA route]" else ""))

#   MERRA2 FORECAST (aerosols + surface gases + O3) - 2026-2030  - IN MEMORY

set.seed(20260829)

##    Guards   
if (!exists("all_merra2") || !length(all_merra2))
  stop("all_merra2 not in memory - run the MERRA-2 download chunk first.")
if (!exists("template_5km")) stop("template_5km not in memory - run Chunk 1 first.")

for (pkg in c("INLA", "fmesher", "terra", "dplyr", "tidyr", "tibble")) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop(sprintf("Package %s is required.", pkg))
}
suppressPackageStartupMessages({ library(terra); library(dplyr) })

historical_years <- 2000:2025
forecast_years   <- 2026:2030
all_years        <- c(historical_years, forecast_years)

##  MERRA-2 variables in memory   
year_from_name <- function(x) {
  m <- regmatches(x, gregexpr("(19|20)\\d{2}", x))
  vapply(m, function(v) if (length(v)) as.integer(v[length(v)]) else NA_integer_, integer(1))
}
variables <- names(all_merra2)
cat(sprintf("[INFO] Found %d MERRA-2 variables in memory: %s\n",
            length(variables), paste(variables, collapse = ", ")))

##    Per-variable spatial-temporal forecast 
MERRA2_forecast      <- list()
all_merra2_2000_2030 <- list()
MERRA2_scaling       <- list()

for (var in variables) {
  cat(sprintf("\n[INFO] Processing variable: %s\n", var))
  
  #   Load historical stack (from memory) 
  stack <- all_merra2[[var]]
  yrs   <- year_from_name(names(stack))
  if (!all(historical_years %in% yrs)) {
    cat(sprintf("[WARN] Skipping %s - missing historical years\n", var))
    next
  }
  stack <- stack[[match(historical_years, yrs)]]          # order 2000 ... 2025
  
  template    <- stack[[1]]
  valid_cells <- which(!is.na(terra::values(template)))
  coords      <- terra::xyFromCell(template, valid_cells)
  n_pixels    <- length(valid_cells)
  cat(sprintf("[INFO] Valid pixels: %d\n", n_pixels))
  
  # value series per year (pixel order = valid_cells); forecasts are added later
  series <- list()
  for (i in seq_along(historical_years)) {
    vals <- terra::values(stack[[i]])[valid_cells]
    vals[is.infinite(vals)] <- NA
    series[[as.character(historical_years[i])]] <- vals
  }
  
  hist_vals <- unlist(series, use.names = FALSE)
  hist_vals <- hist_vals[!is.na(hist_vals) & !is.infinite(hist_vals)]
  mean_hist <- mean(hist_vals, na.rm = TRUE)
  sd_hist   <- sd(hist_vals,   na.rm = TRUE)
  rm(hist_vals)
  cat(sprintf("[INFO] Historical mean: %.4f, SD: %.4f\n", mean_hist, sd_hist))
  
  #       Mesh + SPDE 
  coords_mesh <- as.matrix(coords)
  
  mesh <- fmesher::fm_mesh_2d_inla(
    loc      = coords_mesh,
    max.edge = c(80000, 200000),
    cutoff   = 20000,
    offset   = c(150000, 250000)
  )
  
  spde <- INLA::inla.spde2.pcmatern(
    mesh = mesh, alpha = 2,
    prior.range = c(50000, 0.5),
    prior.sigma = c(1, 0.01),
    constr      = TRUE)
  spde_index <- INLA::inla.spde.make.index("spatial", n.spde = spde$n.spde)
  
  fc_mean <- list(); fc_sd <- list(); fc_low <- list(); fc_upp <- list()
  
  #    Rolling-window forecast loop 
  for (target_year in forecast_years) {
    cat(sprintf("[INFO] Forecasting %s for %d\n", var, target_year))
    
    # Training pool: every year in memory with year < target_year
    existing_years  <- as.numeric(names(series))
    train_years_vec <- sort(existing_years[existing_years < target_year])
    
    if (length(train_years_vec) < 2) {
      cat(sprintf("[WARN] Not enough training years for %d - skipping\n", target_year))
      next
    }
    min_year <- min(train_years_vec)
    
    train_long <- data.frame(
      pixel_id = rep(seq_along(valid_cells), times = length(train_years_vec)),
      year     = rep(train_years_vec, each = n_pixels),
      value    = unlist(series[as.character(train_years_vec)], use.names = FALSE)) %>%
      dplyr::mutate(year_id = year - min_year + 1) %>%
      dplyr::filter(!is.na(value), !is.infinite(value)) %>%
      dplyr::arrange(pixel_id, year)
    
    train_long$value_z <- (train_long$value - mean_hist) / sd_hist
    
    coords_train <- coords_mesh[train_long$pixel_id, ]
    A_train      <- INLA::inla.spde.make.A(mesh, loc = coords_train)
    
    fixed_effects <- data.frame(
      Intercept = rep(1, nrow(train_long)),
      time      = train_long$year_id)
    
    stack_train <- INLA::inla.stack(
      data    = list(response = train_long$value_z),
      A       = list(A_train, 1),
      effects = list(spde_index, fixed_effects),
      tag     = "train")
    
    formula <- response ~ -1 + Intercept +
      f(spatial, model = spde) +
      f(time, model = "rw1")
    
    model_train <- INLA::inla(
      formula,
      family            = "gaussian",
      data              = INLA::inla.stack.data(stack_train),
      control.predictor = list(A = INLA::inla.stack.A(stack_train), compute = TRUE),
      control.compute   = list(config = TRUE),
      control.inla      = list(strategy = "gaussian", int.strategy = "eb"),
      verbose           = FALSE,
      num.threads       = 4)
    
    pred_year_id <- target_year - min_year + 1
    A_pred       <- INLA::inla.spde.make.A(mesh, loc = coords_mesh)
    
    fixed_pred <- data.frame(
      Intercept = rep(1, n_pixels),
      time      = rep(pred_year_id, n_pixels))
    
    stack_pred <- INLA::inla.stack(
      data    = list(response = rep(NA, n_pixels)),
      A       = list(A_pred, 1),
      effects = list(spde_index, fixed_pred),
      tag     = "pred")
    
    stack_all <- INLA::inla.stack(stack_train, stack_pred)
    
    model_all <- INLA::inla(
      formula,
      family            = "gaussian",
      data              = INLA::inla.stack.data(stack_all),
      control.predictor = list(A = INLA::inla.stack.A(stack_all), compute = TRUE),
      control.compute   = list(config = TRUE),
      control.inla      = list(strategy = "gaussian", int.strategy = "eb"),
      verbose           = FALSE,
      num.threads       = 4)
    
    idx_pred  <- INLA::inla.stack.index(stack_all, "pred")$data
    p_mean_z  <- model_all$summary.fitted.values[idx_pred, "mean"]
    p_sd_z    <- model_all$summary.fitted.values[idx_pred, "sd"]
    p_lower_z <- model_all$summary.fitted.values[idx_pred, "0.025quant"]
    p_upper_z <- model_all$summary.fitted.values[idx_pred, "0.975quant"]
    
    p_mean  <- p_mean_z  * sd_hist + mean_hist
    p_sd    <- p_sd_z    * sd_hist
    p_lower <- p_lower_z * sd_hist + mean_hist
    p_upper <- p_upper_z * sd_hist + mean_hist
    
    r_mean <- template; terra::values(r_mean) <- NA; terra::values(r_mean)[valid_cells] <- p_mean
    r_sd   <- template; terra::values(r_sd)   <- NA; terra::values(r_sd)[valid_cells]   <- p_sd
    r_low  <- template; terra::values(r_low)  <- NA; terra::values(r_low)[valid_cells]  <- p_lower
    r_upp  <- template; terra::values(r_upp)  <- NA; terra::values(r_upp)[valid_cells]  <- p_upper
    
    # was: writeRaster(...) to disk  ->  now kept in memory
    yk <- as.character(target_year)
    fc_mean[[yk]] <- r_mean; fc_sd[[yk]] <- r_sd
    fc_low[[yk]]  <- r_low;  fc_upp[[yk]] <- r_upp
    
    # rolling window: the forecast mean joins the training pool for later years
    # (as the saved <VAR>_<YYYY>.tif did in the disk version)
    series[[yk]] <- p_mean
    
    rm(model_train, model_all, stack_train, stack_pred, stack_all, A_train, train_long)
    gc()
  }
  
  #  Collect in memory 
  stk <- function(lst, suffix) {
    r <- terra::rast(unname(lst))
    names(r) <- paste0(var, "_", names(lst), suffix)
    r
  }
  MERRA2_forecast[[var]] <- list(mean    = stk(fc_mean, ""),
                                 sd      = stk(fc_sd,   "_sd"),
                                 lower95 = stk(fc_low,  "_lower95"),
                                 upper95 = stk(fc_upp,  "_upper95"))
  
  full <- c(stack, MERRA2_forecast[[var]]$mean)
  names(full) <- paste0(var, "_", c(historical_years, as.numeric(names(fc_mean))))
  all_merra2_2000_2030[[var]] <- full
  
  # was: write.csv(<VAR>_standardisation.csv)  ->  now a table in memory
  MERRA2_scaling[[var]] <- data.frame(variable  = var,
                                      mean_hist = mean_hist,
                                      sd_hist   = sd_hist)
  cat(sprintf("[DONE] Finished processing variable: %s\n", var))
}
MERRA2_scaling <- dplyr::bind_rows(MERRA2_scaling)
cat("\n[INFO] All MERRA-2 variables processed successfully.\n")

##   Forecast check (national means, lower95 < mean < upper95) 
MERRA2_forecast_summary <- dplyr::bind_rows(lapply(names(MERRA2_forecast), function(v) {
  f <- MERRA2_forecast[[v]]
  data.frame(variable = v, year = year_from_name(names(f$mean)),
             mean    = terra::global(f$mean,    "mean", na.rm = TRUE)[, 1],
             lower95 = terra::global(f$lower95, "mean", na.rm = TRUE)[, 1],
             upper95 = terra::global(f$upper95, "mean", na.rm = TRUE)[, 1],
             hist_mean_2021_2025 = mean(terra::global(
               all_merra2_2000_2030[[v]][[paste0(v, "_", 2021:2025)]], "mean", na.rm = TRUE)[, 1]))
}))
print(MERRA2_forecast_summary %>% dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 4))),
      row.names = FALSE)

#    STANDARDIZE MERRA-2 COVARIATES 2000-2030 (baseline 2000-2025) -> model use
#    a) transform chosen by skewness on baseline values: raw / log1p / sqrt
#    b) z = (transformed - baseline mean) / baseline SD   (one global mean/SD,
#       pooled over all land pixels and baseline years - same as CHIRPS/GHSL/NDVI)

MERRA2_std_baseline <- 2000:2025
MERRA2_std_sample   <- 50000

MERRA2_skewness <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2) return(0)
  m2 <- mean((x - mean(x))^2)
  if (!is.finite(m2) || m2 <= 0) return(0)
  mean((x - mean(x))^3) / m2^1.5
}
MERRA2_select_transform <- function(baseline_stack) {
  set.seed(20260829)
  vals <- as.vector(as.matrix(terra::spatSample(baseline_stack, size = MERRA2_std_sample,
                                                method = "random", na.rm = TRUE)))
  vals <- vals[is.finite(vals)]
  skew <- c(raw = abs(MERRA2_skewness(vals)))
  if (length(vals) && min(vals) >= 0)
    skew <- c(skew, log1p = abs(MERRA2_skewness(log1p(vals))),
              sqrt  = abs(MERRA2_skewness(sqrt(vals))))
  best <- names(skew)[which.min(skew)]
  if (skew[["raw"]] < 0.5 || (best != "raw" && skew[["raw"]] - min(skew) < 0.2)) best <- "raw"
  list(transform = best, skew = skew)
}

all_standardized_merra2 <- list()
MERRA2_std_table        <- list()
for (v in names(all_merra2_2000_2030)) {
  s     <- all_merra2_2000_2030[[v]]
  years <- year_from_name(names(s))
  base  <- which(years %in% MERRA2_std_baseline)
  
  sel    <- MERRA2_select_transform(s[[base]])
  chosen <- sel$transform
  if (chosen != "raw" && min(terra::global(s, "min", na.rm = TRUE)[, 1]) < 0) {
    warning(v, ": negative values in 2000-2030 (forecast) - using raw.")
    chosen <- "raw"
  }
  st <- switch(chosen, log1p = log1p(s), sqrt = sqrt(s), s)
  
  bv <- as.vector(terra::values(st[[base]])); bv <- bv[is.finite(bv)]
  mu <- mean(bv); sdv <- stats::sd(bv); rm(bv)
  if (!is.finite(sdv) || sdv <= 0) stop(v, ": baseline SD is zero or invalid")
  
  z <- (st - mu) / sdv
  # registry name, e.g. ETH_pm25_2005_log1p_standardized (raw -> ETH_co_2005_standardized)
  iso <- if (exists("area") && is.character(area)) toupper(area) else "ETH"
  names(z) <- paste0(iso, "_", v, "_", years,
                     if (chosen == "raw") "_standardized" else paste0("_", chosen, "_standardized"))
  all_standardized_merra2[[v]] <- z
  
  chk <- as.vector(terra::values(z[[base]])); chk <- chk[is.finite(chk)]
  MERRA2_std_table[[v]] <- data.frame(
    variable = v, transform = chosen, standardization = "global",
    baseline = paste(range(MERRA2_std_baseline), collapse = "-"),
    mean = mu, sd = sdv, skew_raw = unname(sel$skew["raw"]),
    check_z_mean = round(mean(chk), 4), check_z_sd = round(stats::sd(chk), 4),
    n_years = terra::nlyr(z))
  cat(sprintf("  %-6s transform = %-5s | baseline mean = %.4g | sd = %.4g\n",
              v, chosen, mu, sdv))
}
MERRA2_std_table <- dplyr::bind_rows(MERRA2_std_table)
print(MERRA2_std_table, row.names = FALSE)
stopifnot(all(abs(MERRA2_std_table$check_z_mean) < 1e-3),
          all(abs(MERRA2_std_table$check_z_sd - 1) < 1e-3),
          all(MERRA2_std_table$n_years == length(all_years)),
          all(vapply(all_standardized_merra2, terra::compareGeom, logical(1),
                     y = template_5km, stopOnError = FALSE)))

cat(sprintf("\nIn memory: all_merra2_2000_2030 = %d variables (2000-2030), ",
            length(all_merra2_2000_2030)),
    sprintf("all_standardized_merra2 = %d variables (31 layers each)\n",
            length(all_standardized_merra2)))
message("MERRA-2 forecast + standardization done - all results are in memory (nothing saved).")




















#==============================================================================
#  9. MALARIA ATLAS PROJECT (MAP) COVARIATES - HISTORICAL DOWNLOAD, 5 km
#==============================================================================


#   INPUTS FROM MEMORY + PACKAGES

suppressPackageStartupMessages({ library(terra); library(sf) })
terra::terraOptions(memfrac = 0.3, progress = 0)
options(timeout = max(900, getOption("timeout")))

if (!exists("template_5km")) stop("template_5km not in memory - run Chunk 1 first.")
tmpl     <- template_5km
MAP_area <- if (exists("area") && is.character(area)) toupper(area) else "ETH"


#  SETTINGS  (edit here only)

MAP_use_live        <- TRUE        # TRUE: malariaAtlas (any country); FALSE: Zenodo
MAP_zenodo_fallback <- TRUE        # Ethiopia: incomplete live download -> Zenodo
MAP_zenodo_record   <- if (exists("zenodo_record_id")) zenodo_record_id else "24542787"

# bands  = layers MAP returns for the dataset (matched by name, else by position)
# zenodo = zip in the Zenodo record (NA = not on Zenodo)
MAP_datasets <- list(
  list(name = "PfPR",        id = "Malaria__202508_Global_Pf_Parasite_Rate",
       years = 2000:2020, bands = c("mean", "mask", "lower95", "upper95"),
       static = FALSE, zenodo = "PfPR_5km_v1.0.0.zip"),
  list(name = "PfIncidence", id = "Malaria__202508_Global_Pf_Incidence_Rate",
       years = 2001:2019, bands = c("mean", "mask", "lower95", "upper95"),
       static = FALSE, zenodo = NA),
  list(name = "PfMortality", id = "Malaria__202508_Global_Pf_Mortality_Rate",
       years = 2000:2019, bands = c("mean", "mask", "lower95", "upper95"),
       static = FALSE, zenodo = NA),
  list(name = "PvPR",        id = "Malaria__202508_Global_Pv_Parasite_Rate",
       years = 2000:2020, bands = c("mean", "mask", "lower95", "upper95"),
       static = FALSE, zenodo = "PvPR_5km_v1.0.0.zip"),
  list(name = "ITNuse",
       id = "Interventions__202508_Africa_Insecticide_Treated_Net_Use_Rate",
       years = 2000:2019, bands = "mean", static = FALSE, zenodo = "ITNuse_5km_v1.0.0.zip"),
  list(name = "IRScoverage", id = "Interventions__202508_Africa_IRS_Coverage",
       years = 2000:2017, bands = "mean", static = FALSE, zenodo = "IRS_5km_v1.0.0.zip"),
  list(name = "TravelTimeHealthcare",
       id = "Accessibility__202001_Global_Motorized_Travel_Time_to_Healthcare",
       years = 2020, bands = "mean", static = TRUE,
       zenodo = "TravelTimeHealthcare_5km_v1.0.0.zip"),
  list(name = "TravelTimeCities",
       id = "Accessibility__201501_Global_Travel_Time_to_Cities",
       years = 2015, bands = "mean", static = TRUE,
       zenodo = "TravelTimeCities_5km_v1.0.0.zip")
)

MAP_tmp <- file.path(tempdir(), paste0("MAP_", Sys.getpid()))
dir.create(MAP_tmp, recursive = TRUE, showWarnings = FALSE)


#  HELPERS

MAP_last_year <- function(x) {                  # last 19xx/20xx in a name
  m <- regmatches(x, gregexpr("(19|20)\\d{2}", x))
  vapply(m, function(v) if (length(v)) as.integer(v[length(v)]) else NA_integer_, integer(1))
}

# One layer -> template grid + land mask, held in memory
# (bilinear for continuous values; nearest for the 0/1 mask band)
MAP_to_template <- function(r, band = "mean") {
  if (is.na(terra::crs(r)) || !nzchar(terra::crs(r))) terra::crs(r) <- "EPSG:4326"
  if (!terra::compareGeom(r, tmpl, stopOnError = FALSE))
    r <- terra::project(r, tmpl, method = if (band == "mask") "near" else "bilinear")
  terra::toMemory(terra::mask(r, tmpl))
}

# Which layer is which band: by layer name first, then by position
MAP_band_index <- function(r, bands) {
  nm  <- tolower(names(r))
  pat <- c(mean = "mean|median|^data$", mask = "mask",
           lower95 = "lower|lci|2\\.5|low", upper95 = "upper|uci|97\\.5|high")
  idx <- vapply(bands, function(b) {
    hit <- if (b %in% names(pat)) grep(pat[[b]], nm) else integer(0)
    if (length(hit)) hit[1] else NA_integer_
  }, integer(1))
  if (anyNA(idx) || anyDuplicated(idx)) {      # names not informative -> position
    idx <- seq_along(bands)
    idx[idx > terra::nlyr(r)] <- NA_integer_
  }
  idx
}

#  malariaAtlas 

MAP_shp <- NULL
MAP_get_shp <- function() {
  if (!is.null(MAP_shp)) return(MAP_shp)
  s <- tryCatch(malariaAtlas::getShp(ISO = MAP_area, admin_level = "admin0"),
                error = function(e) NULL)
  if (is.null(s) && exists("national_boundary"))        # Chunk 1 boundary instead
    s <- sf::st_as_sf(terra::project(national_boundary, "EPSG:4326"))
  if (is.null(s)) stop("No boundary for ", MAP_area, " (malariaAtlas::getShp failed).")
  MAP_shp <<- s
  s
}

# Returns list(band -> list(year -> SpatRaster))
MAP_live <- function(ds) {
  if (!requireNamespace("malariaAtlas", quietly = TRUE))
    stop("Package malariaAtlas is not installed: install.packages('malariaAtlas')")
  shp  <- MAP_get_shp()
  vect <- terra::vect(shp)
  out  <- stats::setNames(lapply(ds$bands, function(b) list()), ds$bands)
  for (yr in ds$years) {
    ras <- tryCatch(suppressMessages(
      malariaAtlas::getRaster(dataset_id = ds$id, shp = shp, year = yr)),
      error = function(e) NULL)
    if (is.list(ras) && !inherits(ras, "SpatRaster")) ras <- ras[[1]]
    if (is.null(ras) || !inherits(ras, "SpatRaster")) next
    ras <- terra::crop(ras, terra::project(vect, terra::crs(ras)), mask = TRUE)
    idx <- MAP_band_index(ras, ds$bands)
    for (k in seq_along(ds$bands)) {
      if (is.na(idx[k])) next
      b  <- ds$bands[k]
      r5 <- MAP_to_template(ras[[idx[k]]], band = b)
      names(r5) <- paste0(MAP_area, "_", ds$name, "_", b, "_", yr)
      out[[b]][[as.character(yr)]] <- r5
    }
    rm(ras); gc(verbose = FALSE)
  }
  out
}

#  Zenodo zip (Ethiopia, mean layer, already on the 5-km grid) 
MAP_rec_files <- NULL
MAP_zenodo <- function(ds) {
  if (is.na(ds$zenodo)) return(list(mean = list()))
  if (MAP_area != "ETH")
    stop("Zenodo MAP files cover Ethiopia only (study area: ", MAP_area,
         "). Use MAP_use_live = TRUE.")
  if (is.null(MAP_rec_files)) {
    rec <- jsonlite::fromJSON(sprintf("https://zenodo.org/api/records/%s", MAP_zenodo_record),
                              simplifyVector = FALSE)
    MAP_rec_files <<- vapply(rec$files, function(f) f$key, character(1))
  }
  if (!ds$zenodo %in% MAP_rec_files)
    stop(ds$zenodo, " not found in Zenodo record ", MAP_zenodo_record,
         ". Files in the record:\n  ", paste(MAP_rec_files, collapse = "\n  "))
  
  zip_file <- file.path(MAP_tmp, ds$zenodo)
  message("  downloading ", ds$zenodo, " from Zenodo")
  utils::download.file(sprintf("https://zenodo.org/records/%s/files/%s?download=1",
                               MAP_zenodo_record, ds$zenodo),
                       zip_file, mode = "wb", quiet = TRUE)
  
  ent <- utils::unzip(zip_file, list = TRUE)$Name
  ent <- ent[grepl("\\.tif$", ent, ignore.case = TRUE) &
               !grepl("lower|upper|_sd|uncert|_ci|std|forecast|mask", ent, ignore.case = TRUE)]
  if (any(grepl("(^|/)mean/", ent, ignore.case = TRUE)))
    ent <- ent[grepl("(^|/)mean/", ent, ignore.case = TRUE)]
  if (!length(ent)) stop("No GeoTIFF inside ", ds$zenodo)
  
  if (isTRUE(ds$static)) {
    keep <- ent[1]; yrs <- ds$years[1]
  } else {
    y    <- MAP_last_year(basename(ent))
    keep <- ent[!is.na(y) & y %in% ds$years]          # historical years only
    keep <- keep[!duplicated(MAP_last_year(basename(keep)))]
    yrs  <- MAP_last_year(basename(keep))
  }
  ex_dir <- file.path(MAP_tmp, paste0("unzip_", ds$name))
  utils::unzip(zip_file, files = keep, exdir = ex_dir)
  out <- list(mean = list())
  for (k in seq_along(keep)) {
    r5 <- MAP_to_template(terra::rast(file.path(ex_dir, keep[k]))[[1]])
    names(r5) <- paste0(MAP_area, "_", ds$name, "_mean_", yrs[k])
    out$mean[[as.character(yrs[k])]] <- r5
  }
  unlink(c(zip_file, ex_dir), recursive = TRUE)       # nothing kept on disk
  out
}


#   DOWNLOAD (historical years only, in memory)

map_malaria <- list(); map_malaria_bands <- list()
map_health  <- list(); map_health_bands  <- list()
MAP_coverage <- list()

for (ds in MAP_datasets) {
  message("\n[MAP] ", ds$name)
  route <- if (MAP_use_live) "malariaAtlas" else "Zenodo"
  out   <- if (MAP_use_live) MAP_live(ds) else MAP_zenodo(ds)
  
  if (MAP_use_live && MAP_zenodo_fallback && MAP_area == "ETH" && !is.na(ds$zenodo) &&
      length(out$mean) < length(ds$years)) {
    message("  malariaAtlas gave ", length(out$mean), " / ", length(ds$years),
            " years - using Zenodo (mean layer) instead")
    out   <- MAP_zenodo(ds)
    route <- "Zenodo (fallback)"
  }
  
  got <- sort(as.integer(names(out$mean)))
  MAP_coverage[[ds$name]] <- data.frame(
    dataset = ds$name, route = route, static = ds$static,
    bands = paste(names(out)[lengths(out) > 0], collapse = ","),
    years_requested = paste(range(ds$years), collapse = "-"),
    n_loaded = length(got), n_requested = length(ds$years),
    missing = paste(setdiff(ds$years, got), collapse = ","))
  cat(sprintf("  %-22s %2d / %2d years | %s\n", ds$name, length(got),
              length(ds$years), route))
  
  if (ds$name == "PfPR") {
    map_malaria <- out$mean; map_malaria_bands <- out
  } else {
    map_health[[ds$name]] <- out$mean; map_health_bands[[ds$name]] <- out
  }
}
MAP_coverage <- do.call(rbind, MAP_coverage); rownames(MAP_coverage) <- NULL
unlink(MAP_tmp, recursive = TRUE)                      # remove temporary downloads


#  CHECKS

cat("\n===== MAP historical data in memory =====\n")
print(MAP_coverage, row.names = FALSE)

if (!length(map_malaria)) stop("No PfPR years loaded.")
mean_layers <- c(list(PfPR = map_malaria), map_health)
mean_layers <- mean_layers[lengths(mean_layers) > 0]
for (nm in names(mean_layers)) for (yr in names(mean_layers[[nm]]))
  if (!terra::compareGeom(mean_layers[[nm]][[yr]], tmpl, stopOnError = FALSE))
    stop(nm, " ", yr, ": geometry differs from template_5km")

MAP_ranges <- do.call(rbind, lapply(names(mean_layers), function(nm) {
  v <- terra::global(terra::rast(unname(mean_layers[[nm]])), c("min", "mean", "max"),
                     na.rm = TRUE)
  data.frame(dataset = nm, min = round(min(v$min), 4), mean = round(mean(v$mean), 4),
             max = round(max(v$max), 4))
}))
print(MAP_ranges, row.names = FALSE)
rates <- c("PfPR", "PvPR", "ITNuse", "IRScoverage")
bad <- MAP_ranges$dataset %in% rates & (MAP_ranges$min < -1e-6 | MAP_ranges$max > 1 + 1e-6)
if (any(bad)) stop("Rates outside [0, 1]: ", paste(MAP_ranges$dataset[bad], collapse = ", "))
rm(mean_layers, rates, bad)

message("[MAP] historical download complete - all layers in memory (nothing saved).")

#  MAP COVARIATES -> 5-KM TEMPLATE  (FINAL, IN MEMORY - nothing written to disk)

suppressPackageStartupMessages(library(terra))

#  Settings + inputs 
MAP_malaria_sets <- c("PfPR", "PfIncidence", "PfMortality", "PvPR")   # highland zero-fill
MAP_rate_sets    <- c("PfPR", "PvPR", "ITNuse", "IRScoverage", "PfIncidence")
MAP_highland_m   <- 2000      # NA above this elevation = no transmission -> 0
MAP_fill_iter    <- 30        # max rounds of 3x3 neighbour fill
MAP_drop_input   <- FALSE     # TRUE: remove map_*_bands after this chunk

if (!exists("template_5km")) stop("template_5km not in memory - run Chunk 1 first.")
for (obj in c("map_malaria_bands", "map_health_bands"))
  if (!exists(obj)) stop(obj, " not in memory - run the MAP download chunk first.")

tmpl     <- template_5km
if (terra::ncell(tmpl) == 0) stop("template_5km has zero cells.")
if (is.na(terra::crs(tmpl)) || !nzchar(terra::crs(tmpl))) stop("template_5km has no CRS.")
land     <- !is.na(tmpl)
n_land   <- as.numeric(global(land, "sum", na.rm = TRUE)[1, 1])
MAP_area <- if (exists("area") && is.character(area)) toupper(area) else "ETH"

MAP_input <- c(list(PfPR = map_malaria_bands), map_health_bands)
MAP_input <- MAP_input[vapply(MAP_input, function(x) sum(lengths(x)) > 0, logical(1))]

# elevation on the template grid (for the highland rule)
# 1) from memory (Terrain chunk 3: terrain_5km, metres)
# 2) otherwise geodata download to a temp folder (3 tries; the server is sometimes down)
elev <- NULL
if (exists("terrain_5km") && !is.null(terrain_5km[[paste0(MAP_area, "_elevation")]]))
  elev <- terrain_5km[[paste0(MAP_area, "_elevation")]]
for (i in 1:3) {
  if (!is.null(elev)) break
  elev <- tryCatch(geodata::elevation_30s(country = MAP_area, path = tempdir()),
                   error = function(e) NULL)
  if (is.null(elev)) { message("  elevation download failed (attempt ", i, "/3)"); Sys.sleep(20 * i) }
}
if (is.null(elev))
  stop("Elevation is needed for the highland rule but is not available:\n",
       "  - run the Terrain chunk (3) first, so terrain_5km is in memory, or\n",
       "  - the geodata server is down: wait a few minutes and run this chunk again.")
elev5     <- mask(project(elev, tmpl, method = "bilinear"), tmpl)
highland  <- ifel(is.na(elev5), 0, elev5 >= MAP_highland_m)     # 1 = highland
rm(elev)


#  Helpers 
MAP_same_geom <- function(r) {
  isTRUE(same.crs(r, tmpl)) &&
    identical(dim(r)[1:2], dim(tmpl)[1:2]) &&
    isTRUE(all(abs(res(r) - res(tmpl)) < 1e-6)) &&
    isTRUE(all(abs(as.vector(ext(r)) - as.vector(ext(tmpl))) < 1e-4))
}

# one layer -> template grid + land mask; list(r, status)
MAP_resample_mem <- function(r, method = "bilinear") {
  if (!inherits(r, "SpatRaster")) return(list(r = NULL, status = "NOT_SPATRASTER"))
  if (nlyr(r) != 1L)              return(list(r = NULL, status = "MULTILAYER_SOURCE"))
  if (is.na(crs(r)) || !nzchar(crs(r))) crs(r) <- "EPSG:4326"     # MAP default
  if (as.numeric(global(!is.na(r), "sum", na.rm = TRUE)[1, 1]) == 0)
    return(list(r = NULL, status = "EMPTY_SOURCE"))
  
  if (MAP_same_geom(r)) {
    out <- mask(r, tmpl); status <- "ON_GRID"
  } else {
    out <- tryCatch(mask(crop(project(r, tmpl, method = method), tmpl), tmpl),
                    error = function(e) NULL)
    if (is.null(out)) return(list(r = NULL, status = "PROJECT_FAILED"))
    status <- "RESAMPLED"
  }
  if (!MAP_same_geom(out)) return(list(r = NULL, status = "GEOMETRY_MISMATCH"))
  list(r = toMemory(out), status = status)
}

# % of template land cells with a value, per layer
MAP_pct_land <- function(r) round(100 * global(land & !is.na(r), "sum")[, 1] / n_land, 2)

# repeated 3x3 neighbour mean into NA land cells only
MAP_fill_nn <- function(r) {
  for (i in seq_len(MAP_fill_iter)) {
    if (sum(global(land & is.na(r), "sum", na.rm = TRUE)[, 1]) == 0) break
    r <- focal(r, w = 3, fun = "mean", na.policy = "only", na.rm = TRUE)
  }
  mask(r, tmpl)
}


#  Resample + fill every dataset x band 
MAP_5km  <- list()
log_rows <- list()

for (ds in names(MAP_input)) {
  message("[MAP final] ", ds)
  MAP_5km[[ds]] <- list()
  
  for (band in names(MAP_input[[ds]])) {
    yrs <- MAP_input[[ds]][[band]]
    if (!length(yrs)) next
    yrs    <- yrs[order(as.integer(names(yrs)))]
    method <- if (band == "mask") "near" else "bilinear"
    
    res  <- lapply(yrs, MAP_resample_mem, method = method)
    st   <- vapply(res, `[[`, character(1), "status")
    ok   <- !vapply(res, function(x) is.null(x$r), logical(1))
    yr_i <- as.integer(names(yrs))
    
    # band with nothing usable (MAP mask band over Ethiopia) -> dropped
    if (!any(ok) || band == "mask") {
      log_rows[[length(log_rows) + 1]] <- data.frame(
        dataset = ds, band = band, year = yr_i, method = method,
        status = ifelse(st == "EMPTY_SOURCE", "DROPPED_EMPTY", paste0("DROPPED_", st)),
        success = FALSE, pct_land_before = NA_real_, pct_land_after = NA_real_,
        min = NA_real_, max = NA_real_)
      next
    }
    
    stk <- rast(lapply(res[ok], `[[`, "r"))
    nms <- sprintf("%s_%s_%s_%s", MAP_area, ds, band, yr_i[ok])
    names(stk) <- nms
    before <- MAP_pct_land(stk)
    
    if (ds %in% MAP_malaria_sets) stk <- ifel(land & is.na(stk) & highland == 1, 0, stk)
    stk <- MAP_fill_nn(stk)
    names(stk) <- nms
    stk <- toMemory(stk)
    MAP_5km[[ds]][[band]] <- stk
    
    g <- global(stk, c("min", "max"), na.rm = TRUE)
    log_rows[[length(log_rows) + 1]] <- data.frame(
      dataset = ds, band = band, year = yr_i[ok], method = method,
      status = st[ok], success = TRUE,
      pct_land_before = before, pct_land_after = MAP_pct_land(stk),
      min = g$min, max = g$max)
    if (any(!ok))
      log_rows[[length(log_rows) + 1]] <- data.frame(
        dataset = ds, band = band, year = yr_i[!ok], method = method,
        status = st[!ok], success = FALSE, pct_land_before = NA_real_,
        pct_land_after = NA_real_, min = NA_real_, max = NA_real_)
  }
}

MAP_RESAMPLE_LOG <- do.call(rbind, log_rows)
MAP_RESAMPLE_LOG <- MAP_RESAMPLE_LOG[order(MAP_RESAMPLE_LOG$dataset, MAP_RESAMPLE_LOG$band,
                                           MAP_RESAMPLE_LOG$year), ]
rownames(MAP_RESAMPLE_LOG) <- NULL
rm(log_rows)


# Summary 
MAP_RESAMPLE_SUMMARY <- do.call(rbind, lapply(
  split(MAP_RESAMPLE_LOG, list(MAP_RESAMPLE_LOG$dataset, MAP_RESAMPLE_LOG$band), drop = TRUE),
  function(d) data.frame(
    dataset = d$dataset[1], band = d$band[1],
    status  = paste(unique(d$status), collapse = ","),
    n_ok    = sum(d$success), n_years = nrow(d),
    years   = paste(range(d$year), collapse = "-"),
    pct_land_before = suppressWarnings(min(d$pct_land_before, na.rm = TRUE)),
    pct_land_after  = suppressWarnings(min(d$pct_land_after,  na.rm = TRUE)),
    min = suppressWarnings(round(min(d$min, na.rm = TRUE), 4)),
    max = suppressWarnings(round(max(d$max, na.rm = TRUE), 4)))))
rownames(MAP_RESAMPLE_SUMMARY) <- NULL
cat("\n===== MAP covariates on the 5-km template =====\n")
print(MAP_RESAMPLE_SUMMARY, row.names = FALSE)


# Checks 
ok_log <- subset(MAP_RESAMPLE_LOG, success)

#  grid
for (ds in names(MAP_5km)) for (b in names(MAP_5km[[ds]]))
  if (!compareGeom(MAP_5km[[ds]][[b]], tmpl, stopOnError = FALSE))
    stop(ds, " / ", b, ": geometry differs from template_5km")

#  full land coverage
if (any(ok_log$pct_land_after < 100))
  warning("Layers with NA land cells remain - increase MAP_fill_iter:\n",
          paste(unique(with(subset(ok_log, pct_land_after < 100), paste(dataset, band))),
                collapse = ", "))

#  rates in [0, 1]
bad <- subset(ok_log, dataset %in% MAP_rate_sets & (min < -1e-6 | max > 1 + 1e-6))
if (nrow(bad)) { print(bad, row.names = FALSE); stop("Rates outside [0, 1].") }

#  lower95 <= mean <= upper95
for (ds in names(MAP_5km)) {
  b <- MAP_5km[[ds]]
  if (!all(c("mean", "lower95", "upper95") %in% names(b))) next
  if (nlyr(b$mean) != nlyr(b$lower95) || nlyr(b$mean) != nlyr(b$upper95)) {
    warning(ds, ": mean/lower95/upper95 have different years - ordering check skipped"); next
  }
  n_bad <- sum(global((b$lower95 > b$mean + 1e-6) | (b$mean > b$upper95 + 1e-6),
                      "sum", na.rm = TRUE)[, 1])
  if (n_bad > 0) warning(ds, ": ", n_bad, " cell-years with lower95 > mean or mean > upper95")
}


#  Mean stack + finish 
MAP_5km_mean <- rast(unname(lapply(MAP_5km, function(x) x$mean)))
plot(MAP_5km$PfPR$mean[[nlyr(MAP_5km$PfPR$mean)]],
     main = names(MAP_5km$PfPR$mean)[nlyr(MAP_5km$PfPR$mean)])

if (isTRUE(MAP_drop_input)) rm(map_malaria, map_malaria_bands, map_health, map_health_bands)
rm(MAP_input, ok_log, bad, elev5, highland); invisible(gc(verbose = FALSE))

message(sprintf(paste0("[MAP final] %d datasets | %d layers on the 5-km grid | ",
                       "%d mean layers | %d dropped (empty mask band) - in memory only."),
                length(MAP_5km), sum(MAP_RESAMPLE_LOG$success), nlyr(MAP_5km_mean),
                sum(!MAP_RESAMPLE_LOG$success)))


# MAP forecasts to 2030

#  SETUP: covariate registry (in memory) + shared helpers
#  Needs in memory: template_5km (Chunk 1), MAP_5km (final MAP resample chunk),

suppressPackageStartupMessages({
  library(terra); library(dplyr); library(tidyr); library(INLA); library(fmesher)
  library(car); library(lightgbm); library(glmnet); library(quadprog)
  library(spdep); library(Matrix); library(mgcv); library(ranger)
})
terraOptions(memfrac = 0.2, progress = 0)
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a

for (obj in c("template_5km", "MAP_5km"))
  if (!exists(obj)) stop(obj, " not in memory - run Chunk 1 and the final MAP resample chunk first.")

RUN_CV <- TRUE                                   # backtest + random-split validation
if (!exists("FC"))          FC          <- list() # outputs, one entry per outcome
if (!exists("COV_SOURCES")) COV_SOURCES <- list()
# Optional, only if a covariate is not found automatically:
#   COV_SOURCES$ndvi <- my_ndvi_stack   # SpatRaster, one layer per year, year in layer name

## bCovariate catalogue (same names and patterns as the original pipelines) 
COV_CAT <- list(
  ndvi     = list(cat="Vegetation", static=FALSE, pattern="ETH_NDVI_5km_%d_raw_standardized"),
  t2m      = list(cat="Climate",    static=FALSE, pattern="ETH_2m_temperature_%d_standardized"),
  d2m      = list(cat="Climate",    static=FALSE, pattern="ETH_2m_dewpoint_temperature_%d_standardized"),
  skt      = list(cat="Climate",    static=FALSE, pattern="ETH_skin_temperature_%d_standardized"),
  tprec    = list(cat="Climate",    static=FALSE, pattern="ETH_total_precipitation_%d_log1p_standardized"),
  evap     = list(cat="Climate",    static=FALSE, pattern="ETH_total_evaporation_%d_standardized"),
  pev      = list(cat="Climate",    static=FALSE, pattern="ETH_potential_evaporation_%d_standardized"),
  runoff   = list(cat="Climate",    static=FALSE, pattern="ETH_runoff_%d_log1p_standardized"),
  sro      = list(cat="Climate",    static=FALSE, pattern="ETH_sub_surface_runoff_%d_log1p_standardized"),
  sw1      = list(cat="Climate",    static=FALSE, pattern="ETH_volumetric_soil_water_layer_1_%d_standardized"),
  sw2      = list(cat="Climate",    static=FALSE, pattern="ETH_volumetric_soil_water_layer_2_%d_standardized"),
  sw3      = list(cat="Climate",    static=FALSE, pattern="ETH_volumetric_soil_water_layer_3_%d_standardized"),
  sw4      = list(cat="Climate",    static=FALSE, pattern="ETH_volumetric_soil_water_layer_4_%d_standardized"),
  ssrd     = list(cat="Climate",    static=FALSE, pattern="ETH_surface_solar_radiation_downwards_%d_standardized"),
  ssr      = list(cat="Climate",    static=FALSE, pattern="ETH_surface_net_solar_radiation_%d_standardized"),
  sp       = list(cat="Climate",    static=FALSE, pattern="ETH_surface_pressure_%d_standardized"),
  lai_high = list(cat="Climate",    static=FALSE, pattern="ETH_leaf_area_index_high_vegetation_%d_log1p_standardized"),
  lai_low  = list(cat="Climate",    static=FALSE, pattern="ETH_leaf_area_index_low_vegetation_%d_log1p_standardized"),
  u10      = list(cat="Climate",    static=FALSE, pattern="ETH_10m_u_component_of_wind_%d_standardized"),
  v10      = list(cat="Climate",    static=FALSE, pattern="ETH_10m_v_component_of_wind_%d_standardized"),
  tcc      = list(cat="Climate",    static=FALSE, pattern="ETH_total_cloud_cover_%d_standardized"),
  blh      = list(cat="Climate",    static=FALSE, pattern="ETH_boundary_layer_height_%d_standardized"),
  tcwv     = list(cat="Climate",    static=FALSE, pattern="ETH_total_column_water_vapour_%d_standardized"),
  chirps   = list(cat="Rainfall",   static=FALSE, pattern="ETH_rainfall_annual_%d_sqrt_standardized"),
  spi3     = list(cat="Rainfall",   static=FALSE, pattern="ETH_SPI3_annual_%d_raw_standardized"),
  elev     = list(cat="Terrain",    static=TRUE,  pattern="eth_elevation_raw_standardized"),
  slope    = list(cat="Terrain",    static=TRUE,  pattern="eth_slope_log1p_standardized"),
  ntl      = list(cat="Nighttime Lights", static=FALSE, pattern="ETH_ntl_%d_log1p_standardized"),
  pm25     = list(cat="Aerosol",    static=FALSE, pattern="ETH_pm25_%d_standardized"),
  bc       = list(cat="Aerosol",    static=FALSE, pattern="ETH_bc_%d_standardized"),
  oc       = list(cat="Aerosol",    static=FALSE, pattern="ETH_oc_%d_standardized"),
  so4      = list(cat="Aerosol",    static=FALSE, pattern="ETH_so4_%d_standardized"),
  dust     = list(cat="Aerosol",    static=FALSE, pattern="ETH_dust_%d_standardized"),
  co       = list(cat="Gas",        static=FALSE, pattern="ETH_co_%d_standardized"),
  o3       = list(cat="Gas",        static=FALSE, pattern="ETH_o3_%d_standardized"),
  built    = list(cat="Settlement", static=FALSE, pattern="ETH_BUILT_%d_sqrt_standardized"),
  smod     = list(cat="Settlement", static=FALSE, pattern="ETH_SMOD_%d_log1p_standardized"))
# education and water (GBD) are not used: the data cannot be shared

## Covariate registry: find every covariate layer already in memory 
cov_stem <- function(nm) {
  s <- sub("^(ETH|eth)_", "", COV_CAT[[nm]]$pattern)
  if (COV_CAT[[nm]]$static) sub("(_(raw|log1p|sqrt))?_standardized$", "", s)
  else sub("_%d.*$", "", s)
}
.layer_year <- function(x) {
  m <- regexpr("(?<![0-9])(19|20)[0-9]{2}(?![0-9])", x, perl = TRUE)
  out <- rep(NA_integer_, length(x)); out[m > 0] <- as.integer(regmatches(x, m)); out
}
.cov_scan <- function(env = globalenv()) {
  found <- list()
  skip  <- c("inla", "inla.mesh", "fm_mesh_2d", "inla.spde", "data.frame", "Matrix")
  visit <- function(x, src, depth) {
    if (inherits(x, "SpatRaster")) {
      found[[length(found) + 1L]] <<- list(r = x, src = src, names = names(x))
    } else if (is.list(x) && !inherits(x, skip) && depth < 4L && length(x) < 5000L) {
      nn <- names(x)
      for (k in seq_along(x))
        visit(x[[k]], paste0(src, "[[", if (!is.null(nn) && nzchar(nn[k]))
          paste0("\"", nn[k], "\"") else k, "]]"), depth + 1L)
    }
  }
  for (o in setdiff(ls(env), c("COV", "FC", "MAP_5km"))) visit(get(o, envir = env), o, 0L)
  found
}
build_cov_registry <- function() {
  scanned <- .cov_scan(); ras <- list(); rows <- list()
  for (nm in names(COV_CAT)) {
    spec    <- COV_CAT[[nm]]
    stem_re <- gsub("_5km", "(_5km)?", cov_stem(nm), fixed = TRUE)
    re <- if (spec$static) paste0("^((eth|ETH)_)?", stem_re, "(_|$)") else
      paste0("^((eth|ETH)_)?", stem_re, "_(19|20)[0-9]{2}(_|$)")
    cand <- if (!is.null(COV_SOURCES[[nm]]))
      list(list(r = COV_SOURCES[[nm]], src = paste0("COV_SOURCES$", nm),
                names = names(COV_SOURCES[[nm]]), manual = TRUE))
    else lapply(scanned, function(s) c(s, manual = FALSE))
    for (s in cand) {
      yrs <- .layer_year(s$names)
      hit <- if (isTRUE(s$manual)) {
        if (spec$static) seq_along(s$names) == 1L else !is.na(yrs)
      } else grepl(re, s$names, ignore.case = TRUE) &
        (if (spec$static) is.na(yrs) else !is.na(yrs))
      if (!any(hit)) next
      key <- paste0("S", length(ras) + 1L); ras[[key]] <- s$r
      rows[[length(rows) + 1L]] <- data.frame(
        cov = nm, static = spec$static,
        year = if (spec$static) NA_integer_ else yrs[hit],
        layer = s$names[hit], idx = which(hit), key = key, src = s$src,
        manual = isTRUE(s$manual),
        std = grepl("standardi[sz]ed", s$names[hit], ignore.case = TRUE),
        stringsAsFactors = FALSE)
    }
  }
  tab <- if (length(rows)) do.call(rbind, rows) else
    data.frame(cov = character(), static = logical(), year = integer(), layer = character(),
               idx = integer(), key = character(), src = character(), manual = logical(),
               std = logical())
  tab <- tab[order(tab$cov, tab$year, -tab$manual, -tab$std), ]   # manual, then standardized first
  tab <- tab[!duplicated(tab[, c("cov", "year")]), ]
  rownames(tab) <- NULL
  list(tab = tab, ras = ras)
}

cov_align <- function(r) {
  r <- r[[1]]
  if (!compareGeom(r, template_5km, stopOnError = FALSE))
    r <- project(r, template_5km, method = "bilinear")
  r
}
cov_has    <- function(nm, yr = NA) {
  t <- COV$tab
  if (COV_CAT[[nm]]$static) any(t$cov == nm) else any(t$cov == nm & t$year %in% yr)
}
cov_years  <- function(nm) sort(COV$tab$year[COV$tab$cov == nm & !is.na(COV$tab$year)])
cov_raster <- function(nm, yr = NA) {
  t   <- COV$tab
  row <- if (COV_CAT[[nm]]$static) t[t$cov == nm, ] else t[t$cov == nm & t$year %in% yr, ]
  if (!nrow(row))
    stop("Covariate '", nm, "'", if (!COV_CAT[[nm]]$static) paste0(" year ", yr),
         " is not in memory (see the coverage table; register it in COV_SOURCES).")
  cov_align(COV$ras[[row$key[1]]][[row$idx[1]]])
}
cov_vector <- function(nm, yr = NA) as.numeric(values(cov_raster(nm, yr), mat = FALSE))

COV <- build_cov_registry()
COV_COVERAGE <- do.call(rbind, lapply(names(COV_CAT), function(nm) {
  t <- COV$tab[COV$tab$cov == nm, ]
  data.frame(covariate = nm, static = COV_CAT[[nm]]$static, found = nrow(t) > 0,
             years = if (!nrow(t)) "-" else if (COV_CAT[[nm]]$static) "static" else
               paste(range(t$year), collapse = "-"),
             n_years = if (COV_CAT[[nm]]$static) NA_integer_ else nrow(t),
             standardized = if (nrow(t)) all(t$std) else NA,
             source = if (nrow(t)) paste(unique(sub("\\[\\[.*$", "", t$src)), collapse = ",") else "-")
}))
cat("===== Covariates found in memory =====\n"); print(COV_COVERAGE, row.names = FALSE)

##  Outcome + raster helpers 
map_outcome <- function(ds, band = "mean", years = NULL) {
  s <- MAP_5km[[ds]][[band]]
  if (is.null(s)) stop("MAP_5km$", ds, "$", band, " not in memory.")
  yrs <- .layer_year(names(s))
  if (!is.null(years)) { k <- which(yrs %in% years); s <- s[[k]]; yrs <- yrs[k] }
  stopifnot(compareGeom(s, template_5km, stopOnError = FALSE))
  list(r = s, years = yrs)
}
vec_to_rast <- function(v, cells = NULL, name = NULL) {
  r <- rast(template_5km)
  if (is.null(cells)) values(r) <- v else {
    vv <- rep(NA_real_, ncell(r)); vv[cells] <- v; values(r) <- vv }
  if (!is.null(name)) names(r) <- name
  r
}

##  Shared cross-validation helpers (same logic as PfPR CHUNK 7 / PvPR / ITNuse) 
find_latent_name <- function(base_name, all_names) {
  hits <- grep(paste0("^", base_name, "($|:[0-9]+$|\\.[0-9]+$)"), all_names, value = TRUE)
  if (!length(hits)) NA_character_ else hits[1]
}
make_formula <- function(covs, n_years, spde_obj) {
  env <- new.env(parent = globalenv()); env$spde <- spde_obj
  f <- as.formula(paste(
    "Y ~ -1 + Intercept +", paste(covs, collapse = " + "),
    "+ f(static, model = spde)",
    "+ f(year_id, model = 'rw2', values = 1:", n_years,
    ", constr = TRUE, scale.model = TRUE,",
    "  hyper = list(prec = list(prior = 'pc.prec', param = c(1, 0.01))))",
    "+ f(field, model = spde, group = field.group, ngroup =", n_years, ",",
    "  control.group = list(model = 'ar1'))"))
  environment(f) <- env
  list(formula = f, spde = spde_obj)
}
thin_train <- function(df, frac = 0.10, max_n = 2000, seed = 1) {
  n_target <- max(1L, as.integer(min(frac * nrow(df), max_n)))
  if (n_target >= nrow(df)) return(df)
  set.seed(seed); df[sample.int(nrow(df), n_target), , drop = FALSE]
}

## refit_eval: full spec, global year index, theta fixed at the main fit
cv_refit_eval <- function(train_df, test_df, covs, mesh, spde, n_sp, n_years_all,
                          year_index_all, theta_init, ctrl = "fixed",
                          free_fallback = TRUE, prec_col = NULL, truth_col = "prob",
                          label = "fold", n_draws_local = 100, seed = 456,
                          test_max = 2000, return_rows = TRUE) {
  train_df$year_id <- unname(year_index_all[as.character(train_df$year)])
  test_df$year_id  <- unname(year_index_all[as.character(test_df$year)])
  stopifnot(!anyNA(train_df$year_id), !anyNA(test_df$year_id))
  if (nrow(train_df) < 10) return(list(ok = FALSE, label = label, reason = "train < 10 rows"))
  if (nrow(test_df) > test_max) {
    set.seed(seed); test_df <- test_df[sample.int(nrow(test_df), test_max), , drop = FALSE]
  }
  field_idx_local  <- inla.spde.make.index("field",  n.spde = n_sp, n.group = n_years_all)
  static_idx_local <- inla.spde.make.index("static", n.spde = n_sp)
  A_tr <- inla.spde.make.A(mesh, loc = as.matrix(train_df[, c("x", "y")]),
                           group = train_df$year_id, n.group = n_years_all)
  A_st <- inla.spde.make.A(mesh, loc = as.matrix(train_df[, c("x", "y")]))
  train_df$Y <- train_df$logit_rate; train_df$Intercept <- 1
  stk_fold <- inla.stack(
    data = list(Y = train_df$Y), A = list(A_tr, A_st, 1),
    effects = list(field_idx_local, static_idx_local,
                   train_df[, c("Intercept", covs, "year_id"), drop = FALSE]),
    tag = "train")
  made <- make_formula(covs, n_years_all, spde)
  ctrl_mode <- if (is.null(theta_init)) NULL else if (ctrl == "fixed")
    list(theta = theta_init, fixed = TRUE) else list(theta = theta_init, restart = FALSE)
  base_args <- list(
    formula = made$formula, family = "gaussian", data = inla.stack.data(stk_fold),
    control.predictor = list(A = inla.stack.A(stk_fold), compute = FALSE),
    control.compute   = list(dic = FALSE, waic = FALSE, config = TRUE, save.memory = TRUE),
    control.inla      = list(strategy = "gaussian", int.strategy = "eb"),
    num.threads = "1:1", safe = FALSE)
  if (!is.null(prec_col)) base_args$scale <- train_df[[prec_col]]
  fit_fold <- tryCatch(do.call(inla, c(base_args, list(control.mode = ctrl_mode))),
                       error = function(e) { message("[", label, "] fixed-theta error: ", conditionMessage(e)); NULL })
  if (free_fallback && (is.null(fit_fold) || is.null(fit_fold$summary.fixed) ||
                        nrow(fit_fold$summary.fixed) == 0)) {
    message("[", label, "] fixed-theta INLA failed; refitting free")
    fit_fold <- tryCatch(do.call(inla, c(base_args, list(control.mode = list(restart = TRUE)))),
                         error = function(e) { message("[", label, "] free-theta error: ", conditionMessage(e)); NULL })
  }
  if (is.null(fit_fold) || is.null(fit_fold$summary.fixed))
    return(list(ok = FALSE, label = label, reason = "INLA fit failed"))
  
  set.seed(seed)
  sel <- c(list(Intercept = 1), setNames(as.list(rep(1, length(covs))), covs),
           list(static = 1:n_sp, year_id = 1:n_years_all, field = 1:(n_sp * n_years_all)))
  pb  <- inla.posterior.sample(n_draws_local, fit_fold, selection = sel)
  lat <- rownames(pb[[1]]$latent)
  fe_names <- vapply(c("Intercept", covs), find_latent_name, character(1), all_names = lat)
  if (anyNA(fe_names)) return(list(ok = FALSE, label = label, reason = "fixed effect name mismatch"))
  fe_i <- match(fe_names, lat)
  fe_d <- t(vapply(pb, function(d) as.numeric(d$latent[fe_i, 1]), numeric(length(fe_i))))
  st_r <- grep("^static(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$",  lat)
  fl_r <- grep("^field(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$",   lat)
  ye_r <- grep("^year_id(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$", lat)
  if (length(st_r) != n_sp || length(fl_r) != n_sp * n_years_all || length(ye_r) != n_years_all)
    return(list(ok = FALSE, label = label, reason = "latent length mismatch"))
  st_d <- vapply(pb, function(d) as.numeric(d$latent[st_r, 1]), numeric(n_sp))
  ye_d <- t(vapply(pb, function(d) as.numeric(d$latent[ye_r, 1]), numeric(n_years_all)))
  A_new <- inla.spde.make.A(mesh, loc = as.matrix(test_df[, c("x", "y")]))
  X     <- as.matrix(cbind(Intercept = 1, test_df[, covs]))
  yr_idx_fit <- as.integer(test_df$year_id)
  R <- matrix(NA_real_, nrow(X), n_draws_local)
  for (yi in unique(yr_idx_fit)) {
    rows <- which(yr_idx_fit == yi)
    blk  <- fl_r[((yi - 1) * n_sp + 1):(yi * n_sp)]
    Fm   <- vapply(pb, function(d) as.numeric(d$latent[blk, 1]), numeric(n_sp))
    R[rows, ] <- plogis(X[rows, , drop = FALSE] %*% t(fe_d) +
                          as.matrix(A_new[rows, , drop = FALSE] %*% Fm) +
                          as.matrix(A_new[rows, , drop = FALSE] %*% st_d) +
                          matrix(ye_d[, yi], length(rows), n_draws_local, byrow = TRUE))
  }
  rm(pb); invisible(gc(verbose = FALSE))
  
  y_obs <- if (truth_col %in% names(test_df)) test_df[[truth_col]] else plogis(test_df$logit_rate)
  mu    <- rowMeans(R)
  if (nrow(R) == 1L) {
    R2  <- rbind(R, R)
    Q   <- t(apply(R2, 1, quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE))[1, , drop = FALSE]
    sdR <- apply(R2, 1, sd)[1]
  } else {
    Q   <- t(apply(R, 1, quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE))
    sdR <- apply(R, 1, sd)
  }
  pit <- rowMeans(R <= y_obs)
  ks  <- suppressWarnings(ks.test(pit[is.finite(pit)], "punif"))
  cov_at <- function(l) mean(abs(Q[, 2] - y_obs) <= qnorm(0.5 + l / 2) * sdR, na.rm = TRUE)
  metrics <- data.frame(
    n = sum(is.finite(mu) & is.finite(y_obs)),
    bias_per1000 = 1000 * mean(mu - y_obs, na.rm = TRUE),
    MAE_per1000  = 1000 * mean(abs(mu - y_obs), na.rm = TRUE),
    RMSE_per1000 = 1000 * sqrt(mean((mu - y_obs)^2, na.rm = TRUE)),
    cov50 = cov_at(0.50), cov80 = cov_at(0.80),
    cov95 = mean(y_obs >= Q[, 1] & y_obs <= Q[, 3], na.rm = TRUE),
    pit_mean = mean(pit, na.rm = TRUE), pit_var = var(pit, na.rm = TRUE),
    pit_ks = unname(ks$statistic), pit_ks_p = unname(ks$p.value), row.names = NULL)
  list(ok = TRUE, label = label, n_train = nrow(train_df), n_test = nrow(test_df),
       metrics = metrics, pit = pit, fixed = fit_fold$summary.fixed,
       rows = if (return_rows) data.frame(cell = test_df$cell, year = test_df$year,
                                          obs = y_obs, pred = mu, lo = Q[, 1], hi = Q[, 3]) else NULL,
       mode_status = fit_fold$mode$mode.status)
}

## run folds with an in-memory cache, then summarise (tables kept, nothing written)
cv_run <- function(folds, cache, frac_default = 0.10, frac_override = numeric(0),
                   test_max = 2000, seed_thin = 1, seed_refit = 1, ...) {
  frac_for <- function(k) if (k %in% names(frac_override)) unname(frac_override[k]) else frac_default
  status <- data.frame(key = character(), status = character(),
                       train_cell_frac = numeric(), stringsAsFactors = FALSE)
  res <- list()
  for (k in names(folds)) {
    if (exists(k, envir = cache, inherits = FALSE)) {
      r <- get(k, envir = cache); st <- "cached"; message("[cache] ", k)
    } else {
      t0 <- Sys.time(); message("[run]   ", k, "  ", format(t0, "%H:%M:%S"))
      r <- tryCatch({
        fr   <- frac_for(k)
        d_tr <- thin_train(folds[[k]]$train, frac = fr, max_n = test_max, seed = seed_thin)
        out  <- cv_refit_eval(d_tr, folds[[k]]$test, label = k, seed = seed_refit,
                              test_max = test_max, ...)
        if (!isTRUE(out$ok)) stop(out$reason)
        out$metrics$train_cell_frac <- fr; out
      }, error = function(e) { message("[FAILED] ", k, ": ", conditionMessage(e)); NULL })
      st <- if (is.null(r)) "FAILED" else "ok"
      if (!is.null(r)) {
        assign(k, r, envir = cache)
        message("[done]  ", k, "  ",
                round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
      }
    }
    status[nrow(status) + 1, ] <- list(k, st, frac_for(k))
    if (!is.null(r)) res[[k]] <- r
    invisible(gc(verbose = FALSE))
  }
  scheme_of <- function(key) dplyr::case_when(
    grepl("^loyo", key) ~ "loyo", grepl("^kfold", key) ~ "kfold",
    grepl("^random_split", key) ~ "random_split", grepl("^backtest", key) ~ "backtest",
    TRUE ~ "sensitivity")
  out <- list(results = res, status = status)
  if (length(res)) {
    out$cv_tbl <- bind_rows(lapply(names(res), function(k)
      cbind(key = k, scheme = scheme_of(k), res[[k]]$metrics)))
    out$cv_sum <- out$cv_tbl %>% group_by(scheme) %>%
      summarise(n_fits = n(), bias = mean(bias_per1000), MAE = mean(MAE_per1000),
                RMSE = mean(RMSE_per1000), cov50 = mean(cov50), cov80 = mean(cov80),
                cov95 = mean(cov95), pit_var = mean(pit_var), .groups = "drop")
    out$coef_tbl <- bind_rows(lapply(names(res), function(k) {
      f <- res[[k]]$fixed
      data.frame(key = k, parameter = rownames(f), mean = f$mean,
                 q025 = f$`0.025quant`, q975 = f$`0.975quant`)
    }))
    out$pit <- lapply(res, `[[`, "pit")
    print(out$cv_tbl %>% mutate(across(where(is.numeric), ~ round(.x, 3))))
    print(out$cv_sum)
  }
  print(status)
  out
}
cat("\n[F0] Setup complete.\n")


#   IRS COVERAGE: MODEL COMPARISON (M1-M8) + M4 FORECAST 2018-2030
#  Same steps as the IRS pipeline (chunks 23-27). Changed only: outcome from
#  MAP_5km, covariates from memory, caches in memory, outputs in FC$IRScoverage.

inla.setOption(num.threads = 1)
set.seed(20260829)

outcome_name    <- "IRScoverage"
years_hist      <- 2000:2017
years_train     <- 2000:2014
years_test      <- 2015:2017
years_forecast  <- 2018:2030
n_bins <- 30

## Category A covariates (16; education and water removed - GBD data cannot be shared)
irs_covs <- c("chirps", "spi3", "t2m", "d2m", "tprec", "sw1", "sw2", "runoff", "evap",
              "ndvi", "lai_high", "elev", "slope", "ntl", "built", "smod")
covariate_defs <- lapply(setNames(irs_covs, irs_covs),
                         function(nm) list(is_static = COV_CAT[[nm]]$static))
cat("Category A covariates (", length(irs_covs), "):", paste(names(covariate_defs), collapse = ", "), "\n")

##  in-memory cache (replaces the RDS cache)
if (!exists(".irs_cache")) .irs_cache <- new.env(parent = emptyenv())
o_path <- function(nm) nm
has_o  <- function(nm) exists(nm, envir = .irs_cache, inherits = FALSE)
save_o <- function(x, nm) assign(nm, x, envir = .irs_cache)
load_o <- function(nm) get(nm, envir = .irs_cache)
msg    <- function(nm, cached) message(if (cached) "[cache] " else "[run]   ", nm)

#   BUILD PANEL 
if (has_o("panel.rds")) {
  msg("panel.rds", TRUE)
  pd <- load_o("panel.rds")
  panel <- pd$panel; template <- pd$template
  valid_cells <- pd$valid_cells; coords <- pd$coords
} else {
  msg("panel.rds", FALSE)
  extract_vals <- function(x, cells)
    if (nlyr(x) == 1L) values(x)[cells] else values(x)[cells, , drop = FALSE]
  
  ## IRS target stack (MAP_5km)
  irs_obs <- map_outcome("IRScoverage", "mean", years_hist)
  if (!identical(irs_obs$years, years_hist))
    stop("Missing IRS years: ", paste(setdiff(years_hist, irs_obs$years), collapse = ", "))
  tgt_stack   <- irs_obs$r
  template    <- tgt_stack[[1]]
  valid_cells <- which(!is.na(values(template)))
  coords      <- xyFromCell(template, valid_cells)
  n_pix       <- length(valid_cells)
  
  ## Covariate stacks (memory)
  cov_stacks <- list(); cov_is_static <- list()
  for (nm in names(covariate_defs)) {
    if (covariate_defs[[nm]]$is_static) {
      cov_stacks[[nm]] <- cov_raster(nm); cov_is_static[[nm]] <- TRUE
    } else {
      miss <- setdiff(years_hist, cov_years(nm))
      if (length(miss)) stop("Missing annual layers for ", nm, ": ", paste(miss, collapse = ", "))
      cov_stacks[[nm]] <- rast(lapply(years_hist, function(y) cov_raster(nm, y)))
      cov_is_static[[nm]] <- FALSE
    }
  }
  cov_vals    <- lapply(cov_stacks, extract_vals, cells = valid_cells)
  target_vals <- extract_vals(tgt_stack, valid_cells)
  
  ## Panel
  panel_list <- vector("list", length(years_hist))
  for (i in seq_along(years_hist)) {
    yr <- years_hist[i]
    d <- data.frame(pixel_id = seq_len(n_pix), x = coords[,1], y = coords[,2],
                    year = yr, target = target_vals[, i])
    for (nm in names(cov_vals))
      d[[nm]] <- if (cov_is_static[[nm]]) cov_vals[[nm]] else cov_vals[[nm]][, i]
    panel_list[[i]] <- d
  }
  panel <- bind_rows(panel_list) %>% filter(!is.na(target))
  for (nm in names(cov_vals)) panel <- panel[!is.na(panel[[nm]]), ]
  
  panel <- panel %>%
    group_by(pixel_id) %>% arrange(year, .by_group = TRUE) %>%
    mutate(target_lag = dplyr::lag(target)) %>% ungroup() %>%
    filter(!is.na(target_lag))
  panel$year_id <- match(panel$year, sort(unique(panel$year)))
  panel$time    <- panel$year - min(years_hist)
  
  save_o(list(panel = panel, template = template,
              valid_cells = valid_cells, coords = coords), "panel.rds")
  rm(cov_stacks, cov_vals, target_vals, panel_list); invisible(gc(verbose = FALSE))
}
n_pix <- length(valid_cells)
cat("Panel rows:", nrow(panel), "\n")

#  VIF + CORRELATION SELECTION 
if (has_o("vif_selection.rds")) {
  msg("vif_selection.rds", TRUE)
  vif_out <- load_o("vif_selection.rds"); selected_covs <- vif_out$selected_covs
} else {
  msg("vif_selection.rds", FALSE)
  all_covs <- names(covariate_defs)
  vif_data <- panel[panel$year == 2010, all_covs] %>% na.omit()
  if (nrow(vif_data) > 10000)
    vif_data <- vif_data[sample.int(nrow(vif_data), 10000), ]
  vif_vals <- car::vif(lm(scale(vif_data[[1]]) ~ ., data = vif_data))
  selected_covs <- names(vif_vals)[vif_vals <= 10]
  cm <- cor(vif_data, use = "pairwise.complete.obs")
  hp <- which(abs(cm) > 0.8 & abs(cm) < 1, arr.ind = TRUE)
  dropped <- character(0)
  if (nrow(hp)) {
    for (i in seq_len(nrow(hp))) {
      r1 <- rownames(cm)[hp[i,1]]; r2 <- colnames(cm)[hp[i,2]]
      if (r1 < r2 && r1 %in% selected_covs && r2 %in% selected_covs)
        dropped <- union(dropped, if (vif_vals[r1] >= vif_vals[r2]) r1 else r2)
    }
    selected_covs <- setdiff(selected_covs, dropped)
  }
  vif_out <- list(vif_values = vif_vals, cor_matrix = cm,
                  dropped_for_corr = dropped, selected_covs = selected_covs)
  save_o(vif_out, "vif_selection.rds")
}
cat("Selected covariates:", paste(selected_covs, collapse = ", "), "\n")
rw2_covs <- intersect(names(sort(vif_out$vif_values))[1:min(8, length(selected_covs))],
                      selected_covs)
cat("RW2 subset:", paste(rw2_covs, collapse = ", "), "\n")

#  TRAIN / TEST SPLIT + BINNING 
if (has_o("binned_train_test.rds")) {
  msg("binned_train_test.rds", TRUE)
  bt <- load_o("binned_train_test.rds")
  panel_train <- bt$panel_train; panel_test <- bt$panel_test
} else {
  msg("binned_train_test.rds", FALSE)
  panel_train <- panel[panel$year %in% years_train, ]
  panel_test  <- panel[panel$year %in% years_test, ]
  for (v in selected_covs)
    panel_train[[paste0(v, "_bin")]] <- inla.group(panel_train[[v]], n = n_bins,
                                                   method = "quantile")
  for (v in selected_covs) {
    bv <- sort(unique(panel_train[[paste0(v, "_bin")]]))
    panel_test[[paste0(v, "_bin")]] <- vapply(panel_test[[v]],
                                              function(x) bv[which.min(abs(bv - x))], numeric(1))
  }
  panel_train$Intercept <- 1; panel_test$Intercept <- 1
  panel_train$response  <- panel_train$target
  panel_test$response   <- panel_test$target
  save_o(list(panel_train = panel_train, panel_test = panel_test), "binned_train_test.rds")
}
cat("Train:", nrow(panel_train), "| Test:", nrow(panel_test), "\n")

#  SPDE MESH + CAR GRAPH 
if (has_o("mesh_spde.rds") && has_o("car_graph.rds")) {
  msg("mesh_spde.rds", TRUE); mo <- load_o("mesh_spde.rds")
  mesh <- mo$mesh; spde <- mo$spde; spde_index <- mo$spde_index
  msg("car_graph.rds", TRUE); cg <- load_o("car_graph.rds")
  graph <- cg$graph; pixel_to_car <- cg$pixel_to_car
} else {
  msg("mesh_spde.rds", FALSE)
  cm <- as.matrix(unique(panel[, c("x","y")]))
  if (nrow(cm) > 3000L) { set.seed(123); cm <- cm[sample.int(nrow(cm), 3000L), ] }
  mesh <- fm_mesh_2d_inla(loc = cm, max.edge = c(120000, 300000),
                          cutoff = 30000, offset = c(200000, 400000))
  spde <- inla.spde2.pcmatern(mesh, alpha = 2, prior.range = c(100000, 0.5),
                              prior.sigma = c(1, 0.01), constr = TRUE)
  spde_index <- inla.spde.make.index("spatial", n.spde = spde$n.spde)
  save_o(list(mesh = mesh, spde = spde, spde_index = spde_index), "mesh_spde.rds")
  
  msg("car_graph.rds", FALSE)
  cc <- as.matrix(unique(panel[, c("x","y")]))
  if (nrow(cc) > 3000L) { set.seed(123); cc <- cc[sample.int(nrow(cc), 3000L), ] }
  nb <- dnearneigh(cc, d1 = 0, d2 = 50000)
  graph <- Matrix::Matrix(nb2mat(nb, style = "B", zero.policy = TRUE), sparse = TRUE)
  ccd <- as.data.frame(cc); colnames(ccd) <- c("x","y"); ccd$graph_index <- 1:nrow(ccd)
  pixel_to_car <- left_join(panel[, c("pixel_id","x","y")] %>% distinct(),
                            ccd, by = c("x","y")) %>% filter(!is.na(graph_index))
  save_o(list(graph = graph, pixel_to_car = pixel_to_car), "car_graph.rds")
}
cat("Mesh:", mesh$n, "| CAR nodes:", nrow(graph), "\n")

#  FORMULAS 
rw2_terms <- paste(paste0("f(", rw2_covs,
                          "_bin, model='rw2', scale.model=TRUE, constr=TRUE)"), collapse = " + ")
n_yr <- length(years_hist)
panel_train <- left_join(panel_train, pixel_to_car, by = "pixel_id")
panel_test  <- left_join(panel_test,  pixel_to_car, by = "pixel_id")

fM1 <- as.formula(paste("response ~ -1 + Intercept + target_lag +", rw2_terms,
                        "+ f(spatial, model=spde)", "+ f(year_id, model='ar1', values = 1:", n_yr, ")"))
fM4 <- as.formula(paste("response ~ -1 + Intercept + target_lag +", rw2_terms,
                        "+ f(graph_index, model='bym2', graph=graph, constr=TRUE, scale.model=TRUE)",
                        "+ f(year_id, model='ar1', values = 1:", n_yr, ")"))
fM5 <- as.formula(paste("response ~ -1 + Intercept + target_lag + time +",
                        paste(selected_covs, collapse = " + ")))

#  INLA MODELS (M1, M4, M5) 
fit_inla <- function(formula, name, type, dtr, dte) {
  cache <- paste0("fit_", name, "_test.rds")
  if (has_o(cache)) { msg(cache, TRUE); return(load_o(cache)) }
  msg(cache, FALSE)
  fit <- NULL; pred <- NULL
  if (type == "spde") {
    A_tr <- inla.spde.make.A(mesh, loc = coords[dtr$pixel_id, , drop = FALSE])
    A_te <- inla.spde.make.A(mesh, loc = coords[dte$pixel_id, , drop = FALSE])
    ec   <- c("Intercept", "target_lag", paste0(selected_covs, "_bin"), "year_id")
    s1 <- inla.stack(data = list(response = dtr$response), A = list(1, A_tr),
                     effects = list(dtr[, ec], spatial = spde_index$spatial), tag = "train")
    s2 <- inla.stack(data = list(response = rep(NA_real_, nrow(dte))), A = list(1, A_te),
                     effects = list(dte[, ec], spatial = spde_index$spatial), tag = "test")
    full <- inla.stack(s1, s2)
    fit <- tryCatch(inla(formula, data = inla.stack.data(full), family = "gaussian",
                         control.predictor = list(A = inla.stack.A(full), compute = TRUE),
                         control.compute = list(dic = TRUE, waic = TRUE),
                         control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                         verbose = FALSE), error = function(e) NULL)
    if (!is.null(fit)) pred <- fit$summary.fitted.values[inla.stack.index(full, tag = "test")$data, ]
  } else {
    combined <- bind_rows(dtr, dte %>% mutate(response = NA_real_))
    fit <- tryCatch(inla(formula, data = combined, family = "gaussian",
                         control.predictor = list(compute = TRUE),
                         control.compute = list(dic = TRUE, waic = TRUE),
                         control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                         verbose = FALSE), error = function(e) NULL)
    if (!is.null(fit)) pred <- fit$summary.fitted.values[(nrow(dtr) + 1):nrow(combined), ]
  }
  out <- if (is.null(fit) || is.null(pred))
    list(name = name, dic = NA_real_, waic = NA_real_, test_truth = dte$response,
         test_pred_mean = rep(NA_real_, nrow(dte)), test_pred_sd = NA_real_,
         test_pred_low = NA_real_, test_pred_high = NA_real_, converged = FALSE)
  else
    list(name = name, dic = fit$dic$dic, waic = fit$waic$waic, test_truth = dte$response,
         test_pred_mean = pred$mean, test_pred_sd = pred$sd,
         test_pred_low = pred$`0.025quant`, test_pred_high = pred$`0.975quant`, converged = TRUE)
  save_o(out, cache); out
}
results <- list()
results$M1 <- fit_inla(fM1, "M1", "spde", panel_train, panel_test)
results$M4 <- fit_inla(fM4, "M4", "car",  panel_train, panel_test)
results$M5 <- fit_inla(fM5, "M5", "none", panel_train, panel_test)

# Feature preparation 
coords_xy <- data.frame(pixel_id = seq_len(nrow(coords)), x = coords[, 1], y = coords[, 2])
stopifnot(all(panel_train$pixel_id %in% coords_xy$pixel_id),
          all(panel_test$pixel_id  %in% coords_xy$pixel_id))
panel_train <- merge(panel_train, coords_xy, by = "pixel_id", all.x = TRUE)
panel_test  <- merge(panel_test,  coords_xy, by = "pixel_id", all.x = TRUE)
panel_train$Intercept <- 1; panel_test$Intercept <- 1
ml_cols <- c(selected_covs, "x", "y", "target_lag", "time")
miss_tr <- setdiff(c(ml_cols, "Intercept", "response", "year", "pixel_id"), names(panel_train))
miss_te <- setdiff(c(ml_cols, "Intercept", "response", "year", "pixel_id"), names(panel_test))
if (length(miss_tr)) stop("panel_train missing: ", paste(miss_tr, collapse = ", "))
if (length(miss_te)) stop("panel_test  missing: ", paste(miss_te,  collapse = ", "))

#   M3 LightGBM 
if (has_o("fit_M3_test.rds")) {
  msg("fit_M3_test.rds", TRUE); results$M3 <- load_o("fit_M3_test.rds")
} else {
  msg("fit_M3_test.rds", FALSE)
  trf <- panel_train[panel_train$year <= 2013, ]
  trv <- panel_train[panel_train$year == 2014, ]
  lg <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data   = lgb.Dataset(as.matrix(trf[, ml_cols]), label = trf$response),
    valids = list(val = lgb.Dataset(as.matrix(trv[, ml_cols]), label = trv$response)),
    nrounds = 2000, early_stopping_rounds = 50, verbose = -1)
  results$M3 <- list(name = "M3", dic = NA_real_, waic = NA_real_,
                     test_truth = panel_test$response,
                     test_pred_mean = predict(lg, as.matrix(panel_test[, ml_cols])),
                     test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
                     best_iter = lg$best_iter, converged = TRUE)
  save_o(results$M3, "fit_M3_test.rds")
}

# M6 Random Forest 
if (has_o("fit_M6_test.rds")) {
  msg("fit_M6_test.rds", TRUE); results$M6 <- load_o("fit_M6_test.rds")
} else {
  msg("fit_M6_test.rds", FALSE)
  rf <- ranger(response ~ ., data = panel_train[, c(ml_cols, "response")],
               num.trees = 500, mtry = floor(sqrt(length(ml_cols))),
               min.node.size = 5, seed = 123)
  results$M6 <- list(name = "M6", dic = NA_real_, waic = NA_real_,
                     test_truth = panel_test$response,
                     test_pred_mean = predict(rf, data = panel_test[, ml_cols])$predictions,
                     test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
                     converged = TRUE)
  save_o(results$M6, "fit_M6_test.rds")
}

# M7 Elastic Net 
if (has_o("fit_M7_test.rds")) {
  msg("fit_M7_test.rds", TRUE); results$M7 <- load_o("fit_M7_test.rds")
} else {
  msg("fit_M7_test.rds", FALSE)
  en <- cv.glmnet(x = as.matrix(panel_train[, ml_cols]), y = panel_train$response,
                  alpha = 0.5, nfolds = 5)
  results$M7 <- list(name = "M7", dic = NA_real_, waic = NA_real_,
                     test_truth = panel_test$response,
                     test_pred_mean = as.numeric(predict(en, newx = as.matrix(panel_test[, ml_cols]),
                                                         s = "lambda.min")),
                     test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
                     lambda_min = en$lambda.min, converged = TRUE)
  save_o(results$M7, "fit_M7_test.rds")
}

#  M8 GAMM + 8. STACKING (M2) 
n_yr <- length(years_hist)
valid_fit <- function(r, n = nrow(panel_test)) {
  is.list(r) && isTRUE(r$converged) && length(r$test_pred_mean) == n &&
    length(r$test_truth) == n && !anyNA(r$test_pred_mean) &&
    identical(r$test_truth, panel_test$response)
}
load_valid <- function(file) {
  if (!has_o(file)) return(NULL)
  r <- tryCatch(load_o(file), error = function(e) NULL)
  if (valid_fit(r)) return(r)
  message("[stale] ", file, " is invalid -> rebuilding")
  rm(list = file, envir = .irs_cache)
  NULL
}
m8_formula <- as.formula(paste(
  "response ~ te(x, y, year, d = c(2, 1), bs = c('tp', 'tp')) +",
  paste(selected_covs, collapse = " + "), "+ target_lag"))
fit_m8 <- function(train, newdata) {
  gg <- tryCatch(bam(m8_formula, data = train, discrete = TRUE, nthreads = 4),
                 error = function(e) { message("M8 bam() failed: ", conditionMessage(e)); NULL })
  if (is.null(gg)) return(rep(NA_real_, nrow(newdata)))
  as.numeric(predict(gg, newdata = newdata))
}

m8 <- load_valid("fit_M8_test.rds")
if (!is.null(m8)) {
  msg("fit_M8_test.rds", TRUE); results$M8 <- m8
} else {
  msg("fit_M8_test.rds", FALSE)
  m8_need <- c("response", "year", "x", "y", "target_lag", selected_covs)
  miss8 <- setdiff(m8_need, names(panel_train))
  if (length(miss8)) stop("M8 training frame missing: ", paste(miss8, collapse = ", "))
  miss8t <- setdiff(m8_need, names(panel_test))
  if (length(miss8t)) stop("M8 test frame missing: ", paste(miss8t, collapse = ", "))
  pm <- fit_m8(panel_train, panel_test)
  results$M8 <- list(name = "M8", dic = NA_real_, waic = NA_real_,
                     test_truth = panel_test$response, test_pred_mean = pm,
                     test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
                     converged = !anyNA(pm))
  if (valid_fit(results$M8)) save_o(results$M8, "fit_M8_test.rds")
}
cat("M8 test NAs:", sum(is.na(results$M8$test_pred_mean)), "\n")
stopifnot(identical(results$M1$test_truth, results$M8$test_truth))

m2 <- load_valid("fit_M2_test.rds")
if (!is.null(m2)) {
  msg("fit_M2_test.rds", TRUE); results$M2 <- m2
} else {
  msg("fit_M2_test.rds", FALSE)
  old_threads <- 1
  inla.setOption(num.threads = 4)
  vfit <- panel_train[panel_train$year <= 2013, ]
  vval <- panel_train[panel_train$year == 2014, ]
  
  val_M1 <- if (has_o("stack_val_M1.rds")) load_o("stack_val_M1.rds") else NULL
  if (!is.null(val_M1) && (length(val_M1) != nrow(vval) || anyNA(val_M1))) {
    message("[stale] stack_val_M1 invalid -> rebuilding"); val_M1 <- NULL
  }
  if (is.null(val_M1)) {
    cat("  [run]   stack_val_M1\n")
    fM1_stack <- as.formula(paste(
      "response ~ -1 + Intercept + target_lag + time +", paste(selected_covs, collapse = " + "),
      "+ f(spatial, model=spde)", "+ f(year_id, model='ar1', values = 1:", n_yr, ")"))
    A_f <- inla.spde.make.A(mesh, loc = as.matrix(vfit[, c("x", "y")]))
    A_v <- inla.spde.make.A(mesh, loc = as.matrix(vval[, c("x", "y")]))
    ec  <- c("Intercept", "target_lag", "time", selected_covs, "year_id")
    s1 <- inla.stack(data = list(response = vfit$response), A = list(1, A_f),
                     effects = list(vfit[, ec], spatial = spde_index$spatial), tag = "fit")
    s2 <- inla.stack(data = list(response = rep(NA_real_, nrow(vval))), A = list(1, A_v),
                     effects = list(vval[, ec], spatial = spde_index$spatial), tag = "val")
    full <- inla.stack(s1, s2)
    fv <- tryCatch(inla(fM1_stack, data = inla.stack.data(full), family = "gaussian",
                        control.predictor = list(A = inla.stack.A(full), compute = TRUE),
                        control.compute   = list(dic = FALSE, waic = FALSE),
                        control.inla      = list(strategy = "gaussian", int.strategy = "eb"),
                        verbose = FALSE),
                   error = function(e) { message("stack val_M1 failed: ", conditionMessage(e)); NULL })
    val_M1 <- if (!is.null(fv))
      fv$summary.fitted.values[inla.stack.index(full, tag = "val")$data, "mean"]
    else rep(NA_real_, nrow(vval))
    if (!anyNA(val_M1)) save_o(val_M1, "stack_val_M1.rds")
  } else cat("  [cache] stack_val_M1\n")
  
  cat("  [run]   val_M3\n")
  lg2 <- lgb.train(
    params  = list(objective = "regression", metric = "rmse",
                   learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data    = lgb.Dataset(as.matrix(vfit[, ml_cols]), label = vfit$response),
    nrounds = results$M3$best_iter %||% 1000, verbose = -1)
  val_M3 <- as.numeric(predict(lg2, as.matrix(vval[, ml_cols])))
  cat("  [run]   val_M7\n")
  en2 <- cv.glmnet(as.matrix(vfit[, ml_cols]), vfit$response, alpha = 0.5, nfolds = 5)
  val_M7 <- as.numeric(predict(en2, as.matrix(vval[, ml_cols]), s = "lambda.min"))
  cat("  [run]   val_M8\n")
  val_M8 <- fit_m8(vfit, vval)
  inla.setOption(num.threads = old_threads)
  
  P  <- cbind(M1 = val_M1, M3 = val_M3, M7 = val_M7, M8 = val_M8)
  y  <- vval$response
  ok <- stats::complete.cases(P) & !is.na(y)
  if (sum(ok) < 100 * ncol(P))
    stop("Too few complete validation rows (", sum(ok), "); NA components: ",
         paste(colnames(P)[colSums(is.na(P)) > 0], collapse = ", "))
  P_ok <- P[ok, , drop = FALSE]; y_ok <- y[ok]
  qp   <- solve.QP(crossprod(P_ok) + diag(1e-8, ncol(P_ok)), crossprod(P_ok, y_ok),
                   cbind(rep(1, ncol(P_ok)), diag(ncol(P_ok))), c(1, rep(0, ncol(P_ok))), meq = 1)
  sw   <- setNames(qp$solution, colnames(P_ok))
  sw[abs(sw) < 1e-6] <- 0
  sw   <- sw / sum(sw)
  save_o(sw, "stack_weights.rds")
  cat("Stack weights:", paste(sprintf("%s=%.3f", names(sw), sw), collapse = ", "), "\n")
  
  comp_full <- cbind(M1 = results$M1$test_pred_mean, M3 = results$M3$test_pred_mean,
                     M7 = results$M7$test_pred_mean, M8 = results$M8$test_pred_mean)
  keep    <- names(sw)[sw > 0]
  comp    <- comp_full[, keep, drop = FALSE]
  m2_pred <- as.numeric(comp %*% sw[keep])
  m2_pred[!stats::complete.cases(comp)] <- NA_real_
  results$M2 <- list(name = "M2", dic = NA_real_, waic = NA_real_,
                     test_truth = panel_test$response, test_pred_mean = m2_pred,
                     test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
                     stack_weights = sw, converged = !anyNA(m2_pred))
  if (valid_fit(results$M2)) save_o(results$M2, "fit_M2_test.rds")
}
cat("M2 test NAs:", sum(is.na(results$M2$test_pred_mean)), "\n")

#  COMPARISON TABLE 
all_models <- c("M1","M2","M3","M4","M5","M6","M7","M8")
comparison <- bind_rows(lapply(results[all_models], function(r) {
  err <- r$test_pred_mean - r$test_truth
  if (all(is.na(err))) stop("Model ", r$name, " produced no test predictions (all NA)")
  data.frame(model = r$name, test_RMSE = sqrt(mean(err^2, na.rm = TRUE)),
             test_MAE = mean(abs(err), na.rm = TRUE), DIC = r$dic, WAIC = r$waic)
})) %>% arrange(test_RMSE)
print(comparison)
best_model_name <- comparison$model[1]
cat("\nBest model:", best_model_name, "\n")
save_o(comparison, "comparison_table.rds")

#   M4 FORECAST 2018-2030 (chunk 27)

decay_tau     <- Inf    # Inf = pure M4 recursion (main run). 15 = labelled sensitivity run
src_cap_year  <- 2025   # last year with real covariates; later years frozen
inla_threads  <- "4:1"
validate_M4         <- TRUE
stop_if_M4_not_best <- TRUE
attempts <- data.frame(frac = c(0.25, 0.25, 0.10), mode = c("compact", "classic", "classic"),
                       stringsAsFactors = FALSE)
tag  <- if (is.finite(decay_tau)) paste0("_tau", decay_tau) else ""
rmse <- function(p, y) sqrt(mean((p - y)^2, na.rm = TRUE))
inla.setOption(num.threads = inla_threads)

# Connected BYM2 graph + every pixel mapped to its nearest node 
nodes  <- pixel_to_car[order(pixel_to_car$graph_index), ]
n_node <- nrow(nodes)
stopifnot(identical(as.integer(nodes$graph_index), seq_len(n_node)))
cc <- as.matrix(nodes[, c("x", "y")])
stopifnot(!any(duplicated(cc)))
build_graph <- function(cc, ks = 6:12) {
  for (k in ks) {
    nb <- spdep::knn2nb(spdep::knearneigh(cc, k = k), sym = TRUE)
    nc <- spdep::n.comp.nb(nb)$nc
    cat(sprintf("  k=%d -> %d connected component(s)\n", k, nc))
    if (nc == 1) break
  }
  if (nc != 1) stop("Graph still disconnected at k=", max(ks))
  Matrix::Matrix(spdep::nb2mat(nb, style = "B", zero.policy = TRUE), sparse = TRUE)
}
graph <- build_graph(cc)
nearest_node <- function(xy, cc, chunk = 2000L) {
  out <- integer(nrow(xy))
  for (ii in split(seq_len(nrow(xy)), ceiling(seq_len(nrow(xy)) / chunk))) {
    d <- outer(xy[ii, 1], cc[, 1], "-")^2 + outer(xy[ii, 2], cc[, 2], "-")^2
    out[ii] <- max.col(-d, ties.method = "first")
  }
  out
}
node_of_pixel <- nearest_node(coords, cc)
panel_train$graph_index <- node_of_pixel[panel_train$pixel_id]
panel_test$graph_index  <- node_of_pixel[panel_test$pixel_id]
stopifnot(!anyNA(panel_train$graph_index), !anyNA(panel_test$graph_index))

#  Re-validate M4 on the new graph 
rw2_terms <- paste0("f(", rw2_covs, "_bin, model='rw2', scale.model=TRUE, constr=TRUE)",
                    collapse = " + ")
make_f4 <- function(n_yr) as.formula(paste(
  "response ~ -1 + Intercept + target_lag +", rw2_terms,
  "+ f(graph_index, model='bym2', graph=graph, constr=TRUE, scale.model=TRUE)",
  "+ f(year_id, model='ar1', values = 1:", n_yr, ")"))
m4_sigma_src <- results$M4
val <- NULL
if (validate_M4) {
  if (has_o("m4_newgraph_validation")) {
    cat("[cache] m4_newgraph_validation\n"); val <- load_o("m4_newgraph_validation")
  } else {
    cat("[run]   M4 validation refit (subset)\n")
    stopifnot(identical(panel_test$response, results$M1$test_truth))
    set.seed(1)
    up <- unique(panel_train$pixel_id); kp <- sample(up, ceiling(0.25 * length(up)))
    tr_s <- panel_train[panel_train$pixel_id %in% kp, ]
    te_s <- panel_test[panel_test$pixel_id %in% kp, ]
    comb <- bind_rows(tr_s, te_s %>% mutate(response = NA_real_))
    fit_t <- tryCatch(
      inla(make_f4(max(comb$year_id)), data = comb, family = "gaussian",
           control.predictor = list(compute = TRUE),
           control.compute   = list(dic = FALSE, waic = FALSE),
           control.inla      = list(strategy = "gaussian", int.strategy = "eb"),
           num.threads = inla_threads, verbose = FALSE),
      error = function(e) { message("M4 validation failed: ", conditionMessage(e)); NULL })
    if (!is.null(fit_t)) {
      idx <- which(panel_test$pixel_id %in% kp)
      p4  <- fit_t$summary.fitted.values$mean[(nrow(tr_s) + 1):nrow(comb)]
      y   <- panel_test$response[idx]
      stopifnot(length(p4) == length(idx))
      val <- list(idx = idx, p4 = p4, y = y, rmse_M4 = rmse(p4, y),
                  rmse_M1 = rmse(results$M1$test_pred_mean[idx], y),
                  rmse_M6 = rmse(results$M6$test_pred_mean[idx], y))
      save_o(val, "m4_newgraph_validation")
      rm(fit_t, comb, tr_s, te_s); invisible(gc(verbose = FALSE))
    }
  }
  if (!is.null(val)) {
    cat(sprintf("Subset test RMSE | M4 (new graph): %.5f | M1: %.5f | M6: %.5f\n",
                val$rmse_M4, val$rmse_M1, val$rmse_M6))
    m4_sigma_src <- list(test_pred_mean = val$p4, test_truth = val$y)
    if (val$rmse_M4 > min(val$rmse_M1, val$rmse_M6)) {
      msg_txt <- "M4 does NOT beat M1/M6 on the new graph: use the second-winner model."
      if (stop_if_M4_not_best) stop(msg_txt) else warning(msg_txt)
    }
  } else warning("M4 could not be validated on the new graph; ranking is unconfirmed.")
}

#  Full-history M4 refit (subsample of pixels, all years) 
ph <- bind_rows(panel_train, panel_test)
ph <- ph[ph$year %in% years_hist, ]
ph$graph_index <- node_of_pixel[ph$pixel_id]
for (v in rw2_covs)
  ph[[paste0(v, "_bin")]] <- inla.group(ph[[v]], n = n_bins, method = "quantile")
ph$year_id   <- match(ph$year, sort(unique(ph$year)))
n_yr_full    <- max(ph$year_id)
ph$Intercept <- 1
ph$response  <- ph$target
fM4_full <- make_f4(n_yr_full)
fit_cols <- c("response", "Intercept", "target_lag", paste0(rw2_covs, "_bin"),
              "year_id", "graph_index")

if (has_o("fit_M4_full_v2")) {
  cat("[cache] fit_M4_full_v2\n"); m4_full <- load_o("fit_M4_full_v2")
} else {
  cat("[run]   fit_M4_full_v2\n")
  has_mode <- "inla.mode" %in% names(formals(INLA::inla))
  fit <- NULL; used <- NULL
  all_pix <- unique(ph$pixel_id)
  for (a in seq_len(nrow(attempts))) {
    frac <- attempts$frac[a]; mode <- attempts$mode[a]
    if (mode == "compact" && !has_mode) next
    set.seed(1)
    keep_pix <- sample(all_pix, ceiling(frac * length(all_pix)))
    dat <- ph[ph$pixel_id %in% keep_pix, fit_cols]
    cat(sprintf("  attempt %d: %.0f%% of pixels (%d rows), mode=%s\n", a, 100 * frac, nrow(dat), mode))
    args <- list(formula = fM4_full, data = dat, family = "gaussian",
                 control.predictor = list(compute = FALSE),
                 control.compute   = list(dic = FALSE, waic = FALSE),
                 control.inla      = list(strategy = "gaussian", int.strategy = "eb"),
                 num.threads = inla_threads, verbose = FALSE)
    if (mode == "compact") args$inla.mode <- "compact"
    t0  <- Sys.time()
    fit <- tryCatch(do.call(INLA::inla, args),
                    error = function(e) { message("  failed: ", conditionMessage(e)); NULL })
    if (!is.null(fit)) { used <- list(frac = frac, mode = mode)
    cat("  OK in", format(round(Sys.time() - t0, 1)), "\n"); break }
    rm(dat); invisible(gc(verbose = FALSE))
  }
  if (is.null(fit)) stop("All M4 attempts failed. Use the M1 fallback (second best model).")
  bm <- fit$summary.random$graph_index
  stopifnot(nrow(bm) == 2 * n_node, all(bm$ID[seq_len(n_node)] == seq_len(n_node)))
  rho_row <- grep("Rho.*year_id", rownames(fit$summary.hyperpar), ignore.case = TRUE)
  if (!length(rho_row)) message("AR1 rho not found in hyperpar; using 0.9")
  ye <- fit$summary.random$year_id
  m4_full <- list(
    fixed  = setNames(fit$summary.fixed$mean, rownames(fit$summary.fixed)),
    rw2    = setNames(lapply(rw2_covs, function(v) {
      r <- fit$summary.random[[paste0(v, "_bin")]]
      tab <- data.frame(id = r$ID, effect = r$mean); tab[order(tab$id), ] }), rw2_covs),
    bym2_b = bm$mean[seq_len(n_node)],
    y_last = ye$mean[ye$ID == n_yr_full],
    phi    = if (length(rho_row)) fit$summary.hyperpar[rho_row[1], "mean"] else 0.9,
    n_yr   = n_yr_full, fit_frac = used$frac, fit_mode = used$mode)
  save_o(m4_full, "fit_M4_full_v2")
  rm(fit); invisible(gc(verbose = FALSE))
}
cat("M4 fixed effects:\n"); print(round(m4_full$fixed, 4))
cat("AR1 phi:", round(m4_full$phi, 3), "| y_last:", round(m4_full$y_last, 5), "\n")

#  Helpers 
rw2_effect <- function(x, tab) {
  brk <- c(-Inf, head(tab$id, -1) + diff(tab$id) / 2, Inf)
  e   <- tab$effect[findInterval(x, brk)]
  e[is.na(e)] <- 0
  e
}
cov_cache <- new.env()
load_cov_year <- function(nm, yr) {
  spec <- covariate_defs[[nm]]
  key  <- paste(nm, if (spec$is_static) "static" else yr)
  if (!is.null(cov_cache[[key]])) return(cov_cache[[key]])
  if (!spec$is_static && !cov_has(nm, yr)) return(rep(NA_real_, n_pix))
  v <- cov_vector(nm, if (spec$is_static) NA else yr)[valid_cells]
  cov_cache[[key]] <- v
  v
}

#  Pixel spatial effect + in-sample reconstruction check 
spatial_all <- m4_full$bym2_b[node_of_pixel]
stopifnot(!anyNA(spatial_all))
chk <- ph[ph$year == max(years_hist), ]
lp_chk <- as.numeric(m4_full$fixed["Intercept"]) +
  as.numeric(m4_full$fixed["target_lag"]) * chk$target_lag +
  m4_full$y_last + spatial_all[chk$pixel_id]
for (v in rw2_covs) lp_chk <- lp_chk + rw2_effect(chk[[v]], m4_full$rw2[[v]])
r_m4 <- rmse(lp_chk, chk$target); r_pe <- rmse(chk$target_lag, chk$target)
cat("Manual M4 reconstruction RMSE 2017:", round(r_m4, 5), "| persistence:", round(r_pe, 5), "\n")
if (r_m4 > 1.5 * r_pe)
  warning("Reconstruction much worse than persistence: check bins/IDs before trusting the forecast.")

# Uncertainty inputs 
sigma_hat <- sd(m4_sigma_src$test_pred_mean - m4_sigma_src$test_truth, na.rm = TRUE)
b_lag     <- as.numeric(m4_full$fixed["target_lag"])
cat("sigma_hat:", round(sigma_hat, 6), "| lag coef:", round(b_lag, 4), "\n")

#  Recursive forecast 2018-2030 (layers kept in memory) 
last17     <- ph[ph$year == max(years_hist), c("pixel_id", "target")]
lag_anchor <- rep(NA_real_, n_pix); lag_anchor[last17$pixel_id] <- last17$target
lag_anchor[is.na(lag_anchor)] <- median(lag_anchor, na.rm = TRUE)
tr      <- range(ph$target, na.rm = TRUE)
tgt_min <- max(0, tr[1] - 0.3 * diff(tr))
tgt_max <- min(1, tr[2] + 0.3 * diff(tr))

current_lag <- lag_anchor
y_effect    <- m4_full$y_last
var_h       <- 0
fc_summary  <- vector("list", length(years_forecast))
fc_layers   <- list(mean = list(), lower95 = list(), upper95 = list(), sd = list())

for (i in seq_along(years_forecast)) {
  yr      <- years_forecast[i]
  state_k <- paste0("m4_forecast_state", tag, "_", yr)
  if (has_o(state_k)) {
    st <- load_o(state_k)
    current_lag <- st$lag; y_effect <- st$y_effect; var_h <- st$var_h
    fc_summary[[i]] <- st$summ
    for (s in names(fc_layers)) fc_layers[[s]][[as.character(yr)]] <- st$layers[[s]]
    cat(sprintf("  [cache] %d\n", yr)); next
  }
  h        <- yr - max(years_hist)
  w_lag    <- if (is.finite(decay_tau)) exp(-h / decay_tau) else 0
  lag_used <- w_lag * lag_anchor + (1 - w_lag) * current_lag
  src_year <- min(yr, src_cap_year)
  y_effect <- y_effect * m4_full$phi
  
  covs <- lapply(rw2_covs, load_cov_year, yr = src_year); names(covs) <- rw2_covs
  n_na <- sapply(covs, function(x) sum(is.na(x)))
  if (any(n_na > 0))
    message(sprintf("  [warn] %d: NA covariate pixels (effect set to 0): %s", yr,
                    paste(names(n_na)[n_na > 0], n_na[n_na > 0], sep = "=", collapse = ", ")))
  lp <- as.numeric(m4_full$fixed["Intercept"]) +
    as.numeric(m4_full$fixed["target_lag"]) * lag_used + y_effect + spatial_all
  for (v in rw2_covs) lp <- lp + rw2_effect(covs[[v]], m4_full$rw2[[v]])
  if (any(!is.finite(lp))) stop("Non-finite predictions in ", yr)
  pred <- pmin(pmax(lp, tgt_min), tgt_max)
  eq_est <- if (b_lag < 1) mean(lp - b_lag * lag_used) / (1 - b_lag) else NA_real_
  var_h <- sigma_hat^2 + ((1 - w_lag) * b_lag)^2 * var_h
  sd_h  <- sqrt(var_h)
  
  lay <- list(
    mean    = vec_to_rast(pred, valid_cells, sprintf("IRScoverage_%d_M4_mean", yr)),
    lower95 = vec_to_rast(pmax(pred - 1.96 * sd_h, 0), valid_cells, sprintf("IRScoverage_%d_M4_lower95", yr)),
    upper95 = vec_to_rast(pmin(pred + 1.96 * sd_h, 1), valid_cells, sprintf("IRScoverage_%d_M4_upper95", yr)),
    sd      = vec_to_rast(rep(sd_h, n_pix), valid_cells, sprintf("IRScoverage_%d_M4_sd_resid", yr)))
  for (s in names(fc_layers)) fc_layers[[s]][[as.character(yr)]] <- lay[[s]]
  
  summ <- data.frame(Year = yr, Mean = mean(pred), SD_spatial = sd(pred),
                     Min = min(pred), Max = max(pred), Residual_SD = sd_h,
                     Equilibrium_est = eq_est, Covariate_year = src_year,
                     Covariates_frozen = yr > src_cap_year)
  fc_summary[[i]] <- summ
  cat(sprintf("  %d | mean=%.5f | equil~%.5f | sd_h=%.4f | covariates=%d%s\n", yr,
              summ$Mean, eq_est, sd_h, src_year, if (yr > src_cap_year) " (frozen)" else ""))
  current_lag <- pred
  save_o(list(lag = pred, y_effect = y_effect, var_h = var_h, summ = summ, layers = lay), state_k)
  rm(covs, lp, pred); invisible(gc(verbose = FALSE))
}
forecast_summary <- bind_rows(fc_summary)
print(forecast_summary)

#  Keep everything in memory 
irs_obs_stack <- map_outcome("IRScoverage", "mean", years_hist)$r
FC$IRScoverage <- list(
  outcome = "IRScoverage", forecast_model = "M4 (lag + RW2 + BYM2 + AR1)",
  years_observed = years_hist, years_forecast = years_forecast,
  selected_covs = selected_covs, rw2_covs = rw2_covs, vif = vif_out,
  comparison = comparison, best_model_test = best_model_name, m4_validation = val,
  forecast_summary = forecast_summary,
  settings = data.frame(
    Parameter = c("Model", "Fit pixel fraction", "Fit mode", "BYM2 nodes", "AR1 phi",
                  "Lag coefficient", "One-step sigma", "Damping tau",
                  "Covariates observed to", "Output envelope"),
    Value = as.character(c("M4 (lag + RW2 + BYM2 + AR1)", m4_full$fit_frac %||% NA,
                           m4_full$fit_mode %||% NA, n_node, round(m4_full$phi, 4), round(b_lag, 4),
                           round(sigma_hat, 6), decay_tau, src_cap_year,
                           paste(round(c(tgt_min, tgt_max), 4), collapse = " - ")))),
  mean    = c(irs_obs_stack, rast(unname(fc_layers$mean))),   # observed 2000-2017 + forecast
  lower95 = rast(unname(fc_layers$lower95)),
  upper95 = rast(unname(fc_layers$upper95)),
  sd      = rast(unname(fc_layers$sd)))
inla.setOption(num.threads = 1)
rm(ph, chk, lp_chk, fc_layers); invisible(gc(verbose = FALSE))
cat("\n[F1] IRScoverage done -> FC$IRScoverage\n")


#   PfPR: VIF selection + M1 (static SPDE + RW2 year + SPDE x AR1) +
#      9-model comparison + posterior prediction 2000-2030 + validation
suppressPackageStartupMessages(library(INLA))

## SETUP + COVARIATES 
cov_names <- c("t2m", "d2m", "tprec", "sw1", "spi3",
               "ndvi", "elev", "slope", "ntl", "built")   # education, water removed
template     <- template_5km
n_grid_cells <- ncell(template)
grid_cells   <- seq_len(n_grid_cells)
grid_xy      <- xyFromCell(template, grid_cells); colnames(grid_xy) <- c("x", "y")
for (v in c("elev", "slope")) if (!cov_has(v)) stop("Missing static raster: ", v)

pf_static <- list(elev = cov_vector("elev"), slope = cov_vector("slope"))
pf_fallback_log <- list()
pf_cov <- function(v, yr) {
  if (v %in% names(pf_static)) return(pf_static[[v]])
  if (cov_has(v, yr)) return(cov_vector(v, yr))
  if (exists("historical_years") && yr > max(historical_years)) {   # forecast years only
    use <- tail(cov_years(v)[cov_years(v) < yr], 5L)
    if (!length(use)) stop("Missing raster: ", v, " ", yr)
    M <- vapply(use, function(y) cov_vector(v, y), numeric(n_grid_cells))
    x <- rowMeans(M, na.rm = TRUE); x[is.nan(x)] <- NA_real_
    pf_fallback_log[[length(pf_fallback_log) + 1]] <<-
      data.frame(covariate = v, year = yr, used = paste(range(use), collapse = "-"))
    return(x)
  }
  stop("Missing raster: ", v, " ", yr)
}
extract_covariates_year <- function(year_value, cells) {
  cells <- unique(as.integer(cells))
  out <- data.frame(cell = cells)
  for (v in c("t2m", "d2m", "tprec", "sw1", "spi3", "ndvi", "ntl", "built"))
    out[[v]] <- pf_cov(v, year_value)[cells]
  out$elev  <- pf_static$elev[cells]
  out$slope <- pf_static$slope[cells]
  out
}

## HISTORICAL PfPR (MAP_5km) + dat_fit 
pf_med <- map_outcome("PfPR", "mean")
historical_years <- pf_med$years
pf_lo  <- map_outcome("PfPR", "lower95", historical_years)
pf_hi  <- map_outcome("PfPR", "upper95", historical_years)
prior_sd_prop <- 0.20
cat("PfPR years:", min(historical_years), "-", max(historical_years), "\n")

load_hist_year <- function(yr) {
  i   <- match(yr, historical_years)
  med <- values(pf_med$r[[i]], mat = FALSE)[grid_cells]
  lo  <- if (yr %in% pf_lo$years) values(pf_lo$r[[match(yr, pf_lo$years)]], mat = FALSE)[grid_cells] else NULL
  hi  <- if (yr %in% pf_hi$years) values(pf_hi$r[[match(yr, pf_hi$years)]], mat = FALSE)[grid_cells] else NULL
  sd_vals <- if (!is.null(lo) && !is.null(hi)) (hi - lo) / (2 * qnorm(0.975)) else prior_sd_prop * med
  data.frame(cell = grid_cells, year = yr, median_rate = med, sd_rate = sd_vals)
}
hist_all <- bind_rows(lapply(historical_years, load_hist_year))
hist_all <- hist_all %>%
  filter(!is.na(median_rate), median_rate > 1e-6, median_rate < 1 - 1e-6,
         !is.na(sd_rate), sd_rate > 0) %>%
  mutate(logit_rate = qlogis(median_rate),
         sd_logit   = sd_rate / (median_rate * (1 - median_rate)),
         precision  = 1 / sd_logit^2) %>%
  filter(is.finite(logit_rate), is.finite(precision), precision > 0)

cov_list <- vector("list", length(historical_years))
for (k in seq_along(historical_years)) {
  yr <- historical_years[k]
  cells_yr <- hist_all %>% filter(year == yr) %>% pull(cell) %>% unique()
  if (!length(cells_yr)) next
  tmp <- extract_covariates_year(yr, cells_yr); tmp$year <- yr
  cov_list[[k]] <- tmp
}
hist_cov <- bind_rows(cov_list); rm(cov_list)
dat_fit <- hist_all %>%
  left_join(hist_cov, by = c("cell", "year")) %>%
  filter(complete.cases(.[, cov_names])) %>%
  mutate(Intercept = 1)
xy_match <- grid_xy[match(dat_fit$cell, grid_cells), , drop = FALSE]
dat_fit$x <- xy_match[, 1]; dat_fit$y <- xy_match[, 2]
cat("dat_fit rows:", nrow(dat_fit), "| unique pixels:", n_distinct(dat_fit$cell), "\n")

##  VIF + CORRELATION SELECTION 
year_counts <- dat_fit %>% filter(complete.cases(.[, cov_names])) %>% count(year, sort = TRUE)
vif_year <- year_counts$year[1]
cat("  VIF reference year:", vif_year, "(", year_counts$n[1], "complete pixels)\n")
vif_data <- dat_fit %>% filter(year == vif_year) %>% select(all_of(cov_names)) %>% na.omit()
if (nrow(vif_data) > 10000) {
  set.seed(20260923); vif_data <- vif_data[sample.int(nrow(vif_data), 10000), ]
}
vif_model <- lm(scale(vif_data[[1]]) ~ ., data = vif_data)
vif_vals  <- car::vif(vif_model)
print(round(vif_vals, 3))
repeat {
  over <- names(vif_vals)[vif_vals > 10]
  if (!length(over)) break
  drop_var <- over[which.max(vif_vals[over])]
  cat("  Dropping", drop_var, "(VIF =", round(vif_vals[drop_var], 2), ")\n")
  keep <- setdiff(names(vif_vals), drop_var)
  vif_data2 <- vif_data[, keep, drop = FALSE]
  vif_model <- lm(scale(vif_data2[[1]]) ~ ., data = vif_data2)
  vif_vals  <- car::vif(vif_model)
}
selected_covs <- names(vif_vals)
cor_matrix <- cor(vif_data[, selected_covs, drop = FALSE], use = "pairwise.complete.obs")
high_pairs <- which(abs(cor_matrix) > 0.8 & abs(cor_matrix) < 1, arr.ind = TRUE)
dropped_for_corr <- character(0)
if (nrow(high_pairs)) {
  for (i in seq_len(nrow(high_pairs))) {
    r1 <- rownames(cor_matrix)[high_pairs[i, 1]]; r2 <- colnames(cor_matrix)[high_pairs[i, 2]]
    if (r1 < r2 && r1 %in% selected_covs && r2 %in% selected_covs)
      dropped_for_corr <- union(dropped_for_corr, if (vif_vals[r1] >= vif_vals[r2]) r1 else r2)
  }
  selected_covs <- setdiff(selected_covs, dropped_for_corr)
}
vif_out <- list(vif_values = vif_vals, cor_matrix = cor_matrix,
                dropped_for_corr = dropped_for_corr, selected_covs = selected_covs,
                vif_reference_year = vif_year)
cat("Selected covariates for modelling:", paste(selected_covs, collapse = ", "), "\n")
cat("Dropped by correlation:", paste(dropped_for_corr, collapse = ", "), "\n")

## MESH + SPDE + MAIN M1 FIT 
years_all      <- 2000:2030
n_years_all    <- length(years_all)
year_index_all <- setNames(seq_along(years_all), years_all)
dat_fit$year_id <- unname(year_index_all[as.character(dat_fit$year)])

set.seed(20260923)
mesh <- fmesher::fm_mesh_2d_inla(loc = as.matrix(dat_fit %>% select(x, y) %>% distinct()),
                                 max.edge = c(50000, 200000), cutoff = 25000, offset = c(15000, 60000))
if (mesh$n < 1500 || mesh$n > 3000) warning("Mesh nodes = ", mesh$n, "; target 1,500-3,000.")
spde <- inla.spde2.pcmatern(mesh = mesh, alpha = 2,
                            prior.range = c(50000, 0.5), prior.sigma = c(1, 0.5))
n_sp         <- spde$n.spde
field_index  <- inla.spde.make.index("field",  n.spde = n_sp, n.group = n_years_all)
static_index <- inla.spde.make.index("static", n.spde = n_sp)
form_M1 <- as.formula(paste(
  "Y ~ -1 + Intercept +", paste(selected_covs, collapse = " + "),
  "+ f(static, model = spde)",
  "+ f(year_id, model = 'rw2', values = 1:", n_years_all,
  ", constr = TRUE, scale.model = TRUE,",
  "  hyper = list(prec = list(prior = 'pc.prec', param = c(1, 0.01))))",
  "+ f(field, model = spde, group = field.group, ngroup =", n_years_all, ",",
  "  control.group = list(model = 'ar1'))"))
A_field  <- inla.spde.make.A(mesh, loc = as.matrix(dat_fit[, c("x", "y")]),
                             group = dat_fit$year_id, n.group = n_years_all)
A_static <- inla.spde.make.A(mesh, loc = as.matrix(dat_fit[, c("x", "y")]))
dat_fit$Y <- dat_fit$logit_rate
stk <- inla.stack(data = list(Y = dat_fit$Y), A = list(A_field, A_static, 1),
                  effects = list(field_index, static_index,
                                 dat_fit[, c("Intercept", selected_covs, "year_id"), drop = FALSE]),
                  tag = "fit")
inla.setOption(blas.num.threads = 1L); inla.setOption(num.threads = "1:1")
fit_M1 <- inla(form_M1, family = "gaussian", scale = dat_fit$precision,
               data = inla.stack.data(stk),
               control.predictor = list(A = inla.stack.A(stk), compute = FALSE, link = 1),
               control.compute   = list(config = TRUE, dic = TRUE, waic = TRUE, save.memory = TRUE),
               control.inla      = list(strategy = "gaussian", int.strategy = "eb"),
               verbose = TRUE, num.threads = "2:1", safe = FALSE)
if (fit_M1$mode$mode.status != 0) warning("mode.status = ", fit_M1$mode$mode.status)
print(fit_M1$summary.hyperpar)

## INLA vs RIDGE 
inla_coef <- fit_M1$summary.fixed[rownames(fit_M1$summary.fixed) != "(Intercept)", ]
inla_coef <- data.frame(parameter = rownames(inla_coef), inla_mean = inla_coef$mean,
                        inla_q025 = inla_coef$`0.025quant`, inla_q975 = inla_coef$`0.975quant`,
                        excl_zero = (inla_coef$`0.025quant` > 0) | (inla_coef$`0.975quant` < 0),
                        stringsAsFactors = FALSE)
X <- as.matrix(dat_fit[, selected_covs]); y <- dat_fit$logit_rate; w <- dat_fit$precision
ok <- complete.cases(X) & is.finite(y) & is.finite(w)
set.seed(123)
ridge_cv <- cv.glmnet(X[ok, , drop = FALSE], y[ok], weights = w[ok],
                      alpha = 0, nfolds = 5, standardize = TRUE)
ridge_coef <- as.numeric(coef(ridge_cv, s = "lambda.min"))[-1]
inla_vs_ridge <- inla_coef %>% filter(parameter != "Intercept") %>%
  left_join(data.frame(parameter = selected_covs, ridge_coef = ridge_coef), by = "parameter") %>%
  mutate(sign_match = sign(inla_mean) == sign(ridge_coef))
print(inla_vs_ridge)
cat("\nSign agreement:", round(100 * mean(inla_vs_ridge$sign_match), 1), "%\n")
rm(X, y, w, ok)

##  9-MODEL COMPARISON (M0-M8) 
rmse_fun <- function(p, y) sqrt(mean((p - y)^2, na.rm = TRUE))
mae_fun  <- function(p, y) mean(abs(p - y), na.rm = TRUE)
nth <- 4L; n_ml_train <- 200000L; n_m4_train <- 200000L
feats <- c(selected_covs, "year", "x", "y")
xy_unique <- dat_fit %>% distinct(cell, x, y)
dat_fit$node_id <- match(dat_fit$cell, xy_unique$cell)
years_tr <- sort(unique(dat_fit$year))
val_year <- tail(years_tr, 2)[1]
test_yrs <- sort(unique(dat_fit$year[dat_fit$year > val_year]))
train_all  <- dat_fit[dat_fit$year <= val_year, ]
val_all    <- dat_fit[dat_fit$year == val_year, ]
test_all   <- dat_fit[dat_fit$year  > val_year, ]
train_core <- dat_fit[dat_fit$year <  val_year, ]
set.seed(20260101)
test_sub <- test_all[sample(seq_len(nrow(test_all)), min(1000, nrow(test_all))), ]
val_sub  <- val_all[sample(seq_len(nrow(val_all)), min(20000, nrow(val_all))), ]
cat("Train:", nrow(train_all), "| Val:", nrow(val_all), "| Test (used):", nrow(test_sub), "\n")
truth_logit  <- test_sub$logit_rate
result_store <- list()

last_year_vals <- dat_fit %>% filter(year == max(dat_fit$year[dat_fit$year <= val_year])) %>%
  select(cell, lag_logit = logit_rate)
m0 <- test_sub %>% select(cell) %>% left_join(last_year_vals, by = "cell") %>% pull(lag_logit)
result_store$M0 <- list(name = "M0_persistence", pred_logit = m0, leaky = FALSE)

m1 <- tryCatch({
  idx_stack <- inla.stack.index(stk, tag = "fit")$data
  lookup <- data.frame(cell = dat_fit$cell, year = dat_fit$year,
                       fitted = fit_M1$summary.fitted.values$mean[idx_stack])
  test_sub %>% select(cell, year) %>% left_join(lookup, by = c("cell", "year")) %>% pull(fitted)
}, error = function(e) { message("M1 lookup failed: ", conditionMessage(e)); rep(NA_real_, nrow(test_sub)) })
result_store$M1 <- list(name = "M1_INLA_full", pred_logit = m1, leaky = TRUE)

m4 <- tryCatch({
  pts <- as.matrix(xy_unique[, c("x", "y")])
  cell_size <- mean(c(min(diff(sort(unique(pts[, 1])))), min(diff(sort(unique(pts[, 2]))))), na.rm = TRUE)
  nb <- spdep::dnearneigh(pts, d1 = 0, d2 = cell_size * 1.01, longlat = FALSE)
  n_nodes <- length(nb)
  nb_len  <- vapply(nb, length, integer(1))
  i_idx   <- rep(seq_len(n_nodes), nb_len)
  j_idx   <- unlist(nb, use.names = FALSE)
  keep    <- j_idx > 0L & i_idx != j_idx
  i_idx   <- i_idx[keep]; j_idx <- j_idx[keep]
  graph <- Matrix::sparseMatrix(i = i_idx, j = j_idx, x = 1, dims = c(n_nodes, n_nodes), repr = "C")
  tr4  <- train_all[sample(nrow(train_all), min(n_m4_train, nrow(train_all))), ]
  cols <- c("node_id", "year_id", selected_covs)
  d_m4 <- bind_rows(cbind(tr4[, cols], Y = tr4$logit_rate, w = tr4$precision),
                    cbind(test_sub[, cols], Y = NA_real_, w = 1))
  n_tr4 <- nrow(tr4); n_te4 <- nrow(test_sub)
  form_M4 <- as.formula(paste(
    "Y ~", paste(selected_covs, collapse = " + "),
    "+ f(node_id, model = 'bym2', graph = graph, scale.model = TRUE, constr = TRUE,",
    "    hyper = list(phi  = list(prior = 'pc', param = c(0.5, 2/3)),",
    "                 prec = list(prior = 'pc.prec', param = c(1, 0.01))))",
    "+ f(year_id, model = 'rw2', values = 1:", n_years_all, ",",
    "    constr = TRUE, scale.model = TRUE,",
    "    hyper = list(prec = list(prior = 'pc.prec', param = c(1, 0.01))))"))
  fit_M4 <- inla(form_M4, family = "gaussian", data = d_m4, scale = d_m4$w,
                 control.predictor = list(compute = TRUE), control.compute = list(config = FALSE),
                 control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                 num.threads = "2:1", verbose = FALSE)
  fit_M4$summary.fitted.values$mean[(n_tr4 + 1):(n_tr4 + n_te4)]
}, error = function(e) { message("M4 failed: ", conditionMessage(e)); rep(NA_real_, nrow(test_sub)) })
result_store$M4 <- list(name = "M4_BYM2_INLA", pred_logit = m4, leaky = FALSE)

trend <- train_all %>% group_by(cell) %>% filter(n() >= 3) %>%
  summarise(ybar = mean(logit_rate), tbar = mean(year),
            slope = sum((year - tbar) * (logit_rate - ybar)) / sum((year - tbar)^2), .groups = "drop")
m5 <- test_sub %>% select(cell, year) %>% left_join(trend, by = "cell") %>%
  mutate(p = ybar + slope * (year - tbar)) %>% pull(p)
result_store$M5 <- list(name = "M5_linear_trend", pred_logit = m5, leaky = FALSE)

safe <- function(expr, n) tryCatch(expr, error = function(e) {
  message("  predict failed: ", conditionMessage(e)); rep(NA_real_, n) })
fit_ml_models <- function(tr, new_list) {
  tr <- tr[sample(nrow(tr), min(n_ml_train, nrow(tr))), ]
  ok <- complete.cases(tr[, feats]) & is.finite(tr$logit_rate)
  tr <- as.data.frame(tr[ok, ])
  Xtr <- as.matrix(tr[, feats]); ytr <- tr$logit_rate
  mod3 <- tryCatch(lgb.train(params = list(objective = "regression", learning_rate = 0.05,
                                           num_leaves = 63, min_data_in_leaf = 50, feature_fraction = 0.8, bagging_fraction = 0.8,
                                           bagging_freq = 1, num_threads = nth, verbose = -1),
                             data = lgb.Dataset(Xtr, label = ytr), nrounds = 500, verbose = -1),
                   error = function(e) { message("M3 fit failed: ", conditionMessage(e)); NULL })
  mod6 <- tryCatch(ranger(logit_rate ~ ., data = tr[, c("logit_rate", feats)],
                          num.trees = 200, min.node.size = 20, num.threads = nth),
                   error = function(e) { message("M6 fit failed: ", conditionMessage(e)); NULL })
  mod7 <- tryCatch(cv.glmnet(Xtr, ytr, alpha = 0.5, nfolds = 5),
                   error = function(e) { message("M7 fit failed: ", conditionMessage(e)); NULL })
  f8 <- as.formula(paste("logit_rate ~", paste(selected_covs, collapse = " + "),
                         "+ s(year, k = 6) + s(x, y, bs = 'tp', k = 120)"))
  mod8 <- tryCatch(bam(f8, data = tr, method = "fREML", discrete = TRUE, nthreads = nth),
                   error = function(e) { message("M8 fit failed: ", conditionMessage(e)); NULL })
  lapply(new_list, function(nd) {
    nd <- as.data.frame(nd); Xn <- as.matrix(nd[, feats]); n <- nrow(nd); NAs <- rep(NA_real_, n)
    data.frame(
      M3 = if (!is.null(mod3)) safe(as.numeric(predict(mod3, Xn)), n) else NAs,
      M6 = if (!is.null(mod6)) safe(predict(mod6, nd[, feats], num.threads = nth)$predictions, n) else NAs,
      M7 = if (!is.null(mod7)) safe(as.numeric(predict(mod7, Xn, s = "lambda.min")), n) else NAs,
      M8 = if (!is.null(mod8)) safe(as.numeric(predict(mod8, newdata = nd, discrete = FALSE,
                                                       newdata.guaranteed = TRUE)), n) else NAs)
  })
}
cat("Fitting base ML models on years <", val_year, "(for stacking weights)...\n")
p_val <- fit_ml_models(train_core, list(val = val_sub))$val
cat("Refitting base ML models on all train years (for test)...\n")
p_te  <- fit_ml_models(train_all, list(test = test_sub))$test
result_store$M3 <- list(name = "M3_LightGBM",     pred_logit = p_te$M3, leaky = FALSE)
result_store$M6 <- list(name = "M6_RandomForest", pred_logit = p_te$M6, leaky = FALSE)
result_store$M7 <- list(name = "M7_ElasticNet",   pred_logit = p_te$M7, leaky = FALSE)
result_store$M8 <- list(name = "M8_GAM",          pred_logit = p_te$M8, leaky = FALSE)

stack_w <- NULL
m2 <- tryCatch({
  cand <- c("M3", "M6", "M7", "M8")
  good <- cand[sapply(cand, function(m) mean(is.finite(p_val[[m]])) > 0.9 && mean(is.finite(p_te[[m]])) > 0.9)]
  if (length(good) < 2) stop("fewer than 2 usable base models: ", paste(good, collapse = ","))
  P <- as.matrix(p_val[, good, drop = FALSE]); yv <- val_sub$logit_rate
  ok <- complete.cases(P) & is.finite(yv); P <- P[ok, , drop = FALSE]; yv <- yv[ok]; k <- ncol(P)
  sol <- solve.QP(Dmat = crossprod(P) + diag(1e-8, k), dvec = as.numeric(crossprod(P, yv)),
                  Amat = cbind(rep(1, k), diag(k)), bvec = c(1, rep(0, k)), meq = 1)
  w <- setNames(pmax(sol$solution, 0), colnames(P)); w <- w / sum(w)
  cat("Stacking weights:\n"); print(round(w, 3)); stack_w <- w
  as.numeric(as.matrix(p_te[, names(w), drop = FALSE]) %*% w)
}, error = function(e) { message("M2 failed: ", conditionMessage(e)); rep(NA_real_, nrow(test_sub)) })
result_store$M2 <- list(name = "M2_stacking", pred_logit = m2, leaky = FALSE)

comp <- bind_rows(lapply(result_store, function(r) {
  p <- r$pred_logit
  data.frame(model = r$name, n_valid = sum(is.finite(p)),
             rmse_logit = rmse_fun(p, truth_logit), mae_logit = mae_fun(p, truth_logit),
             rmse_prob = rmse_fun(plogis(p), test_sub$median_rate),
             mae_prob = mae_fun(plogis(p), test_sub$median_rate), in_sample = r$leaky)
})) %>% arrange(rmse_logit)
print(comp, digits = 4)

## POSTERIOR DRAWS + PREDICT ALL PIXELS 2000-2030 
prefix <- "PfPR"; n_draws <- 500; post_seed <- 456
set.seed(post_seed)
sel <- c(list(Intercept = 1), setNames(as.list(rep(1, length(selected_covs))), selected_covs),
         list(static = 1:n_sp, year_id = 1:n_years_all, field = 1:(n_sp * n_years_all)))
post <- inla.posterior.sample(n_draws, fit_M1, selection = sel)
lat_names <- rownames(post[[1]]$latent)
fe_names <- c("Intercept", selected_covs)
fe_match <- vapply(fe_names, find_latent_name, character(1), all_names = lat_names)
if (anyNA(fe_match)) stop("Unmatched fixed effects: ", paste(fe_names[is.na(fe_match)], collapse = ", "))
fe_idx   <- match(fe_match, lat_names)
fe_draws <- t(vapply(post, function(d) as.numeric(d$latent[fe_idx, 1]), numeric(length(fe_idx))))
colnames(fe_draws) <- fe_names
field_rows  <- grep("^field(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$",   lat_names)
static_rows <- grep("^static(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$",  lat_names)
ye_rows     <- grep("^year_id(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$", lat_names)
stopifnot(length(field_rows) == n_sp * n_years_all, length(static_rows) == n_sp,
          length(ye_rows) == n_years_all)
static_draws <- vapply(post, function(d) as.numeric(d$latent[static_rows, 1]), numeric(n_sp))
ye_draws     <- t(vapply(post, function(d) as.numeric(d$latent[ye_rows, 1]), numeric(n_years_all)))
A_all <- inla.spde.make.A(mesh, loc = as.matrix(grid_xy))

rate_draws_for <- function(X, yr_idx) {
  blk <- field_rows[((yr_idx - 1) * n_sp + 1):(yr_idx * n_sp)]
  Fm  <- vapply(post, function(d) as.numeric(d$latent[blk, 1]), numeric(n_sp))
  eta <- X %*% t(fe_draws) + as.matrix(A_all %*% Fm) + as.matrix(A_all %*% static_draws) +
    matrix(ye_draws[, yr_idx], nrow = nrow(X), ncol = n_draws, byrow = TRUE)
  plogis(eta)
}
summ <- function(R) {
  q <- t(apply(R, 1, quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE))
  data.frame(mean = rowMeans(R, na.rm = TRUE), median = q[, 2],
             lower95 = q[, 1], upper95 = q[, 3], sd = apply(R, 1, sd, na.rm = TRUE))
}
predict_year <- function(yr) {
  cat("Predicting", yr, "\n")
  pd <- extract_covariates_year(yr, grid_cells); pd$Intercept <- 1
  X <- as.matrix(pd[, c("Intercept", selected_covs)])
  good <- complete.cases(X)
  R <- rate_draws_for(X, year_index_all[as.character(yr)])
  R[!good, ] <- NA_real_
  list(px = cbind(cell = pd$cell, year = yr, summ(R)), nat = colMeans(R, na.rm = TRUE))
}
res <- lapply(years_all, predict_year)
px  <- bind_rows(lapply(res, `[[`, "px"))
nat <- do.call(rbind, lapply(res, `[[`, "nat"))
rm(res); invisible(gc(verbose = FALSE))
px$type <- ifelse(px$year > max(historical_years), "forecast", "estimate")
nat_tbl <- data.frame(year = years_all,
                      type = ifelse(years_all > max(historical_years), "forecast", "estimate"),
                      mean_prob = rowMeans(nat), lower95_prob = apply(nat, 1, quantile, 0.025),
                      upper95_prob = apply(nat, 1, quantile, 0.975))
print(nat_tbl)

stat_stack <- function(stat_col, sfx) rast(lapply(years_all, function(yr) {
  v <- px[[stat_col]][px$year == yr]; stopifnot(length(v) == n_grid_cells)
  vec_to_rast(v, name = sprintf("%s_rate_%s_%d", prefix, sfx, yr))
}))
pf_rasters <- list(mean = stat_stack("mean", "mean"), median = stat_stack("median", "median"),
                   lower95 = stat_stack("lower95", "lower95"), upper95 = stat_stack("upper95", "upper95"),
                   sd = stat_stack("sd", "sd"))
theta_main <- fit_M1$mode$theta

## VALIDATION (backtest + random split; theta fixed at main fit) 
## Backtest = last 5 observed years (PfPR observed to 2020 -> 2016-2020).
cv_out <- NULL; calib <- NULL
if (RUN_CV) {
  if (!exists(".cv_pfpr")) .cv_pfpr <- new.env(parent = emptyenv())
  bt_years <- tail(historical_years, 5)
  folds <- list()
  folds[[sprintf("backtest_%d_%d", min(bt_years), max(bt_years))]] <- list(
    train = dat_fit %>% filter(year < min(bt_years)),
    test  = dat_fit %>% filter(year %in% bt_years))
  set.seed(1)
  rs_idx <- sample.int(nrow(dat_fit), size = floor(0.80 * nrow(dat_fit)))
  folds$random_split <- list(train = dat_fit[rs_idx, ], test = dat_fit[-rs_idx, ])
  cv_out <- cv_run(folds, .cv_pfpr, frac_default = 0.10,
                   frac_override = c(kfold_3 = 0.05, random_split = 0.05),
                   test_max = 2000, seed_thin = 1, seed_refit = 1,
                   covs = selected_covs, mesh = mesh, spde = spde, n_sp = n_sp,
                   n_years_all = n_years_all, year_index_all = year_index_all,
                   theta_init = theta_main, ctrl = "fixed", free_fallback = FALSE,
                   prec_col = "precision", truth_col = "median_rate")
  rm(folds, rs_idx)
  
  ## adjusted calibration (observation noise included)
  prec <- dat_fit[, c("cell", "year", "precision")]
  tau  <- exp(theta_main[1])
  calib <- bind_rows(lapply(names(cv_out$results), function(k) {
    r <- cv_out$results[[k]]; if (is.null(r$rows)) return(NULL)
    d  <- left_join(r$rows, prec, by = c("cell", "year"))
    ok <- is.finite(d$obs) & d$obs > 0 & d$obs < 1 & is.finite(d$precision)
    mu <- qlogis(d$pred); s_lat <- (qlogis(d$hi) - qlogis(d$lo)) / (2 * qnorm(0.975))
    s  <- sqrt(s_lat^2 + 1 / (tau * d$precision)); yy <- qlogis(d$obs)
    cov <- function(l) mean((abs(yy - mu) <= qnorm(0.5 + l / 2) * s)[ok])
    pit <- pnorm(yy, mu, s)[ok]
    data.frame(key = k, n = sum(ok), cov50 = cov(0.5), cov80 = cov(0.8), cov95 = cov(0.95),
               pit_var = var(pit), pit_ks = unname(suppressWarnings(ks.test(pit, "punif"))$statistic))
  }))
  print(calib); rm(prec)
}

##  keep in memory
FC$PfPR <- list(
  outcome = "PfPR", forecast_model = "M1: static SPDE + RW2 year + SPDE x AR1 (logit, known precision)",
  years_observed = historical_years, years_forecast = setdiff(years_all, historical_years),
  selected_covs = selected_covs, vif = vif_out, inla_vs_ridge = inla_vs_ridge,
  comparison = comp, stacking_weights = stack_w,
  fixed = fit_M1$summary.fixed, hyperpar = fit_M1$summary.hyperpar, theta = theta_main,
  mesh_nodes = mesh$n, national = nat_tbl, pixel = px,
  covariate_fallbacks = if (length(pf_fallback_log)) bind_rows(pf_fallback_log) else NULL,
  cv = cv_out, calibration = calib,
  mean = pf_rasters$mean, median = pf_rasters$median, lower95 = pf_rasters$lower95,
  upper95 = pf_rasters$upper95, sd = pf_rasters$sd)
rm(fit_M1, post, stk, A_field, A_static, A_all, fe_draws, static_draws, ye_draws,
   hist_all, hist_cov, p_val, p_te, pf_rasters, pf_static, pf_med, pf_lo, pf_hi)
invisible(gc(verbose = FALSE))
cat("\n[F2] PfPR done -> FC$PfPR\n")


#  PvPR: panel + VIF selection + M1 (static SPDE + RW2 + SPDE x AR1) +
#      prediction 2000-2030 + 9-model comparison (M0-M8) + validation
#  Same steps as the PvPR pipeline (chunks 46-56). Changed only: outcome from

inla.setOption(blas.num.threads = 1L); inla.setOption(num.threads = "1:1")
rmse_fun <- function(p, y) sqrt(mean((p - y)^2, na.rm = TRUE))
mae_fun  <- function(p, y) mean(abs(p - y), na.rm = TRUE)

## TEMPLATE + OUTCOME + COVARIATE CATALOGUE 
template     <- template_5km
n_grid_cells <- ncell(template); grid_cells <- seq_len(n_grid_cells)
grid_xy      <- xyFromCell(template, grid_cells); colnames(grid_xy) <- c("x", "y")
prefix <- "PvPR"
pv_obs <- map_outcome("PvPR", "mean")
years_observed <- pv_obs$years
load_pvpr_year <- function(yr) pv_obs$r[[match(yr, years_observed)]]
cat("Observed PvPR:", min(years_observed), "-", max(years_observed), "\n")

cov_catalogue <- COV_CAT
cov_names     <- names(cov_catalogue)
probe_year <- years_observed[ceiling(length(years_observed) / 2)]
exist_tbl <- data.frame(covariate = cov_names,
                        static = vapply(cov_names, function(n) cov_catalogue[[n]]$static, logical(1)),
                        found  = vapply(cov_names, function(n) if (cov_catalogue[[n]]$static) cov_has(n) else cov_has(n, probe_year), logical(1)),
                        stringsAsFactors = FALSE)
print(exist_tbl, row.names = FALSE)
cov_usable <- cov_names[vapply(cov_names, function(n)
  if (cov_catalogue[[n]]$static) cov_has(n) else all(years_observed %in% cov_years(n)), logical(1))]
cat("\nUsable covariates (", length(cov_usable), " of ", length(cov_names), "): ",
    paste(cov_usable, collapse = ", "), "\n", sep = "")
stopifnot(length(years_observed) >= 10, all(diff(years_observed) == 1))

## OUTCOME PANEL 
pvpr_stack <- rast(lapply(years_observed, function(yr) { r <- load_pvpr_year(yr); names(r) <- sprintf("y%d", yr); r }))
vals_mat <- values(pvpr_stack, mat = TRUE)
valid_cells <- which(rowSums(is.na(vals_mat)) == 0L)
cat("Cells with full record:", length(valid_cells), "\n")
if (length(valid_cells) < 1000) stop("Fewer than 1000 cells have a full PvPR record; check inputs.")
eps <- 1e-4
panel_list <- vector("list", length(years_observed))
for (i in seq_along(years_observed)) {
  yr <- years_observed[i]; prob <- vals_mat[valid_cells, i]
  keep <- !is.na(prob) & prob > eps & prob < 1 - eps
  panel_list[[i]] <- data.frame(cell = valid_cells[keep], x = grid_xy[valid_cells[keep], 1],
                                y = grid_xy[valid_cells[keep], 2], year = yr, prob = prob[keep],
                                logit_rate = qlogis(prob[keep]), stringsAsFactors = FALSE)
}
panel <- bind_rows(panel_list); rm(panel_list, vals_mat, pvpr_stack)
panel <- panel %>% group_by(cell) %>% arrange(year, .by_group = TRUE) %>%
  mutate(lag_logit = dplyr::lag(logit_rate), lag_prob = dplyr::lag(prob)) %>%
  ungroup() %>% as.data.frame()
cat("Panel rows:", nrow(panel), "| Cells:", n_distinct(panel$cell), "\n")

cell_idx_in_valid <- match(panel$cell, valid_cells)
year_idx_in_hist  <- match(panel$year, years_observed)
for (nm in cov_usable) {
  if (cov_catalogue[[nm]]$static) {
    panel[[nm]] <- cov_vector(nm)[valid_cells][cell_idx_in_valid]
  } else {
    flat <- unlist(lapply(years_observed, function(yr) cov_vector(nm, yr)[valid_cells]), use.names = FALSE)
    panel[[nm]] <- flat[(year_idx_in_hist - 1L) * length(valid_cells) + cell_idx_in_valid]
  }
}
rm(flat); invisible(gc(verbose = FALSE))
if (length(cov_usable)) {
  na_cnt <- vapply(cov_usable, function(n) sum(is.na(panel[[n]])), integer(1))
  cat("\nNA count per covariate:\n"); print(sort(na_cnt, decreasing = TRUE))
}

## VIF + CORRELATION SELECTION 
na_frac  <- vapply(cov_usable, function(n) mean(is.na(panel[[n]])), numeric(1))
var_ok   <- vapply(cov_usable, function(n) { v <- panel[[n]]; v <- v[!is.na(v)]; length(v) > 1000 && sd(v) > 0 }, logical(1))
keep_pre <- cov_usable[na_frac < 0.5 & var_ok]
drop_pre <- setdiff(cov_usable, keep_pre)
cat("Dropped before VIF:", if (length(drop_pre)) paste(drop_pre, collapse = ", ") else "(none)", "\n")
if (length(keep_pre) < 3) stop("Fewer than 3 usable covariates remain; fix upstream data.")
complete_rows <- complete.cases(panel[, keep_pre, drop = FALSE])
year_counts   <- tapply(complete_rows, panel$year, sum)
vif_year      <- as.integer(names(year_counts)[which.max(year_counts)])
vif_data <- panel[panel$year == vif_year & complete_rows, keep_pre, drop = FALSE]
if (nrow(vif_data) > 10000) { set.seed(20261020); vif_data <- vif_data[sample.int(nrow(vif_data), 10000), ] }
vif_data$.dummy <- seq_len(nrow(vif_data))
vif_vals <- car::vif(lm(.dummy ~ ., data = vif_data)); vif_data$.dummy <- NULL
print(round(vif_vals, 2))
dropped_by_vif <- character(0)
repeat {
  over <- names(vif_vals)[vif_vals > 10]
  if (!length(over)) break
  drop <- over[which.max(vif_vals[over])]; dropped_by_vif <- c(dropped_by_vif, drop)
  cat("  Dropping", drop, "(VIF =", round(vif_vals[drop], 2), ")\n")
  vif_data <- vif_data[, setdiff(names(vif_data), drop), drop = FALSE]
  vif_data$.dummy <- seq_len(nrow(vif_data))
  vif_vals <- car::vif(lm(.dummy ~ ., data = vif_data)); vif_data$.dummy <- NULL
}
selected <- names(vif_vals)
cm <- cor(vif_data[, selected, drop = FALSE], use = "pairwise.complete.obs")
hp <- which(abs(cm) > 0.8 & abs(cm) < 1, arr.ind = TRUE)
dropped_by_corr <- character(0)
if (nrow(hp)) for (i in seq_len(nrow(hp))) {
  r1 <- rownames(cm)[hp[i, 1]]; r2 <- colnames(cm)[hp[i, 2]]
  if (r1 < r2 && r1 %in% selected && r2 %in% selected)
    dropped_by_corr <- union(dropped_by_corr, if (vif_vals[r1] >= vif_vals[r2]) r1 else r2)
}
selected_covs <- setdiff(selected, dropped_by_corr)
cat("\nFINAL SELECTED (", length(selected_covs), "): ", paste(selected_covs, collapse = ", "), "\n", sep = "")
vif_out <- list(vif_values = vif_vals, cor_matrix = cm, dropped_pre = drop_pre,
                dropped_by_vif = dropped_by_vif, dropped_for_corr = dropped_by_corr,
                selected_covs = selected_covs, vif_reference_year = vif_year,
                vif_input_rows = nrow(vif_data))

## M1 FIT 
keep_cols <- c("cell", "x", "y", "year", "logit_rate", "lag_logit", "lag_prob", selected_covs)
dat_fit <- panel[, keep_cols]
dat_fit <- dat_fit[complete.cases(dat_fit[, c("logit_rate", selected_covs)]), ]
cat("Rows kept:", nrow(dat_fit), "| Cells:", length(unique(dat_fit$cell)), "\n")
if (nrow(dat_fit) < 10000) stop("Too few complete rows to fit. Check covariate masks vs PvPR mask.")
years_all      <- 2000:2030
n_years_all    <- length(years_all)
year_index_all <- setNames(seq_along(years_all), years_all)
dat_fit$year_id <- unname(year_index_all[as.character(dat_fit$year)])
dat_fit$Y <- dat_fit$logit_rate; dat_fit$Intercept <- 1
stopifnot(!anyNA(dat_fit$year_id))
set.seed(20261020)
mesh <- fmesher::fm_mesh_2d_inla(loc = as.matrix(dat_fit[, c("x", "y")] |> dplyr::distinct()),
                                 max.edge = c(50000, 200000), cutoff = 25000, offset = c(15000, 60000))
spde <- inla.spde2.pcmatern(mesh = mesh, alpha = 2, prior.range = c(50000, 0.5), prior.sigma = c(1, 0.5))
n_sp <- spde$n.spde
cat("Mesh nodes:", mesh$n, "| SPDE nodes:", n_sp, "\n")
field_index  <- inla.spde.make.index("field",  n.spde = n_sp, n.group = n_years_all)
static_index <- inla.spde.make.index("static", n.spde = n_sp)
A_field  <- inla.spde.make.A(mesh, loc = as.matrix(dat_fit[, c("x", "y")]),
                             group = dat_fit$year_id, n.group = n_years_all)
A_static <- inla.spde.make.A(mesh, loc = as.matrix(dat_fit[, c("x", "y")]))
stk <- inla.stack(data = list(Y = dat_fit$Y), A = list(A_field, A_static, 1),
                  effects = list(field_index, static_index,
                                 dat_fit[, c("Intercept", selected_covs, "year_id"), drop = FALSE]), tag = "fit")
form_M1 <- as.formula(paste(
  "Y ~ -1 + Intercept +", paste(selected_covs, collapse = " + "),
  "+ f(static, model = spde)",
  "+ f(year_id, model = 'rw2', values = 1:", n_years_all,
  ", constr = TRUE, scale.model = TRUE,",
  "  hyper = list(prec = list(prior = 'pc.prec', param = c(1, 0.01))))",
  "+ f(field, model = spde, group = field.group, ngroup =", n_years_all, ",",
  "  control.group = list(model = 'ar1'))"))
cat("\nFitting INLA M1 (this can take 10-60 min)...\n"); t0 <- Sys.time()
fit_M1 <- inla(form_M1, family = "gaussian", data = inla.stack.data(stk),
               control.predictor = list(A = inla.stack.A(stk), compute = FALSE),
               control.compute   = list(dic = TRUE, waic = TRUE, config = TRUE, save.memory = TRUE),
               control.inla      = list(strategy = "gaussian", int.strategy = "eb"),
               verbose = TRUE, num.threads = "1:1", safe = FALSE)
cat("INLA wall time:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
if (fit_M1$mode$mode.status != 0) warning("mode.status = ", fit_M1$mode$mode.status)
cat("DIC:", round(fit_M1$dic$dic, 2), "| WAIC:", round(fit_M1$waic$waic, 2), "\n")
print(round(fit_M1$summary.fixed[, c("mean", "0.025quant", "0.975quant")], 4))
print(round(fit_M1$summary.hyperpar[, c("mean", "0.025quant", "0.975quant")], 4))

## POSTERIOR DRAWS + PREDICTION 2000-2030 
avail_years <- lapply(setNames(selected_covs, selected_covs), function(nm) {
  if (cov_catalogue[[nm]]$static) return(NA_integer_)
  intersect(years_all, cov_years(nm))
})
for (nm in selected_covs) {
  a <- avail_years[[nm]]
  cat(sprintf("  %-9s %s\n", nm, if (cov_catalogue[[nm]]$static) "static" else if (!length(a)) "NONE"
              else sprintf("%d-%d (%d yrs)", min(a), max(a), length(a))))
}
no_cov <- selected_covs[vapply(selected_covs, function(nm)
  !cov_catalogue[[nm]]$static && !length(avail_years[[nm]]), logical(1))]
if (length(no_cov)) stop("No layers at all for: ", paste(no_cov, collapse = ", "))
.cache <- new.env(parent = emptyenv()); .raw_cache <- new.env(parent = emptyenv())
fallback_log <- list(); n_fallback_yr <- 5L
.get_raw <- function(nm, y) { k <- paste0(nm, "_", y)
if (is.null(.raw_cache[[k]])) .raw_cache[[k]] <- cov_vector(nm, y); .raw_cache[[k]] }
get_cov_vector <- function(nm, yr) {
  spec <- cov_catalogue[[nm]]
  key  <- if (spec$static) nm else paste0(nm, "_", yr)
  if (!is.null(.cache[[key]])) return(.cache[[key]])
  if (spec$static) {
    v <- if (!cov_has(nm)) rep(NA_real_, n_grid_cells) else cov_vector(nm)
  } else if (yr %in% avail_years[[nm]]) {
    v <- cov_vector(nm, yr)
  } else {
    prev <- avail_years[[nm]][avail_years[[nm]] < yr]
    if (!length(prev)) prev <- avail_years[[nm]][1]
    use <- tail(prev, n_fallback_yr)
    M   <- vapply(use, function(y) .get_raw(nm, y), numeric(n_grid_cells))
    v   <- rowMeans(M, na.rm = TRUE); v[is.nan(v)] <- NA_real_
    fallback_log[[length(fallback_log) + 1]] <<- data.frame(covariate = nm, year = yr,
                                                            used = paste(range(use), collapse = "-"))
  }
  if (spec$static || yr %in% avail_years[[nm]]) .cache[[key]] <- v
  v
}
extract_covariates_year <- function(yr) {
  X <- vapply(selected_covs, function(nm) get_cov_vector(nm, yr), numeric(n_grid_cells))
  X <- cbind(1, X); colnames(X) <- c("Intercept", selected_covs); X
}
summary_rows <- function(R) {
  q <- t(apply(R, 1, quantile, probs = c(0.025, 0.5, 0.975)))
  data.frame(mean = rowMeans(R), median = q[, 2], lower95 = q[, 1], upper95 = q[, 3], sd = apply(R, 1, sd))
}
n_draws <- 500; post_seed <- 456; set.seed(post_seed)
sel <- c(list(Intercept = 1), setNames(as.list(rep(1, length(selected_covs))), selected_covs),
         list(static = 1:n_sp, year_id = 1:n_years_all, field = 1:(n_sp * n_years_all)))
cat("\nSampling", n_draws, "posterior draws...\n")
post <- inla.posterior.sample(n_draws, fit_M1, selection = sel)
lat     <- rownames(post[[1]]$latent)
lat_mat <- vapply(post, function(d) as.numeric(d$latent[, 1]), numeric(length(lat)))
rm(post); invisible(gc(verbose = FALSE))
fe_nm <- c("Intercept", selected_covs)
fe_i  <- vapply(fe_nm, function(b) {
  hit <- grep(paste0("^", b, "($|:[0-9]+$|\\.[0-9]+$|\\[[0-9]+\\]$)"), lat)
  if (!length(hit)) stop("Fixed effect not found in latent field: ", b); hit[1] }, integer(1))
st_r <- grep("^static(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$", lat)
ye_r <- grep("^year_id(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$", lat)
fl_r <- grep("^field(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$",  lat)
stopifnot(length(st_r) == n_sp, length(ye_r) == n_years_all, length(fl_r) == n_sp * n_years_all)
fe_d <- t(lat_mat[fe_i, , drop = FALSE]); st_d <- lat_mat[st_r, , drop = FALSE]
ye_d <- t(lat_mat[ye_r, , drop = FALSE]); fl_d <- lat_mat[fl_r, , drop = FALSE]
rm(lat_mat); invisible(gc(verbose = FALSE))
A_all <- inla.spde.make.A(mesh, loc = as.matrix(grid_xy))
static_part_all <- as.matrix(A_all %*% st_d)
rate_draws_for_year <- function(X, ok, yr_idx) {
  blk <- ((yr_idx - 1) * n_sp + 1):(yr_idx * n_sp)
  eta <- X[ok, , drop = FALSE] %*% t(fe_d) +
    as.matrix(A_all[ok, , drop = FALSE] %*% fl_d[blk, , drop = FALSE]) +
    static_part_all[ok, , drop = FALSE] +
    matrix(ye_d[, yr_idx], sum(ok), n_draws, byrow = TRUE)
  plogis(eta)
}
px <- list(); nat <- list()
pv_layers <- list(mean = list(), median = list(), lower95 = list(), upper95 = list(), sd = list())
for (yr in years_all) {
  cat("Predicting", yr, "... ")
  X <- extract_covariates_year(yr); ok <- complete.cases(X)
  cat(sum(ok), "of", n_grid_cells, "cells complete\n")
  if (!any(ok)) { warning("No complete cells for ", yr, "; skipped."); next }
  R  <- rate_draws_for_year(X, ok, year_index_all[as.character(yr)])
  sm <- summary_rows(R)
  full <- data.frame(cell = grid_cells, year = yr, mean = NA_real_, median = NA_real_,
                     lower95 = NA_real_, upper95 = NA_real_, sd = NA_real_,
                     forecast = yr > max(years_observed))
  full[ok, c("mean", "median", "lower95", "upper95", "sd")] <- sm
  px[[as.character(yr)]] <- full
  d <- colMeans(R)
  nat[[as.character(yr)]] <- data.frame(year = yr, mean = mean(d),
                                        lower95 = unname(quantile(d, 0.025)), upper95 = unname(quantile(d, 0.975)),
                                        forecast = yr > max(years_observed))
  for (s in names(pv_layers))
    pv_layers[[s]][[as.character(yr)]] <- vec_to_rast(full[[s]], name = sprintf("PvPR_%s_%d", s, yr))
  rm(R, sm, full, X, d); invisible(gc(verbose = FALSE))
}
px_all  <- bind_rows(px); nat_all <- bind_rows(nat)
fb_all  <- if (length(fallback_log)) bind_rows(fallback_log) else
  data.frame(covariate = character(), year = integer(), used = character())
cat("Covariate fallbacks used:", nrow(fb_all), "(covariate x year)\n")
print(nat_all, row.names = FALSE)

## NINE-MODEL COMPARISON (M0-M8) 
feats <- c(selected_covs, "year", "x", "y")
years_tr   <- sort(unique(dat_fit$year))
val_year   <- tail(years_tr, 2)[1]
test_year  <- tail(years_tr, 1)
test_all   <- dat_fit[dat_fit$year == test_year, ]
train_all  <- dat_fit[dat_fit$year <= val_year, ]
train_core <- dat_fit[dat_fit$year <  val_year, ]
set.seed(20260101)
test_sub <- test_all[sample.int(nrow(test_all), min(1000, nrow(test_all))), ]
val_sub  <- train_all[train_all$year == val_year, ]
if (nrow(val_sub) > 20000) val_sub <- val_sub[sample.int(nrow(val_sub), 20000), ]
truth_logit <- test_sub$logit_rate
store <- list()

last_vals <- dat_fit[dat_fit$year == val_year, c("cell", "logit_rate")]
m0 <- last_vals$logit_rate[match(test_sub$cell, last_vals$cell)]
if (anyNA(m0)) m0[is.na(m0)] <- mean(last_vals$logit_rate, na.rm = TRUE)
store$M0 <- list(pred = m0, truth = truth_logit, rmse = rmse_fun(m0, truth_logit), mae = mae_fun(m0, truth_logit))

predict_M1_logit <- function(df, n_draws = 200, seed = 777) {
  set.seed(seed)
  sel <- c(list(Intercept = 1), setNames(as.list(rep(1, length(selected_covs))), selected_covs),
           list(static = 1:n_sp, year_id = 1:n_years_all, field = 1:(n_sp * n_years_all)))
  post  <- inla.posterior.sample(n_draws, fit_M1, selection = sel)
  lat   <- rownames(post[[1]]$latent)
  lat_m <- vapply(post, function(d) as.numeric(d$latent[, 1]), numeric(length(lat)))
  fe_i  <- vapply(c("Intercept", selected_covs), function(b)
    grep(paste0("^", b, "($|:[0-9]+$|\\.[0-9]+$|\\[[0-9]+\\]$)"), lat)[1], integer(1))
  st_r <- grep("^static(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$",  lat)
  ye_r <- grep("^year_id(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$", lat)
  fl_r <- grep("^field(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$",   lat)
  fe_d <- t(lat_m[fe_i, , drop = FALSE]); st_d <- lat_m[st_r, , drop = FALSE]
  ye_d <- t(lat_m[ye_r, , drop = FALSE]); fl_d <- lat_m[fl_r, , drop = FALSE]
  A <- inla.spde.make.A(mesh, loc = as.matrix(df[, c("x", "y")]))
  yr_idx <- unname(year_index_all[as.character(df$year)]); stopifnot(!anyNA(yr_idx))
  X <- as.matrix(df[, c("Intercept", selected_covs)])
  eta <- X %*% t(fe_d) + as.matrix(A %*% st_d)
  for (u in unique(yr_idx)) {
    r <- which(yr_idx == u); blk <- ((u - 1) * n_sp + 1):(u * n_sp)
    eta[r, ] <- eta[r, , drop = FALSE] + as.matrix(A[r, , drop = FALSE] %*% fl_d[blk, , drop = FALSE]) +
      matrix(ye_d[, u], length(r), n_draws, byrow = TRUE)
  }
  rowMeans(eta)
}
test_m1 <- test_sub; test_m1$Intercept <- 1
m1_pred <- predict_M1_logit(test_m1, n_draws = 200)
store$M1 <- list(pred = m1_pred, truth = truth_logit, rmse = rmse_fun(m1_pred, truth_logit), mae = mae_fun(m1_pred, truth_logit))

X_train <- as.matrix(train_core[, feats]); y_train <- train_core$logit_rate
X_val   <- as.matrix(train_all[train_all$year == val_year, feats])
y_val   <- train_all$logit_rate[train_all$year == val_year]
X_test  <- as.matrix(test_sub[, feats])

dtrain <- lgb.Dataset(X_train, label = y_train)
dvalid <- lgb.Dataset(X_val, label = y_val, reference = dtrain)
params <- list(objective = "regression", metric = "rmse", learning_rate = 0.05, num_leaves = 63,
               min_data_in_leaf = 100, feature_fraction = 0.8, bagging_fraction = 0.8,
               bagging_freq = 5, verbose = -1)
m2 <- lgb.train(params, dtrain, nrounds = 800, valids = list(valid = dvalid), early_stopping_rounds = 40)
m2_pred <- predict(m2, X_test)
store$M2 <- list(pred = m2_pred, truth = truth_logit, rmse = rmse_fun(m2_pred, truth_logit),
                 mae = mae_fun(m2_pred, truth_logit), best_iter = m2$best_iter)
set.seed(20260101)
m3 <- ranger(x = X_train, y = y_train, num.trees = 500, mtry = max(1, floor(length(feats) / 3)),
             min.node.size = 20, sample.fraction = 0.7, respect.unordered.factors = TRUE,
             verbose = FALSE, seed = 20260101)
m3_pred <- predict(m3, X_test)$predictions
store$M3 <- list(pred = m3_pred, truth = truth_logit, rmse = rmse_fun(m3_pred, truth_logit), mae = mae_fun(m3_pred, truth_logit))
set.seed(20260101)
m4_cv <- cv.glmnet(X_train, y_train, alpha = 0, lambda = exp(seq(log(1e-3), log(1e2), length.out = 40)),
                   nfolds = 5, standardize = TRUE)
m4_pred <- predict(m4_cv, X_test, s = "lambda.min")[, 1]
store$M4 <- list(pred = m4_pred, truth = truth_logit, rmse = rmse_fun(m4_pred, truth_logit),
                 mae = mae_fun(m4_pred, truth_logit), lambda = m4_cv$lambda.min)
set.seed(20260101)
m5_cv <- cv.glmnet(X_train, y_train, alpha = 1, lambda = exp(seq(log(1e-3), log(1e2), length.out = 40)),
                   nfolds = 5, standardize = TRUE)
m5_pred <- predict(m5_cv, X_test, s = "lambda.min")[, 1]
store$M5 <- list(pred = m5_pred, truth = truth_logit, rmse = rmse_fun(m5_pred, truth_logit),
                 mae = mae_fun(m5_pred, truth_logit), lambda = m5_cv$lambda.min)

gam_covs <- selected_covs[vapply(selected_covs, function(nm) {
  v <- train_core[[nm]]; v <- v[!is.na(v)]; length(unique(v)) >= 8 }, logical(1))]
dropped_m6 <- setdiff(selected_covs, gam_covs)
gam_formula <- as.formula(paste("logit_rate ~", paste(sprintf("s(%s, k = 6)", gam_covs), collapse = " + "),
                                "+ te(x, y, k = c(5, 5))"))
t0 <- Sys.time()
m6 <- gam(gam_formula, data = train_core, method = "REML", family = gaussian())
fit_min <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2)
m6_pred <- predict(m6, newdata = test_sub, type = "response")
store$M6 <- list(pred = m6_pred, truth = truth_logit, rmse = rmse_fun(m6_pred, truth_logit),
                 mae = mae_fun(m6_pred, truth_logit), dropped_covs = dropped_m6,
                 dev_expl = summary(m6)$dev.expl, fit_min = fit_min)

cells_train <- unique(train_core$cell)
xy_train    <- as.matrix(unique(train_core[, c("cell", "x", "y")])[, -1])
nb <- knn2nb(knearneigh(xy_train, k = 5)); lw <- nb2listw(nb, style = "W", zero.policy = TRUE)
ybar <- tapply(train_core$logit_rate, train_core$cell, mean)
Xbar <- aggregate(train_core[, selected_covs], by = list(cell = train_core$cell), FUN = mean)
stopifnot(all(Xbar$cell == as.integer(names(ybar))))
Wy <- lag.listw(lw, ybar, zero.policy = TRUE)
m7 <- lm(logit_rate ~ ., data = cbind(logit_rate = as.numeric(ybar), Xbar[, selected_covs, drop = FALSE],
                                      lag_y = as.numeric(Wy)))
nn_idx <- knearneigh(as.matrix(test_sub[, c("x", "y")]), k = 5, longlat = FALSE)
lag_y_test <- ybar[match(as.character(cells_train[nn_idx$nn[, 1]]), names(ybar))]
m7_pred <- predict(m7, newdata = cbind(test_sub[, selected_covs, drop = FALSE], lag_y = as.numeric(lag_y_test)))
store$M7 <- list(pred = m7_pred, truth = truth_logit, rmse = rmse_fun(m7_pred, truth_logit), mae = mae_fun(m7_pred, truth_logit))

nnls_weights <- function(A, b) {
  quadprog::solve.QP(t(A) %*% A + diag(1e-8, ncol(A)), t(A) %*% b, diag(ncol(A)), rep(0, ncol(A)), meq = 0)$solution
}
val_m1 <- val_sub; val_m1$Intercept <- 1
preds_val <- list(
  M1 = predict_M1_logit(val_m1, n_draws = 100),
  M2 = predict(m2, as.matrix(val_sub[, feats])),
  M3 = predict(m3, as.matrix(val_sub[, feats]))$predictions,
  M4 = predict(m4_cv, as.matrix(val_sub[, feats]), s = "lambda.min")[, 1],
  M5 = predict(m5_cv, as.matrix(val_sub[, feats]), s = "lambda.min")[, 1],
  M6 = predict(m6, newdata = val_sub, type = "response"),
  M7 = { nn_v <- knearneigh(as.matrix(val_sub[, c("x", "y")]), k = 5, longlat = FALSE)
  lag_v <- ybar[match(as.character(cells_train[nn_v$nn[, 1]]), names(ybar))]
  predict(m7, newdata = cbind(val_sub[, selected_covs, drop = FALSE], lag_y = as.numeric(lag_v))) })
wt <- nnls_weights(do.call(cbind, preds_val), val_sub$logit_rate); wt <- wt / sum(wt)
m8_pred <- as.numeric(do.call(cbind, lapply(c("M1","M2","M3","M4","M5","M6","M7"), function(m) store[[m]]$pred)) %*% wt)
store$M8 <- list(pred = m8_pred, truth = truth_logit, rmse = rmse_fun(m8_pred, truth_logit),
                 mae = mae_fun(m8_pred, truth_logit), weights = setNames(wt, c("M1","M2","M3","M4","M5","M6","M7")))
summary_tbl <- data.frame(model = names(store), rmse = vapply(store, `[[`, numeric(1), "rmse"),
                          mae = vapply(store, `[[`, numeric(1), "mae"), row.names = NULL)
summary_tbl <- summary_tbl[order(summary_tbl$rmse), ]
cat("\n=== Model comparison (test year =", test_year, ") ===\n"); print(summary_tbl, row.names = FALSE)

## VALIDATION (backtest last 5 observed years + random split; theta fixed, free fallback) 
cv_out <- NULL
if (RUN_CV) {
  if (!exists(".cv_pvpr")) .cv_pvpr <- new.env(parent = emptyenv())
  bt_years <- tail(years_observed, 5)
  folds <- list()
  folds[[sprintf("backtest_%d_%d", min(bt_years), max(bt_years))]] <- list(
    train = dat_fit %>% filter(year < min(bt_years)), test = dat_fit %>% filter(year %in% bt_years))
  set.seed(1); rs_idx <- sample.int(nrow(dat_fit), size = floor(0.80 * nrow(dat_fit)))
  folds$random_split <- list(train = dat_fit[rs_idx, ], test = dat_fit[-rs_idx, ])
  cv_out <- cv_run(folds, .cv_pvpr, frac_default = 0.10, frac_override = c(random_split = 0.05),
                   test_max = 2000, seed_thin = 1, seed_refit = 1,
                   covs = selected_covs, mesh = mesh, spde = spde, n_sp = n_sp,
                   n_years_all = n_years_all, year_index_all = year_index_all,
                   theta_init = fit_M1$mode$theta, ctrl = "fixed", free_fallback = TRUE,
                   prec_col = NULL, truth_col = "prob")
  rm(folds, rs_idx)
}

FC$PvPR <- list(
  outcome = "PvPR", forecast_model = "M1: static SPDE + RW2 year + SPDE x AR1 (logit)",
  years_observed = years_observed, years_forecast = setdiff(years_all, years_observed),
  selected_covs = selected_covs, vif = vif_out, comparison = summary_tbl,
  stacking_weights = store$M8$weights, gam_dropped = dropped_m6,
  fixed = fit_M1$summary.fixed, hyperpar = fit_M1$summary.hyperpar, theta = fit_M1$mode$theta,
  mesh_nodes = mesh$n, national = nat_all, pixel = px_all, covariate_fallbacks = fb_all, cv = cv_out,
  mean = rast(unname(pv_layers$mean)), median = rast(unname(pv_layers$median)),
  lower95 = rast(unname(pv_layers$lower95)), upper95 = rast(unname(pv_layers$upper95)),
  sd = rast(unname(pv_layers$sd)))
rm(fit_M1, stk, A_field, A_static, A_all, fe_d, st_d, ye_d, fl_d, static_part_all, panel, px,
   pv_layers, m2, m3, m4_cv, m5_cv, m6, m7, .cache, .raw_cache, pv_obs)
invisible(gc(verbose = FALSE))
cat("\n[F3] PvPR done -> FC$PvPR\n")


#   ITNuse: panel + VIF selection + M1 fit + prediction 2000-2030 +
#      9-model comparison (M0-M8) + validation

inla.setOption(blas.num.threads = 1L); inla.setOption(num.threads = "1:1")
rmse_fun <- function(p, y) sqrt(mean((p - y)^2, na.rm = TRUE))
mae_fun  <- function(p, y) mean(abs(p - y), na.rm = TRUE)

##  OUTCOME PANEL + VIF SELECTION  
template     <- template_5km
n_grid_cells <- ncell(template); grid_cells <- seq_len(n_grid_cells)
grid_xy      <- xyFromCell(template, grid_cells); colnames(grid_xy) <- c("x", "y")
prefix <- "ITNuse"
itn_obs <- map_outcome("ITNuse", "mean", 2000:2019)
years_candidate <- itn_obs$years
load_itn_year <- function(yr) itn_obs$r[[match(yr, years_candidate)]]

cov_per_year <- data.frame(year = years_candidate, n_non_na = vapply(years_candidate, function(yr)
  as.numeric(global(!is.na(load_itn_year(yr)), "sum", na.rm = TRUE)[1, 1]), numeric(1)))
print(cov_per_year)
min_cells_year <- 100L
valid_years <- cov_per_year$year[cov_per_year$n_non_na >= min_cells_year]
if (length(valid_years) < 5) stop("Fewer than 5 usable ITNuse years (>", min_cells_year, " cells each).")
years_observed <- seq(min(valid_years), max(valid_years))
mid_missing <- setdiff(years_observed, valid_years)
if (length(mid_missing)) {
  warning("Dropping missing/empty interior years: ", paste(mid_missing, collapse = ", "))
  years_observed <- intersect(years_observed, valid_years)
}
cat("\nUsing observed years:", min(years_observed), "-", max(years_observed), "\n")

cov_catalogue <- COV_CAT
cov_names     <- names(cov_catalogue)
cov_usable <- cov_names[vapply(cov_names, function(n)
  if (cov_catalogue[[n]]$static) cov_has(n) else all(years_observed %in% cov_years(n)), logical(1))]
cat("Usable covariates:", length(cov_usable), "of", length(cov_names), "\n")

itn_stack <- rast(lapply(years_observed, function(yr) { r <- load_itn_year(yr); names(r) <- sprintf("y%d", yr); r }))
vals_mat  <- values(itn_stack, mat = TRUE); rm(itn_stack)
MIN_YEARS_FRAC <- 0.5
min_years_required <- max(2L, ceiling(MIN_YEARS_FRAC * length(years_observed)))
valid_cells <- which(rowSums(!is.na(vals_mat)) >= min_years_required)
cat("Cells with data in >=", min_years_required, "years:", length(valid_cells), "\n")
if (length(valid_cells) < 1000) stop("Fewer than 1000 cells pass filter. Lower MIN_YEARS_FRAC.")
eps <- 1e-4
panel_list <- list()
for (i in seq_along(years_observed)) {
  yr <- years_observed[i]; prob <- vals_mat[valid_cells, i]
  keep <- !is.na(prob) & prob > eps & prob < 1 - eps
  if (!any(keep)) next
  panel_list[[length(panel_list) + 1L]] <- data.frame(cell = valid_cells[keep],
                                                      x = grid_xy[valid_cells[keep], 1], y = grid_xy[valid_cells[keep], 2], year = yr,
                                                      prob = prob[keep], logit_rate = qlogis(prob[keep]), stringsAsFactors = FALSE)
}
panel <- bind_rows(panel_list); rm(panel_list, vals_mat)
panel <- panel %>% group_by(cell) %>% arrange(year, .by_group = TRUE) %>%
  mutate(lag_logit = dplyr::lag(logit_rate), lag_prob = dplyr::lag(prob)) %>% ungroup() %>% as.data.frame()
cat("Panel rows:", nrow(panel), "| Cells:", n_distinct(panel$cell), "\n")

cell_idx <- match(panel$cell, valid_cells); year_idx <- match(panel$year, years_observed)
for (nm in cov_usable) {
  if (cov_catalogue[[nm]]$static) {
    panel[[nm]] <- cov_vector(nm)[valid_cells][cell_idx]
  } else {
    flat <- unlist(lapply(years_observed, function(yr) cov_vector(nm, yr)[valid_cells]), use.names = FALSE)
    panel[[nm]] <- flat[(year_idx - 1L) * length(valid_cells) + cell_idx]
  }
}
rm(flat); invisible(gc(verbose = FALSE))

na_frac <- vapply(cov_usable, function(n) mean(is.na(panel[[n]])), numeric(1))
var_ok  <- vapply(cov_usable, function(n) { v <- panel[[n]]; v <- v[!is.na(v)]; length(v) > 1000 && sd(v) > 0 }, logical(1))
keep_pre <- cov_usable[na_frac < 0.5 & var_ok]
if (length(keep_pre) < 3) stop("Fewer than 3 usable covariates after NA/var filter.")
complete_rows <- complete.cases(panel[, keep_pre, drop = FALSE])
year_counts   <- tapply(complete_rows, panel$year, sum)
vif_year      <- as.integer(names(year_counts)[which.max(year_counts)])
vif_data <- panel[panel$year == vif_year & complete_rows, keep_pre, drop = FALSE]
if (nrow(vif_data) > 10000) { set.seed(20261020); vif_data <- vif_data[sample.int(nrow(vif_data), 10000), ] }
vif_data$.dummy <- seq_len(nrow(vif_data))
vif_vals <- car::vif(lm(.dummy ~ ., data = vif_data)); vif_data$.dummy <- NULL
dropped_by_vif <- character(0)
repeat {
  over <- names(vif_vals)[vif_vals > 10]
  if (!length(over)) break
  drop <- over[which.max(vif_vals[over])]; dropped_by_vif <- c(dropped_by_vif, drop)
  vif_data <- vif_data[, setdiff(names(vif_data), drop), drop = FALSE]
  vif_data$.dummy <- seq_len(nrow(vif_data))
  vif_vals <- car::vif(lm(.dummy ~ ., data = vif_data)); vif_data$.dummy <- NULL
}
selected <- names(vif_vals)
cm <- cor(vif_data[, selected, drop = FALSE], use = "pairwise.complete.obs")
hp <- which(abs(cm) > 0.8 & abs(cm) < 1, arr.ind = TRUE)
dropped_by_corr <- character(0)
if (nrow(hp)) for (i in seq_len(nrow(hp))) {
  r1 <- rownames(cm)[hp[i, 1]]; r2 <- colnames(cm)[hp[i, 2]]
  if (r1 < r2 && r1 %in% selected && r2 %in% selected)
    dropped_by_corr <- union(dropped_by_corr, if (vif_vals[r1] >= vif_vals[r2]) r1 else r2)
}
selected_covs <- setdiff(selected, dropped_by_corr)
cat("\nFINAL SELECTED (", length(selected_covs), "): ", paste(selected_covs, collapse = ", "), "\n", sep = "")
vif_out <- list(vif_values = vif_vals, cor_matrix = cm, dropped_pre = setdiff(cov_usable, keep_pre),
                dropped_by_vif = dropped_by_vif, dropped_for_corr = dropped_by_corr,
                selected_covs = selected_covs, vif_reference_year = vif_year, vif_input_rows = nrow(vif_data))

##  INLA SPDE FIT (M1) + PREDICTION 2000-2030 
keep_cols <- c("cell", "x", "y", "year", "logit_rate", "lag_logit", "lag_prob", selected_covs)
dat_fit <- panel[, keep_cols]
dat_fit <- dat_fit[complete.cases(dat_fit[, c("logit_rate", selected_covs)]), ]
cat("dat_fit rows:", nrow(dat_fit), "| cells:", length(unique(dat_fit$cell)), "\n")
years_all      <- 2000:2030
n_years_all    <- length(years_all)
year_index_all <- setNames(seq_along(years_all), years_all)
dat_fit$year_id <- unname(year_index_all[as.character(dat_fit$year)])
dat_fit$Y <- dat_fit$logit_rate; dat_fit$Intercept <- 1
set.seed(20261020)
mesh <- fmesher::fm_mesh_2d_inla(loc = as.matrix(dat_fit[, c("x", "y")] |> dplyr::distinct()),
                                 max.edge = c(50000, 200000), cutoff = 25000, offset = c(15000, 60000))
spde <- inla.spde2.pcmatern(mesh = mesh, alpha = 2, prior.range = c(50000, 0.5), prior.sigma = c(1, 0.5))
n_sp <- spde$n.spde
cat("Mesh nodes:", mesh$n, "| SPDE nodes:", n_sp, "\n")
field_index  <- inla.spde.make.index("field",  n.spde = n_sp, n.group = n_years_all)
static_index <- inla.spde.make.index("static", n.spde = n_sp)
A_field  <- inla.spde.make.A(mesh, loc = as.matrix(dat_fit[, c("x", "y")]), group = dat_fit$year_id, n.group = n_years_all)
A_static <- inla.spde.make.A(mesh, loc = as.matrix(dat_fit[, c("x", "y")]))
stk <- inla.stack(data = list(Y = dat_fit$Y), A = list(A_field, A_static, 1),
                  effects = list(field_index, static_index, dat_fit[, c("Intercept", selected_covs, "year_id"), drop = FALSE]),
                  tag = "fit")
form_M1 <- as.formula(paste(
  "Y ~ -1 + Intercept +", paste(selected_covs, collapse = " + "),
  "+ f(static, model=spde)",
  "+ f(year_id, model='rw2', values=1:", n_years_all,
  ", constr=TRUE, scale.model=TRUE,",
  "  hyper=list(prec=list(prior='pc.prec', param=c(1,0.01))))",
  "+ f(field, model=spde, group=field.group, ngroup=", n_years_all, ",",
  "  control.group=list(model='ar1'))"))
cat("\nFitting INLA M1 (10-60 min)...\n"); t0 <- Sys.time()
fit_M1 <- inla(form_M1, family = "gaussian", data = inla.stack.data(stk),
               control.predictor = list(A = inla.stack.A(stk), compute = FALSE),
               control.compute = list(dic = TRUE, waic = TRUE, config = TRUE, save.memory = TRUE),
               control.inla = list(strategy = "gaussian", int.strategy = "eb"),
               verbose = TRUE, num.threads = "1:1", safe = FALSE)
cat("INLA wall time:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
if (fit_M1$mode$mode.status != 0) warning("mode.status = ", fit_M1$mode$mode.status)

avail_years <- lapply(setNames(selected_covs, selected_covs), function(nm) {
  if (cov_catalogue[[nm]]$static) return(NA_integer_)
  intersect(years_all, cov_years(nm))
})
.cache <- new.env(parent = emptyenv()); .raw_cache <- new.env(parent = emptyenv())
fallback_log <- list(); n_fallback_yr <- 5L
.get_raw <- function(nm, y) { k <- paste0(nm, "_", y)
if (is.null(.raw_cache[[k]])) .raw_cache[[k]] <- cov_vector(nm, y); .raw_cache[[k]] }
get_cov_vector <- function(nm, yr) {
  spec <- cov_catalogue[[nm]]
  key  <- if (spec$static) nm else paste0(nm, "_", yr)
  if (!is.null(.cache[[key]])) return(.cache[[key]])
  if (spec$static) {
    v <- if (!cov_has(nm)) rep(NA_real_, n_grid_cells) else cov_vector(nm)
  } else if (yr %in% avail_years[[nm]]) {
    v <- cov_vector(nm, yr)
  } else {
    prev <- avail_years[[nm]][avail_years[[nm]] < yr]
    if (!length(prev)) prev <- avail_years[[nm]][1]
    use <- tail(prev, n_fallback_yr)
    M <- vapply(use, function(y) .get_raw(nm, y), numeric(n_grid_cells))
    v <- rowMeans(M, na.rm = TRUE); v[is.nan(v)] <- NA_real_
    fallback_log[[length(fallback_log) + 1]] <<- data.frame(covariate = nm, year = yr,
                                                            used = paste(range(use), collapse = "-"))
  }
  if (spec$static || yr %in% avail_years[[nm]]) .cache[[key]] <- v
  v
}
extract_covariates_year <- function(yr) {
  X <- vapply(selected_covs, function(nm) get_cov_vector(nm, yr), numeric(n_grid_cells))
  X <- cbind(1, X); colnames(X) <- c("Intercept", selected_covs); X
}
n_draws <- 500; post_seed <- 456; set.seed(post_seed)
sel <- c(list(Intercept = 1), setNames(as.list(rep(1, length(selected_covs))), selected_covs),
         list(static = 1:n_sp, year_id = 1:n_years_all, field = 1:(n_sp * n_years_all)))
post  <- inla.posterior.sample(n_draws, fit_M1, selection = sel)
lat   <- rownames(post[[1]]$latent)
lat_m <- vapply(post, function(d) as.numeric(d$latent[, 1]), numeric(length(lat)))
rm(post)
fe_i <- vapply(c("Intercept", selected_covs), function(b) {
  hit <- grep(paste0("^", b, "($|:[0-9]+$|\\.[0-9]+$|\\[[0-9]+\\]$)"), lat)
  if (!length(hit)) stop("FE not found: ", b); hit[1] }, integer(1))
st_r <- grep("^static(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$", lat)
ye_r <- grep("^year_id(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$", lat)
fl_r <- grep("^field(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$", lat)
fe_d <- t(lat_m[fe_i, , drop = FALSE]); st_d <- lat_m[st_r, , drop = FALSE]
ye_d <- t(lat_m[ye_r, , drop = FALSE]); fl_d <- lat_m[fl_r, , drop = FALSE]
rm(lat_m)
A_all <- inla.spde.make.A(mesh, loc = as.matrix(grid_xy))
static_part_all <- as.matrix(A_all %*% st_d)
rate_draws_for_year <- function(X, ok, yr_idx) {
  blk <- ((yr_idx - 1) * n_sp + 1):(yr_idx * n_sp)
  eta <- X[ok, , drop = FALSE] %*% t(fe_d) +
    as.matrix(A_all[ok, , drop = FALSE] %*% fl_d[blk, , drop = FALSE]) +
    static_part_all[ok, , drop = FALSE] + matrix(ye_d[, yr_idx], sum(ok), n_draws, byrow = TRUE)
  plogis(eta)
}
summary_rows <- function(R) {
  q <- t(apply(R, 1, quantile, probs = c(0.025, 0.5, 0.975)))
  data.frame(mean = rowMeans(R), median = q[, 2], lower95 = q[, 1], upper95 = q[, 3], sd = apply(R, 1, sd))
}
px <- list(); nat <- list()
itn_layers <- list(mean = list(), median = list(), lower95 = list(), upper95 = list(), sd = list())
for (yr in years_all) {
  X <- extract_covariates_year(yr); ok <- complete.cases(X)
  if (!any(ok)) { warning("No complete cells for ", yr); next }
  R  <- rate_draws_for_year(X, ok, year_index_all[as.character(yr)])
  sm <- summary_rows(R)
  full <- data.frame(cell = grid_cells, year = yr, mean = NA_real_, median = NA_real_,
                     lower95 = NA_real_, upper95 = NA_real_, sd = NA_real_, forecast = yr > max(years_observed))
  full[ok, c("mean", "median", "lower95", "upper95", "sd")] <- sm
  px[[as.character(yr)]] <- full
  d <- colMeans(R)
  nat[[as.character(yr)]] <- data.frame(year = yr, mean = mean(d), lower95 = unname(quantile(d, 0.025)),
                                        upper95 = unname(quantile(d, 0.975)), forecast = yr > max(years_observed))
  for (s in names(itn_layers))
    itn_layers[[s]][[as.character(yr)]] <- vec_to_rast(full[[s]], name = sprintf("ITNuse_%s_%d", s, yr))
  cat("Predicted", yr, "-", sum(ok), "cells\n")
  rm(R, sm, full, X, d); invisible(gc(verbose = FALSE))
}
px_all  <- bind_rows(px); nat_all <- bind_rows(nat)
fb_all  <- if (length(fallback_log)) bind_rows(fallback_log) else
  data.frame(covariate = character(), year = integer(), used = character())
print(nat_all, row.names = FALSE)

##   9-MODEL COMPARISON (M0-M8) 
feats    <- c(selected_covs, "year", "x", "y")
years_tr <- sort(unique(dat_fit$year))
val_year <- tail(years_tr, 2)[1]; test_year <- tail(years_tr, 1)
test_all   <- dat_fit[dat_fit$year == test_year, ]
train_all  <- dat_fit[dat_fit$year <= val_year, ]
train_core <- dat_fit[dat_fit$year <  val_year, ]
set.seed(20260101)
test_sub <- test_all[sample.int(nrow(test_all), min(1000, nrow(test_all))), ]
val_sub  <- train_all[train_all$year == val_year, ]
if (nrow(val_sub) > 20000) val_sub <- val_sub[sample.int(nrow(val_sub), 20000), ]
truth_logit <- test_sub$logit_rate
store <- list()

last_vals <- dat_fit[dat_fit$year == val_year, c("cell", "logit_rate")]
m0 <- last_vals$logit_rate[match(test_sub$cell, last_vals$cell)]
if (anyNA(m0)) m0[is.na(m0)] <- mean(last_vals$logit_rate, na.rm = TRUE)
store$M0 <- list(pred = m0, truth = truth_logit, rmse = rmse_fun(m0, truth_logit), mae = mae_fun(m0, truth_logit))

predict_M1_logit <- function(df, n_draws = 200, seed = 777) {
  set.seed(seed)
  sel <- c(list(Intercept = 1), setNames(as.list(rep(1, length(selected_covs))), selected_covs),
           list(static = 1:n_sp, year_id = 1:n_years_all, field = 1:(n_sp * n_years_all)))
  post  <- inla.posterior.sample(n_draws, fit_M1, selection = sel)
  lat   <- rownames(post[[1]]$latent)
  lat_m <- vapply(post, function(d) as.numeric(d$latent[, 1]), numeric(length(lat)))
  fe_i  <- vapply(c("Intercept", selected_covs), function(b)
    grep(paste0("^", b, "($|:[0-9]+$|\\.[0-9]+$|\\[[0-9]+\\]$)"), lat)[1], integer(1))
  st_r <- grep("^static(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$", lat)
  ye_r <- grep("^year_id(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$", lat)
  fl_r <- grep("^field(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$", lat)
  fe_d <- t(lat_m[fe_i, , drop = FALSE]); st_d <- lat_m[st_r, , drop = FALSE]
  ye_d <- t(lat_m[ye_r, , drop = FALSE]); fl_d <- lat_m[fl_r, , drop = FALSE]
  A <- inla.spde.make.A(mesh, loc = as.matrix(df[, c("x", "y")]))
  yr_idx <- unname(year_index_all[as.character(df$year)])
  X <- as.matrix(df[, c("Intercept", selected_covs)])
  eta <- X %*% t(fe_d) + as.matrix(A %*% st_d)
  for (u in unique(yr_idx)) {
    r <- which(yr_idx == u); blk <- ((u - 1) * n_sp + 1):(u * n_sp)
    eta[r, ] <- eta[r, , drop = FALSE] + as.matrix(A[r, , drop = FALSE] %*% fl_d[blk, , drop = FALSE]) +
      matrix(ye_d[, u], length(r), n_draws, byrow = TRUE)
  }
  rowMeans(eta)
}
test_m1 <- test_sub; test_m1$Intercept <- 1
m1_pred <- predict_M1_logit(test_m1, n_draws = 200)
store$M1 <- list(pred = m1_pred, truth = truth_logit, rmse = rmse_fun(m1_pred, truth_logit), mae = mae_fun(m1_pred, truth_logit))

X_train <- as.matrix(train_core[, feats]); y_train <- train_core$logit_rate
X_val   <- as.matrix(train_all[train_all$year == val_year, feats])
y_val   <- train_all$logit_rate[train_all$year == val_year]
X_test  <- as.matrix(test_sub[, feats])
dtrain <- lgb.Dataset(X_train, label = y_train); dvalid <- lgb.Dataset(X_val, label = y_val, reference = dtrain)
params <- list(objective = "regression", metric = "rmse", learning_rate = 0.05, num_leaves = 63,
               min_data_in_leaf = 100, feature_fraction = 0.8, bagging_fraction = 0.8, bagging_freq = 5, verbose = -1)
m2 <- lgb.train(params, dtrain, nrounds = 800, valids = list(valid = dvalid), early_stopping_rounds = 40)
m2_pred <- predict(m2, X_test)
store$M2 <- list(pred = m2_pred, truth = truth_logit, rmse = rmse_fun(m2_pred, truth_logit),
                 mae = mae_fun(m2_pred, truth_logit), best_iter = m2$best_iter)
set.seed(20260101)
m3 <- ranger(x = X_train, y = y_train, num.trees = 500, mtry = max(1, floor(length(feats) / 3)),
             min.node.size = 20, sample.fraction = 0.7, verbose = FALSE, seed = 20260101)
m3_pred <- predict(m3, X_test)$predictions
store$M3 <- list(pred = m3_pred, truth = truth_logit, rmse = rmse_fun(m3_pred, truth_logit), mae = mae_fun(m3_pred, truth_logit))
set.seed(20260101)
m4_cv <- cv.glmnet(X_train, y_train, alpha = 0, lambda = exp(seq(log(1e-3), log(1e2), length.out = 40)), nfolds = 5, standardize = TRUE)
m4_pred <- predict(m4_cv, X_test, s = "lambda.min")[, 1]
store$M4 <- list(pred = m4_pred, truth = truth_logit, rmse = rmse_fun(m4_pred, truth_logit), mae = mae_fun(m4_pred, truth_logit))
set.seed(20260101)
m5_cv <- cv.glmnet(X_train, y_train, alpha = 1, lambda = exp(seq(log(1e-3), log(1e2), length.out = 40)), nfolds = 5, standardize = TRUE)
m5_pred <- predict(m5_cv, X_test, s = "lambda.min")[, 1]
store$M5 <- list(pred = m5_pred, truth = truth_logit, rmse = rmse_fun(m5_pred, truth_logit), mae = mae_fun(m5_pred, truth_logit))

gam_covs <- selected_covs[vapply(selected_covs, function(nm) {
  v <- train_core[[nm]]; v <- v[!is.na(v)]; length(unique(v)) >= 8 }, logical(1))]
dropped_m6 <- setdiff(selected_covs, gam_covs)
gam_formula <- as.formula(paste("logit_rate ~", paste(sprintf("s(%s, k = 6)", gam_covs), collapse = " + "),
                                "+ te(x, y, k = c(5, 5))"))
m6 <- gam(gam_formula, data = train_core, method = "REML", family = gaussian())
m6_pred <- predict(m6, newdata = test_sub, type = "response")
store$M6 <- list(pred = m6_pred, truth = truth_logit, rmse = rmse_fun(m6_pred, truth_logit),
                 mae = mae_fun(m6_pred, truth_logit), dropped_covs = dropped_m6)

cells_train <- unique(train_core$cell)
xy_train <- as.matrix(unique(train_core[, c("cell", "x", "y")])[, -1])
nb <- knn2nb(knearneigh(xy_train, k = 5)); lw <- nb2listw(nb, style = "W", zero.policy = TRUE)
ybar <- tapply(train_core$logit_rate, train_core$cell, mean)
Xbar <- aggregate(train_core[, selected_covs], by = list(cell = train_core$cell), FUN = mean)
Wy   <- lag.listw(lw, ybar, zero.policy = TRUE)
m7 <- lm(logit_rate ~ ., data = cbind(logit_rate = as.numeric(ybar), Xbar[, selected_covs, drop = FALSE],
                                      lag_y = as.numeric(Wy)))
nn_idx <- knearneigh(as.matrix(test_sub[, c("x", "y")]), k = 5, longlat = FALSE)
lag_y_test <- ybar[match(as.character(cells_train[nn_idx$nn[, 1]]), names(ybar))]
m7_pred <- predict(m7, newdata = cbind(test_sub[, selected_covs, drop = FALSE], lag_y = as.numeric(lag_y_test)))
store$M7 <- list(pred = m7_pred, truth = truth_logit, rmse = rmse_fun(m7_pred, truth_logit), mae = mae_fun(m7_pred, truth_logit))

nnls_weights <- function(A, b) {
  quadprog::solve.QP(t(A) %*% A + diag(1e-8, ncol(A)), t(A) %*% b, diag(ncol(A)), rep(0, ncol(A)), meq = 0)$solution
}
val_m1 <- val_sub; val_m1$Intercept <- 1
preds_val <- list(
  M1 = predict_M1_logit(val_m1, n_draws = 100),
  M2 = predict(m2, as.matrix(val_sub[, feats])),
  M3 = predict(m3, as.matrix(val_sub[, feats]))$predictions,
  M4 = predict(m4_cv, as.matrix(val_sub[, feats]), s = "lambda.min")[, 1],
  M5 = predict(m5_cv, as.matrix(val_sub[, feats]), s = "lambda.min")[, 1],
  M6 = predict(m6, newdata = val_sub, type = "response"),
  M7 = { nn_v <- knearneigh(as.matrix(val_sub[, c("x", "y")]), k = 5, longlat = FALSE)
  lag_v <- ybar[match(as.character(cells_train[nn_v$nn[, 1]]), names(ybar))]
  predict(m7, newdata = cbind(val_sub[, selected_covs, drop = FALSE], lag_y = as.numeric(lag_v))) })
wt <- nnls_weights(do.call(cbind, preds_val), val_sub$logit_rate); wt <- wt / sum(wt)
m8_pred <- as.numeric(do.call(cbind, lapply(c("M1","M2","M3","M4","M5","M6","M7"), function(m) store[[m]]$pred)) %*% wt)
store$M8 <- list(pred = m8_pred, truth = truth_logit, rmse = rmse_fun(m8_pred, truth_logit),
                 mae = mae_fun(m8_pred, truth_logit), weights = setNames(wt, c("M1","M2","M3","M4","M5","M6","M7")))
summary_tbl <- data.frame(model = names(store), rmse = vapply(store, `[[`, numeric(1), "rmse"),
                          mae = vapply(store, `[[`, numeric(1), "mae"), row.names = NULL)
summary_tbl <- summary_tbl[order(summary_tbl$rmse), ]
print(summary_tbl, row.names = FALSE)

##  VALIDATION (backtest 2015-2019 + random split) 
cv_out <- NULL
if (RUN_CV) {
  if (!exists(".cv_itn")) .cv_itn <- new.env(parent = emptyenv())
  folds <- list(backtest_2015_2019 = list(train = dat_fit %>% filter(year <= 2014),
                                          test  = dat_fit %>% filter(year >= 2015 & year <= 2019)))
  set.seed(1); rs <- sample.int(nrow(dat_fit), floor(0.80 * nrow(dat_fit)))
  folds$random_split <- list(train = dat_fit[rs, ], test = dat_fit[-rs, ])
  cv_out <- cv_run(folds, .cv_itn, frac_default = 0.10, frac_override = c(random_split = 0.05),
                   test_max = 2000, seed_thin = 1, seed_refit = 456,
                   covs = selected_covs, mesh = mesh, spde = spde, n_sp = n_sp,
                   n_years_all = n_years_all, year_index_all = year_index_all,
                   theta_init = fit_M1$mode$theta, ctrl = "restart_false", free_fallback = TRUE,
                   prec_col = NULL, truth_col = "prob")
  rm(folds, rs)
}

FC$ITNuse <- list(
  outcome = "ITNuse", forecast_model = "M1: static SPDE + RW2 year + SPDE x AR1 (logit)",
  years_observed = years_observed, years_forecast = setdiff(years_all, years_observed),
  selected_covs = selected_covs, vif = vif_out, comparison = summary_tbl,
  stacking_weights = store$M8$weights, gam_dropped = dropped_m6,
  fixed = fit_M1$summary.fixed, hyperpar = fit_M1$summary.hyperpar, theta = fit_M1$mode$theta,
  mesh_nodes = mesh$n, national = nat_all, pixel = px_all, covariate_fallbacks = fb_all, cv = cv_out,
  mean = rast(unname(itn_layers$mean)), median = rast(unname(itn_layers$median)),
  lower95 = rast(unname(itn_layers$lower95)), upper95 = rast(unname(itn_layers$upper95)),
  sd = rast(unname(itn_layers$sd)))
rm(fit_M1, stk, A_field, A_static, A_all, fe_d, st_d, ye_d, fl_d, static_part_all, panel, px,
   itn_layers, m2, m3, m4_cv, m5_cv, m6, m7, .cache, .raw_cache, itn_obs)
invisible(gc(verbose = FALSE))
cat("\n[F4] ITNuse done -> FC$ITNuse\n")


#   SUMMARY OF THE IN-MEMORY FORECASTS

fc_overview <- do.call(rbind, lapply(names(FC), function(nm) {
  x <- FC[[nm]]
  m <- x$mean; yrs <- .layer_year(names(m))
  v2030 <- if (2030 %in% yrs) global(m[[which(yrs == 2030)]], "mean", na.rm = TRUE)[1, 1] else NA
  data.frame(outcome = nm, model = x$forecast_model,
             observed = paste(range(x$years_observed), collapse = "-"),
             forecast = paste(range(x$years_forecast), collapse = "-"),
             n_covariates = length(x$selected_covs),
             covariates = paste(x$selected_covs, collapse = ", "),
             mean_layers = nlyr(m), national_mean_2030 = round(v2030, 4),
             cv_folds_ok = if (is.null(x$cv)) NA else sum(x$cv$status$status != "FAILED"))
}))
print(fc_overview, row.names = FALSE)
cat("\nIn memory:\n",
    " FC$<outcome>$mean / median / lower95 / upper95 / sd  -> SpatRaster, one layer per year\n",
    " FC$<outcome>$national, $comparison, $vif, $selected_covs, $cv, $covariate_fallbacks\n",
    " FC$IRScoverage$mean = observed 2000-2017 + M4 forecast 2018-2030\n", sep = "")




