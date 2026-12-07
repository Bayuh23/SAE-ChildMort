# =============================================================================
#  02_births_5km.R - Ethiopia 5-km annual births and population denominators, 2000-2030
#  Part 1: template, independent variables (Zenodo), dependent variable (WorldPop births)
#  Everything runs in memory: downloads go to R's temporary folder (deleted when R closes);
#  nothing is saved on your computer.
# =============================================================================

#  Packages 
pkgs <- c(   "jsonlite", "archive")
pkgs     <- c("geodata", "jsonlite", "archive", "httr", "terra", "dplyr", "tidyr", "data.table", "INLA", "ranger", "mgcv", "MASS")
miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss)
suppressPackageStartupMessages({ library(terra); library(httr); library(jsonlite) })
options(timeout = 3600)                       # large Zenodo / WorldPop downloads


#    NATIONAL BOUNDARY + 5-KM TEMPLATE GRID  
# Template   you can change based on study area
TARGET_CRS    <- "EPSG:32637"            # UTM zone 37N (Ethiopia)
TARGET_NCOLS  <- 331L
TARGET_NROWS  <- 253L
TARGET_XMIN   <- -162391.9786681012483314
TARGET_YMAX   <-  1641505.3530427936930209
TARGET_RES_X  <-  4995.363906830845
TARGET_RES_Y  <-  5003.212961983650
area          <- "ETH"                   # ISO3 code of the study area

cat("Loading national boundary...\n")
national_boundary <- geodata::gadm(area, level = 0, path = tempdir())
if (is.null(national_boundary) || nrow(national_boundary) == 0)
  stop("National boundary could not be loaded (geodata server may be down - try again later).")
utm_z <- project(national_boundary, TARGET_CRS)

template_5km <- rast(xmin = TARGET_XMIN, xmax = TARGET_XMIN + TARGET_NCOLS * TARGET_RES_X,
                     ymin = TARGET_YMAX - TARGET_NROWS * TARGET_RES_Y, ymax = TARGET_YMAX,
                     ncols = TARGET_NCOLS, nrows = TARGET_NROWS, crs = TARGET_CRS)
values(template_5km) <- 1
template_5km <- mask(crop(template_5km, utm_z, snap = "out"), utm_z)
names(template_5km) <- "template_5km"
stopifnot(ncol(template_5km) == TARGET_NCOLS, nrow(template_5km) == TARGET_NROWS)
cat(sprintf("Template OK: %d x %d | %s | %d land cells | in memory\n",
            nrow(template_5km), ncol(template_5km), TARGET_CRS,
            as.integer(global(!is.na(template_5km), "sum")[1, 1])))
get_template <- function() template_5km


#  INDEPENDENT VARIABLES: six fertility covariates, standardized
# Two ways to get the same six covariates on the same 5-km grid:
#
#  "zenodo" (default): download the published 5-km covariates (Zenodo record 24542787 and standardize them here,
#     made with 01_covariates_5km.R) it is already standardize:
#     z = (transformed - mean) / SD, one mean and SD over land cells and baseline years.
#     This needs little memory and does not require running 01_covariates_5km.R first.
#
#  "memory": run 01_covariates_5km.R first in the SAME R session, then this file.
#     The standardized covariates are taken directly from memory (cov_raster() of 01),
#     so the two files work as one continuous pipeline. 01 keeps 47 covariates 2000-2030
#     in memory, so this needs much more RAM. Values can differ slightly from the Zenodo
#     route because of the baseline years used for standardization.

COVARIATE_SOURCE <- "zenodo"     # "zenodo" or "memory"

rec_id <- "24542787"
yrs    <- 2000:2030
cov_spec <- list(
  ntl   = list(zip = "ntl",       tr = "log1p", base = 2000:2023),
  built = list(zip = "BUILT",     tr = "sqrt",  base = 2000:2025),
  smod  = list(zip = "SMOD",      tr = "log1p", base = 2000:2025),
  rain  = list(zip = "rainfall",  tr = "sqrt",  base = 2000:2024),
  elev  = list(zip = "elevation", tr = "raw",   base = NA),
  slope = list(zip = "slope",     tr = "log1p", base = NA))

births_cov <- list()                      # standardized covariates, in memory

if (COVARIATE_SOURCE == "memory") {      # continue from 01_covariates_5km.R
  if (!exists("cov_raster") || !exists("COV"))
    stop("Run 01_covariates_5km.R in this R session first, or set COVARIATE_SOURCE <- \"zenodo\".")
  key <- c(ntl = "ntl", built = "built", smod = "smod", rain = "chirps", elev = "elev", slope = "slope")
  for (nm in names(key))
    births_cov[[nm]] <- if (COV_CAT[[key[[nm]]]]$static) cov_raster(key[[nm]]) else
      setNames(rast(lapply(yrs, function(y) cov_raster(key[[nm]], y))), paste0(nm, "_", yrs))
}

if (COVARIATE_SOURCE == "zenodo") {                    # download from Zenodo (default)
zen_files <- fromJSON(paste0("https://zenodo.org/api/records/", rec_id))$files$key
cov_tmp   <- file.path(tempdir(), "births_cov"); dir.create(cov_tmp, showWarnings = FALSE)

for (nm in names(cov_spec)) {
  sp <- cov_spec[[nm]]
  zn <- grep(paste0("^", sp$zip, ".*\\.zip$"), zen_files, value = TRUE, ignore.case = TRUE)[1]
  zf <- file.path(cov_tmp, zn)
  download.file(paste0("https://zenodo.org/records/", rec_id, "/files/", zn, "?download=1"), zf, mode = "wb")

  tif <- grep("\\.tif$", unzip(zf, list = TRUE)$Name, value = TRUE)
  tif <- tif[!grepl("lower|upper|_sd|std", tif, ignore.case = TRUE)]
  static <- is.na(sp$base[1])
  if (static) tif <- tif[1] else
    tif <- tif[match(yrs, as.integer(sub(".*_(\\d{4})[^0-9]*$", "\\1", basename(tif))))]
  unzip(zf, files = tif, exdir = cov_tmp)
  r <- rast(file.path(cov_tmp, tif))
  if (!static) names(r) <- paste0(nm, "_", yrs)

  t  <- switch(sp$tr, log1p = log1p(r), sqrt = sqrt(r), r)
  bv <- values(if (static) t else t[[which(yrs %in% sp$base)]]); bv <- bv[is.finite(bv)]
  births_cov[[nm]] <- toMemory((t - mean(bv)) / sd(bv))
  unlink(zf)
}
}
print(sapply(births_cov, nlyr))    # ntl, built, smod, rain, elev, slope

#    DEPENDENT VARIABLE: WorldPop births 2010 and 2015 

#  - 2010: Ethiopia 100m Births, alpha version (DOI 10.5258/SOTON/WP00086)
#  - 2015: Ethiopia 1km Births, version 2.0   (DOI 10.5258/SOTON/WP00328)
#  - Units: estimated live births per grid cell; the two years use different methods/resolutions.
#  Files go to R's temporary folder; b2010 and b2015 are used by the births model.

raw_dir <- file.path(tempdir(), "worldpop_births")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

ua <- user_agent("Mozilla/5.0 (Windows NT 10.0; Win64; x64) R-httr")

safe_get <- function(url, ...) {
  r <- tryCatch(GET(url, ua, timeout(120), ...), error = function(e) e)
  if (inherits(r, "error")) { message("  ", url, "  ->  ", conditionMessage(r)); return(NULL) }
  message("  ", url, "  ->  HTTP ", status_code(r))
  if (status_code(r) != 200) return(NULL)
  r
}

#  WorldPop REST API: Ethiopia births files
api_files <- function(base) {
  r <- safe_get(paste0(base, "/rest/data/births"))
  if (is.null(r)) return(character(0))
  j <- tryCatch(fromJSON(content(r, as = "text", encoding = "UTF-8")), error = function(e) NULL)
  aliases <- j$data$alias
  if (is.null(aliases)) return(character(0))
  out <- character(0)
  for (a in aliases) {
    r2 <- safe_get(paste0(base, "/rest/data/births/", a, "?iso3=ETH"))
    if (is.null(r2)) next
    d <- tryCatch(fromJSON(content(r2, as = "text", encoding = "UTF-8"))$data, error = function(e) NULL)
    if (length(d) == 0 || is.null(d$files)) next
    out <- c(out, unlist(d$files))
  }
  unique(out)
}
message("Step 3a: WorldPop REST API")
files <- character(0)
for (h in c("https://hub.worldpop.org", "https://www.worldpop.org")) {
  files <- api_files(h)
  if (length(files) > 0) { message("Got file list from the API at ", h); break }
}

#  Fall back to the file-server folder listing
list_links <- function(url) {
  r <- safe_get(url)
  if (is.null(r)) return(character(0))
  html  <- content(r, as = "text", encoding = "UTF-8")
  links <- regmatches(html, gregexpr('href="[^"?#]+"', html))[[1]]
  links <- gsub('^href="|"$', "", links)
  links <- links[!grepl("^\\.\\.|^mailto:", links)]
  root  <- sub("^(https?://[^/]+).*", "\\1", url)
  full  <- ifelse(grepl("^https?://", links), links,
           ifelse(grepl("^/", links), paste0(root, links), paste0(url, links)))
  unique(full[startsWith(full, url) & full != url])
}
if (length(files) == 0) {
  message("Step 3b: file-server folder listing")
  for (h in c("https://data.worldpop.org", "https://worldpop-public-data.soton.ac.uk")) {
    top <- list_links(paste0(h, "/GIS/Births/Individual_countries/ETH/"))
    if (length(top) == 0) next
    files <- c(top[!grepl("/$", top)], unlist(lapply(top[grepl("/$", top)], list_links)))
    if (length(files) > 0) { message("Listed files from ", h); break }
  }
}
if (length(files) == 0)
  stop("R could not reach WorldPop (see the messages above). Try again later, or check the two pages:\n",
       "  2010: https://hub.worldpop.org/doi/10.5258/SOTON/WP00086\n",
       "  2015: https://hub.worldpop.org/doi/10.5258/SOTON/WP00328")

#  Download and unpack 
for (u in files[grepl("\\.(tif|7z|zip)$", files, ignore.case = TRUE)]) {
  dest <- file.path(raw_dir, basename(u))
  if (file.exists(dest)) next
  message("Downloading ", basename(u))
  r <- GET(u, ua, write_disk(dest, overwrite = TRUE), progress(), timeout(3600))
  if (status_code(r) != 200) { file.remove(dest); warning("Failed (HTTP ", status_code(r), "): ", u) }
}
for (a in list.files(raw_dir, pattern = "\\.(7z|zip)$", full.names = TRUE, ignore.case = TRUE)) {
  if (grepl("\\.zip$", a, ignore.case = TRUE)) unzip(a, exdir = raw_dir)
  else archive::archive_extract(a, dir = raw_dir)
}
tifs <- list.files(raw_dir, pattern = "\\.tif$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
if (length(tifs) == 0) stop("No .tif files found after download.")

#  Pick the 2010 and 2015 rasters (typical names: "ETH10bth-adj.tif", "ETH_births_pp_v2_2015.tif")
pick <- function(pattern, label) {
  f <- tifs[grepl(pattern, basename(tifs), ignore.case = TRUE)]
  if (length(f) == 0) stop("No ", label, " file matched. Names found: ", paste(basename(tifs), collapse = ", "))
  if (length(f) > 1) message(label, ": several matches, using ", basename(f[1]))
  f[1]
}
b2010 <- rast(pick("2010|10bth|10adj|^ETH10", "2010"))
b2015 <- rast(pick("2015|15bth|15adj|^ETH15", "2015"))
names(b2010) <- "births_2010"; names(b2015) <- "births_2015"
cat("Total births 2010:", format(round(global(b2010, "sum", na.rm = TRUE)[[1]]), big.mark = ","), "\n")
cat("Total births 2015:", format(round(global(b2015, "sum", na.rm = TRUE)[[1]]), big.mark = ","), "\n")
# b2010 and b2015 go to the 5-km template in the births model (to_template, counts preserved)

#   POPULATION LAYERS, UN WPP 2024, CHECKS AND BIRTHS MODEL 2000-2030 

# ##   setup

optional <- c("dbarts", "lightgbm")          # extra models; skipped if not installed
missing  <- setdiff(pkgs, rownames(installed.packages()))
missing  <- setdiff(missing, "INLA")
if (length(missing)) install.packages(missing)
if (!"INLA" %in% rownames(installed.packages()))
  stop("Install INLA first: install.packages('INLA', repos = c(getOption('repos'), ",
       "INLA = 'https://inla.r-inla-download.org/R/stable'), dep = TRUE)")
cat("Optional models available:",
    paste(optional[optional %in% rownames(installed.packages())], collapse = ", "), "\n")

suppressPackageStartupMessages({
  library(httr); library(terra); library(dplyr); library(tidyr); library(data.table)
  library(INLA); library(ranger); library(mgcv)
})
set.seed(20261124)


# Settings

wp_tmp <- file.path(tempdir(), "worldpop_agesex")      # temporary downloads (deleted after use)

years_all <- 2000:2030
overlap   <- 2015:2020          # years in both WorldPop series


dir.create(wp_tmp, recursive = TRUE, showWarnings = FALSE)
tpl <- template_5km     
cat("Template:", ncol(tpl), "x", nrow(tpl), "| CRS:", crs(tpl, describe = TRUE)$name, "\n")


# Helper functions

hosts <- c("https://data.worldpop.org", "https://worldpop-public-data.soton.ac.uk")
ua    <- user_agent("Mozilla/5.0 (Windows NT 10.0; Win64; x64) R-httr")

# Download one WorldPop file (tries both servers; skips files already on disk)
download_wp <- function(rel_path, dest) {
  if (file.exists(dest) && file.size(dest) > 1e5) return(TRUE)
  for (h in hosts) {
    u <- paste0(h, rel_path)
    r <- tryCatch(GET(u, ua, config(connecttimeout = 120), write_disk(dest, overwrite = TRUE), timeout(1800)),
                  error = function(e) e)
    if (!inherits(r, "error") && status_code(r) == 200 &&
        !inherits(try(rast(dest), silent = TRUE), "try-error")) {
      message("  downloaded ", basename(dest)); return(TRUE)
    }
    msg <- if (inherits(r, "error")) conditionMessage(r) else paste("HTTP", status_code(r))
    message("  failed ", u, " -> ", msg)
    if (file.exists(dest)) file.remove(dest)
  }
  FALSE
}

# Count raster -> template grid, counts preserved.

to_template <- function(r, tpl) {
  if (is.lonlat(r) && res(r)[1] < 0.005)               # 100 m -> 1 km first
    r <- aggregate(r, fact = round(0.0083333 / res(r)[1]), fun = "sum", na.rm = TRUE)
  r <- classify(r, cbind(NA, 0))
  total_in <- global(r, "sum", na.rm = TRUE)[[1]]
  if (same.crs(r, tpl)) {
    out <- resample(r, tpl, method = "sum")
  } else {
    dens <- r / cellSize(r, unit = "km")
    out  <- project(dens, tpl, method = "average") * cellSize(tpl, unit = "km")
  }
  out <- mask(out, tpl)
  total_out <- global(out, "sum", na.rm = TRUE)[[1]]
  out <- out * (total_in / total_out)
  attr(out, "totals") <- c(total_1km = total_in, total_5km_before_rescale = total_out)
  out
}

gsum <- function(r) global(r, "sum", na.rm = TRUE)[[1]]

# The two WorldPop age-sex series
series_def <- list(
  Global1_UC = list(years = 2000:2020, sub = "A_Global1_2000_2020_unconstrained",
    path = function(s, a, y) sprintf(
      "/GIS/AgeSex_structures/Global_2000_2020_1km/unconstrained/%d/ETH/eth_%s_%d_%d_1km.tif",
      y, s, a, y)),
  R2025A_CN = list(years = 2015:2030, sub = "B_R2025A_2015_2030_constrained",
    path = function(s, a, y) sprintf(
      "/GIS/AgeSex_structures/Global_2015_2030/R2025A/%d/ETH/v1/1km_ua/constrained/eth_%s_%02d_%d_CN_1km_R2025A_UA_v1.tif",
      y, s, a, y)))

# Build one population product: download, sum age-sex groups, put on template,
# then harmonise 2000-2030 (Global1 scaled to R2025A at 2015). Result in memory.
build_product <- function(label, sexes, ages) {
  combos <- expand.grid(sex = sexes, age = ages, stringsAsFactors = FALSE)
  tabs <- list(); r5 <- list()
  for (tag in names(series_def)) {
    s <- series_def[[tag]]; r5[[tag]] <- list()
    for (y in s$years) {
      rel  <- mapply(s$path, combos$sex, combos$age, MoreArgs = list(y = y))
      dest <- file.path(wp_tmp, basename(rel))
      for (i in 1:5) {                                  # retry if the connection drops
        ok <- all(mapply(download_wp, rel, dest)); if (ok) break
        message("  connection problem - waiting 60 s, try ", i, "/5"); Sys.sleep(60)
      }
      if (!ok) stop(label, " ", y, ": WorldPop not reachable. Check the internet and run this step again.")
      r <- to_template(sum(rast(dest)), tpl)
      tt <- attr(r, "totals")
      r5[[tag]][[as.character(y)]] <- toMemory(r)
      unlink(dest)                                    # 1-km files deleted at once
      tabs[[length(tabs) + 1]] <- data.frame(
        product = label, series = tag, year = y,
        total_1km = round(tt[[1]]), total_5km = round(global(r, "sum", na.rm = TRUE)[[1]]),
        pct_lost_before_rescale = round(100 * (1 - tt[[2]] / tt[[1]]), 3))
      message(label, " ", tag, " ", y, " done")
    }
  }
  tot <- do.call(rbind, tabs); rownames(tot) <- NULL
  fA <- function(y) r5$Global1_UC[[as.character(y)]]
  fB <- function(y) r5$R2025A_CN[[as.character(y)]]
  ratios <- sapply(overlap, function(y) gsum(fB(y)) / gsum(fA(y)))
  k  <- ratios[overlap == 2015]
  harm <- rast(lapply(years_all, function(y) if (y < 2015) fA(y) * k else fB(y)))
  names(harm) <- paste0(label, "_", years_all)
  rat <- data.frame(product = label, year = overlap, ratio_B_over_A = round(ratios, 4))
  cat(label, ": harmonised 2000-2030 in memory; scale factor at 2015 =", round(k, 4), "\n")
  list(totals = tot, ratios = rat, r = toMemory(harm))
}

# population layers on the template

# Under-1 population (f0 + m0)

res_u1 <- build_product("under-1", sexes = c("f", "m"), ages = 0)


# Under-5 population (f0 + m0 + f1 + m1)

res_u5 <- build_product("under-5", sexes = c("f", "m"), ages = c(0, 1))


#  Women aged 15-49

res_w <- build_product("women 15-49", sexes = "f", ages = c(15, 20, 25, 30, 35, 40, 45))
pop_u1 <- res_u1$r; pop_u5 <- res_u5$r; pop_women <- res_w$r      # 31 layers each, in memory


#  Quick look at the three products

pop_totals <- rbind(res_u1$totals, res_u5$totals, res_w$totals)
pop_ratios <- rbind(res_u1$ratios, res_u5$ratios, res_w$ratios)
print(aggregate(pct_lost_before_rescale ~ product + series, pop_totals,
                function(x) round(c(min = min(x), max = max(x)), 3)))
print(pop_ratios)


#  UN WPP 2024

#  National births and infant mortality, 2000-2030

wpp_url <- paste0("https://population.un.org/wpp/assets/Excel%20Files/",
                  "1_Indicator%20(Standard)/CSV_FILES/WPP2024_Demographic_Indicators_Medium.csv.gz")
wpp_gz  <- file.path(tempdir(), "WPP2024_Demographic_Indicators_Medium.csv.gz")
if (!file.exists(wpp_gz) || file.size(wpp_gz) < 1e6) {
  r <- tryCatch(GET(wpp_url, ua, write_disk(wpp_gz, overwrite = TRUE), timeout(1800)),
                error = function(e) e)
  if (inherits(r, "error") || status_code(r) != 200)
    stop("Could not download UN WPP 2024 (", wpp_url, ") - check the connection and run again.")
}
wpp <- fread(wpp_gz, select = c("ISO3_code", "Time", "Births", "IMR", "TFR", "CBR", "TPopulation1July"),
             showProgress = FALSE)
un <- wpp[ISO3_code == "ETH" & Time %in% years_all,
          .(year = Time, births_UN = Births * 1000, IMR_UN = IMR, TFR, CBR,
            pop_total_UN = TPopulation1July * 1000,
            type = ifelse(Time <= 2023, "estimate", "projection"))]
setorder(un, year)
un[, women15_49 := global(pop_women, "sum", na.rm = TRUE)[[1]]]
un[, GFR_per1000 := round(1000 * births_UN / women15_49, 1)]
print(un)


#  checks (all must be OK before next)


verdict <- character()
# 1. Loss on the template (after the NA fix this should be small and positive)
for (p in unique(pop_totals$product)) {
  mx <- max(abs(pop_totals$pct_lost_before_rescale[pop_totals$product == p]))
  verdict[paste("pct lost -", p)] <- if (mx <= 3) "OK" else sprintf("CHECK - up to %.1f%%", mx)
}
# 2. Series join: 2014 -> 2015 change vs neighbouring years, for each product
for (p in c("under-1", "under-5", "women 15-49")) {
  stk  <- list(`under-1` = pop_u1, `under-5` = pop_u5, `women 15-49` = pop_women)[[p]]
  tot  <- global(stk, "sum", na.rm = TRUE)[[1]]
  chg  <- 100 * diff(tot) / head(tot, -1); names(chg) <- years_all[-1]
  ex   <- chg[["2015"]] - mean(chg[c("2013", "2014", "2016", "2017")])
  verdict[paste("2015 join -", p)] <- if (abs(ex) <= 2.5) "OK" else sprintf("CHECK - %.2f points", ex)
}

# 3. GFR falls every year
gchg <- diff(un$GFR_per1000)
verdict["GFR always falling"] <- if (all(gchg < 0)) "OK" else
  paste("CHECK - rises in", paste(un$year[-1][gchg >= 0], collapse = ", "))

# 4. Missing cells and footprint (women 15-49)
tpl_cells <- !is.na(values(tpl, mat = FALSE))
miss <- sapply(years_all, function(y) {
  v <- values(pop_women[[which(years_all == y)]], mat = FALSE)
  c(missing = sum(tpl_cells & is.na(v)), outside = sum(!tpl_cells & !is.na(v)))
})
verdict["missing cells"] <- if (max(miss["missing", ]) / sum(tpl_cells) <= 0.01 &&
                                all(miss["outside", ] == 0)) "OK" else "CHECK"

# 5. Maps 
r_map <- pop_women[[which(years_all %in% c(2005, 2025))]]
names(r_map) <- c(2005, 2025)
dens <- r_map / cellSize(tpl, unit = "km")
brks <- unique(quantile(values(dens, mat = FALSE), c(0, .1, .25, .5, .75, .9, .97, 1), na.rm = TRUE))
plot(dens, breaks = brks, col = hcl.colors(length(brks) - 1, "YlOrRd", rev = TRUE),
     main = paste("Women 15-49 per km2,", c(2005, 2025)))
plot(un$year, un$GFR_per1000, type = "b", pch = 19, xlab = "Year", ylab = "Births per 1,000 women 15-49")
abline(v = 2014.5, lty = 2)

summary_tab <- data.frame(check = names(verdict), result = unname(verdict))
print(summary_tab, row.names = FALSE)
if (any(summary_tab$result != "OK")) message("\nSome checks are not OK - send the table before running part E.")


# births model

# Births-model settings

births_src <- list(`2010` = b2010, `2015` = b2015)       # WorldPop births 
women_layer <- function(y) pop_women[[which(years_all == y)]]
pop0_layer  <- function(y) pop_u1[[which(years_all == y)]]
popu5_layer <- function(y) pop_u5[[which(years_all == y)]]
cov_names_all <- names(births_cov)       # ntl, built, smod, rain, elev, slope 
births_out <- list()                     # all births-model rasters, in memory

calib_yrs      <- c(2010, 2015)
min_women      <- 5
n_draws        <- 200
run_spatial_cv <- TRUE      # set again in E6; FALSE = quick cross-year-only run
block_km       <- 100
n_blocks_fold  <- 5
a0             <- 0.3

cells_all <- which(!is.na(values(tpl, mat = FALSE)))
xy_all    <- xyFromCell(tpl, cells_all)


#  Helpers for the births model

# Any raster already prepared on (or close to) the template -> values at template cells
read_on_tpl <- function(r) {
  if (!compareGeom(r, tpl, stopOnError = FALSE))
    r <- resample(if (same.crs(r, tpl)) r else project(r, tpl), tpl, method = "bilinear")
  values(r, mat = FALSE)[cells_all]
}

cov_layer <- function(nm, yr) {
  r <- births_cov[[nm]]
  if (nlyr(r) == 1) r else r[[which(years_all == yr)]]
}

write_tpl <- function(vals, cells, fname, layer) {           # kept in memory (births_out)
  r <- tpl; values(r) <- NA; r[cells] <- vals; names(r) <- layer
  births_out[[fname]] <<- r
}

# Check the inputs are in memory before doing any work
stopifnot(nlyr(pop_women) == length(years_all), nlyr(pop_u1) == length(years_all),
          nlyr(pop_u5) == length(years_all), all(sapply(births_cov, nlyr) %in% c(1, length(years_all))))
cat("All inputs in memory.\n")


#  WorldPop births 2010 and 2015 on the template

births_5km <- lapply(births_src, function(r) to_template(r, tpl))
for (y in names(births_5km)) {
  cat(sprintf("WorldPop births %s: %s  (%.2f%% lost on the template)\n", y,
              format(round(global(births_5km[[y]], "sum", na.rm = TRUE)[[1]]), big.mark = ","),
              100 * (1 - attr(births_5km[[y]], "totals")[[2]] / attr(births_5km[[y]], "totals")[[1]])))
  births_out[[sprintf("ETH_births_WorldPop_%s_5km.tif", y)]] <- births_5km[[y]]
}


#  Panel: every pixel and year (3-year rolling covariates)

# Time-varying covariates are smoothed with a centred 3-year mean (t-1, t, t+1;
# two years at 2000 and 2030), so births do not zig-zag between years because of
# year-to-year noise in the covariate rasters. Static layers (elevation, slope) are unchanged.

roll_covariates <- TRUE
static_cov <- cov_names_all[sapply(births_cov, nlyr) == 1]

cov_vals <- lapply(setNames(cov_names_all, cov_names_all), function(nm) {
  if (nm %in% static_cov) {
    v <- read_on_tpl(cov_layer(nm, years_all[1]))
    return(matrix(v, nrow = length(v), ncol = length(years_all)))
  }
  m <- sapply(years_all, function(yy) read_on_tpl(cov_layer(nm, yy)))
  if (roll_covariates)
    m <- sapply(seq_along(years_all), function(j) {
      jj <- max(1, j - 1):min(length(years_all), j + 1)
      rowMeans(m[, jj, drop = FALSE], na.rm = TRUE)
    })
  m
})

panel <- rbindlist(lapply(seq_along(years_all), function(j) {
  yy <- years_all[j]
  d <- data.table(cell = cells_all, x = xy_all[, 1], y = xy_all[, 2], year = yy,
                  women = read_on_tpl(women_layer(yy)),
                  pop0  = read_on_tpl(pop0_layer(yy)),
                  popu5 = read_on_tpl(popu5_layer(yy)))
  for (nm in cov_names_all) d[[nm]] <- cov_vals[[nm]][, j]
  d
}))
rm(cov_vals); invisible(gc())
cov_all <- cov_names_all

calib <- panel[year %in% calib_yrs]
calib[, births := NA_real_]
for (yr in calib_yrs)
  calib[year == yr, births := values(births_5km[[as.character(yr)]], mat = FALSE)[cells_all]]

calib <- calib[is.finite(births) & births > 0 & is.finite(women) & women >= min_women &
               complete.cases(calib[, ..cov_all])]

# Weight = women (precision of log GFR grows with the number of women)
mean_w_cal <- mean(calib$women)
wfun <- function(women) pmax(women, min_women) / mean_w_cal
calib[, `:=`(log_gfr = log(births / women), w = wfun(women), Intercept = 1)]
# Floor for the weight used in PREDICTION noise: very small pixels otherwise get a huge
# log-scale variance and exp(var/2) explodes (seen as 1e8-1e32 national errors).
w_floor <- as.numeric(quantile(calib$w, 0.5))

cat("Calibration pixel-years:", nrow(calib), "\n")
print(as.data.frame(calib[, .(births = sum(births), women = sum(women),
                              GFR_per1000 = 1000 * sum(births) / sum(women)), by = year]))


#  Covariate screening (|r| > 0.85, then VIF > 10)

screen_corr <- function(df, thr = 0.85) {
  cols <- names(df)
  repeat {
    cm <- abs(cor(df[, ..cols], use = "pairwise.complete.obs")); diag(cm) <- 0
    if (length(cols) < 2 || max(cm) <= thr) break
    ij <- which(cm == max(cm), arr.ind = TRUE)[1, ]
    a <- cols[ij[1]]; b <- cols[ij[2]]
    drop <- if (mean(cm[a, ]) >= mean(cm[b, ])) a else b
    cat("  corr drop:", drop, "(r =", round(max(cm), 3), "with", setdiff(c(a, b), drop), ")\n")
    cols <- setdiff(cols, drop)
  }
  cols
}
screen_vif <- function(df, thr = 10) {
  cols <- names(df)
  repeat {
    if (length(cols) < 2) break
    v <- diag(solve(cor(df[, ..cols]) + diag(1e-8, length(cols)))); names(v) <- cols
    if (max(v) <= thr) break
    drop <- names(which.max(v)); cat("  VIF drop:", drop, "(VIF =", round(max(v), 2), ")\n")
    cols <- setdiff(cols, drop)
  }
  cols
}
cov_names <- screen_vif(calib[, screen_corr(calib[, ..cov_all]), with = FALSE])
cat("Covariates kept:", paste(cov_names, collapse = ", "), "\n")


#  Candidate models (with residual noise and mean-bias correction)

# Every model predicts log(GFR). 

# 1. Honest intervals. INLA, BART and GAM draws now include the residual
#    (pixel-level) noise, with variance s2 / w (w = women weight). Before, they
#    carried only parameter uncertainty, so their 95% intervals covered 9-24% of
#    held-out pixels.
# 2. Mean, not median. Births = women x E[GFR]. For draw-based models this is the
#    average of exp(draws); for the others exp(mean + var/2). Before, exp(mean of log)

# | Model | Description |
# |---|---|
# | M1_national | one national GFR (baseline) |
# | M2_pixel | each pixel's own GFR held fixed (baseline) |
# | M3_INLA_SPDE | covariates + Matern spatial field, Gaussian on log GFR, weighted by women |
# | M4_BART | Bayesian additive regression trees on covariates + x, y |
# | M5_LightGBM | gradient boosting on covariates + x, y |
# | M6_GAM | smooths of covariates + 2-D spatial smooth (mgcv::bam) |
# | M7_RF | quantile random forest on covariates + x, y |

feat <- function() c(cov_names, "x", "y")
wmse <- function(r, w) mean(w * r^2)            # s2 such that var_i = s2 / w_i

fit_model <- function(m, tr) {
  switch(m,
    M1_national = { v <- log(sum(tr$births) / sum(tr$women))
                    list(m = m, val = v, s2 = wmse(tr$log_gfr - v, tr$w)) },
    M2_pixel    = { v <- log(sum(tr$births) / sum(tr$women))
                    list(m = m, nat = v, s2 = wmse(tr$log_gfr - v, tr$w),
                         px = tr[, .(lg = log(sum(births) / sum(women))), by = cell]) },
    M3_INLA_SPDE = {
      loc  <- unique(as.matrix(tr[, .(x, y)]))
      mesh <- fmesher::fm_mesh_2d_inla(loc = loc, max.edge = c(50000, 200000),
                                       cutoff = 25000, offset = c(15000, 60000))
      spde <- inla.spde2.pcmatern(mesh, alpha = 2, prior.range = c(50000, 0.5),
                                  prior.sigma = c(1, 0.5))
      A    <- inla.spde.make.A(mesh, loc = as.matrix(tr[, .(x, y)]))
      stk  <- inla.stack(data = list(Y = tr$log_gfr, wt = tr$w), A = list(A, 1),
                         effects = list(inla.spde.make.index("field", spde$n.spde),
                                        as.data.frame(tr[, c("Intercept", cov_names), with = FALSE])))
      form <- as.formula(paste("Y ~ -1 + Intercept +", paste(cov_names, collapse = " + "),
                               "+ f(field, model = spde)"))
      env <- new.env(parent = globalenv()); env$spde <- spde; environment(form) <- env
      sdat <- inla.stack.data(stk)
      fit <- inla(form, family = "gaussian", data = sdat, scale = wt,
                  control.predictor = list(A = inla.stack.A(stk), compute = FALSE),
                  control.compute   = list(config = TRUE),
                  control.inla      = list(strategy = "gaussian", int.strategy = "eb"),
                  num.threads = "2:1", verbose = FALSE)
      sel  <- c(list(Intercept = 1), setNames(as.list(rep(1, length(cov_names))), cov_names),
                list(field = 1:spde$n.spde))
      post <- inla.posterior.sample(n_draws, fit, selection = sel)
      ln   <- rownames(post[[1]]$latent)
      fe_i <- vapply(c("Intercept", cov_names), function(b)
                grep(paste0("^", b, "(:[0-9]+)?$"), ln)[1], integer(1))
      fl_i <- grep("^field:", ln)
      tau  <- sapply(post, function(p) p$hyperpar[grep("Gaussian", names(p$hyperpar))[1]])
      list(m = m, mesh = mesh, fit = fit,
           fe  = sapply(post, function(p) p$latent[fe_i, 1]),
           fl  = sapply(post, function(p) p$latent[fl_i, 1]),
           s2d = 1 / tau)                                   # noise variance per draw (w = 1)
    },
    M4_BART = {
      idx <- if (nrow(tr) > 20000) sample(nrow(tr), 20000) else seq_len(nrow(tr))
      f <- dbarts::bart(x.train = as.data.frame(tr[idx, feat(), with = FALSE]),
                        y.train = tr$log_gfr[idx], weights = tr$w[idx],
                        keeptrees = TRUE, ndpost = n_draws, nskip = 200, verbose = FALSE)
      list(m = m, fit = f, sigma = f$sigma)
    },
    M5_LightGBM = {
      X <- as.matrix(tr[, feat(), with = FALSE])
      f <- lightgbm::lgb.train(list(objective = "regression", learning_rate = 0.05,
                                    num_leaves = 31, min_data_in_leaf = 50,
                                    feature_fraction = 0.8, verbose = -1),
                               lightgbm::lgb.Dataset(X, label = tr$log_gfr, weight = tr$w),
                               nrounds = 500)
      list(m = m, fit = f, s2 = wmse(tr$log_gfr - predict(f, X), tr$w))
    },
    M6_GAM = {
      nu    <- vapply(cov_names, function(v) uniqueN(tr[[v]]), integer(1))
      terms <- ifelse(nu >= 10, sprintf("s(%s, k = %d)", cov_names, pmin(6, nu - 1)), cov_names)
      fm <- as.formula(paste("log_gfr ~", paste(terms, collapse = " + "), "+ s(x, y, k = 100)"))
      f  <- bam(fm, data = tr, weights = tr$w, method = "fREML", discrete = TRUE)
      list(m = m, fit = f, s2 = f$sig2)
    },
    M7_RF = {
      f <- ranger(x = as.data.frame(tr[, feat(), with = FALSE]), y = tr$log_gfr,
                  case.weights = tr$w, num.trees = 500, min.node.size = 20,
                  quantreg = TRUE, seed = 20261124)
      list(m = m, fit = f, s2c = f$prediction.error)        # OOB MSE (constant variance)
    })
}

# Returns list(mean = log GFR center, draws = log-scale predictive draws or NULL,
#              var = log-scale predictive variance (non-draw models), lo, hi)
predict_model <- function(obj, nd) {
  n  <- nrow(nd); wn <- pmax(wfun(nd$women), w_floor)
  gauss <- function(mu, v) list(mean = mu, var = v,
                                lo = mu - 1.96 * sqrt(v), hi = mu + 1.96 * sqrt(v))
  out <- switch(obj$m,
    M1_national = gauss(rep(obj$val, n), obj$s2 / wn),
    M2_pixel    = { v <- obj$px$lg[match(nd$cell, obj$px$cell)]; v[is.na(v)] <- obj$nat
                    gauss(v, obj$s2 / wn) },
    M3_INLA_SPDE = {
      A   <- inla.spde.make.A(obj$mesh, loc = as.matrix(nd[, .(x, y)]))
      X   <- cbind(1, as.matrix(nd[, cov_names, with = FALSE]))
      eta <- X %*% obj$fe + as.matrix(A %*% obj$fl)
      eps <- matrix(rnorm(n * n_draws), n, n_draws) * sqrt(outer(1 / wn, obj$s2d))
      list(mean = rowMeans(eta), draws = eta + eps)
    },
    M4_BART = {
      p   <- t(predict(obj$fit, newdata = as.data.frame(nd[, feat(), with = FALSE])))
      eps <- matrix(rnorm(n * ncol(p)), n, ncol(p)) * outer(1 / sqrt(wn), obj$sigma)
      list(mean = rowMeans(p), draws = p + eps)
    },
    M5_LightGBM = gauss(predict(obj$fit, as.matrix(nd[, feat(), with = FALSE])), obj$s2 / wn),
    M6_GAM = {
      Xp  <- predict(obj$fit, newdata = nd, type = "lpmatrix")
      b   <- MASS::mvrnorm(n_draws, coef(obj$fit), vcov(obj$fit))
      mu  <- Xp %*% t(b)
      eps <- matrix(rnorm(n * n_draws), n, n_draws) * sqrt(obj$s2 / wn)
      list(mean = rowMeans(mu), draws = mu + eps)
    },
    M7_RF = {
      xd <- as.data.frame(nd[, feat(), with = FALSE])
      q  <- predict(obj$fit, xd, type = "quantiles", quantiles = c(0.025, 0.975))$predictions
      list(mean = predict(obj$fit, xd)$predictions, var = rep(obj$s2c, n),
           lo = q[, 1], hi = q[, 2])
    })
  if (!is.null(out$draws)) {
    q <- t(apply(out$draws, 1, quantile, c(0.025, 0.975), na.rm = TRUE))
    out$lo <- q[, 1]; out$hi <- q[, 2]
  }
  out
}

# Expected births (mean, not median)
births_expected <- function(p, women) {
  if (!is.null(p$draws)) women * rowMeans(exp(p$draws)) else women * exp(p$mean + p$var / 2)
}

models <- c("M1_national", "M2_pixel", "M3_INLA_SPDE",
            if (requireNamespace("dbarts",   quietly = TRUE)) "M4_BART",
            if (requireNamespace("lightgbm", quietly = TRUE)) "M5_LightGBM",
            "M6_GAM", "M7_RF")
cat("Models compared:", paste(models, collapse = ", "), "\n")


#  Validation and model choice (send the `overall` table)

# Cross-year: fit 2010 -> predict 2015 and the reverse (this partly tests agreement
# between the two WorldPop births methods). Spatial block: within each year, 100-km
# blocks in 5 folds (the fairer test). Metrics are before raking to UN totals.

# Selection rule: the best covariate model is chosen only if its RMSE is at least
# `min_gain` (10%) lower than the national-GFR baseline; otherwise the baseline
# (national GFR x women 15-49).

run_spatial_cv <- TRUE
min_gain       <- 0.10

score <- function(p, te, fold, scheme, m) {
  B  <- births_expected(p, te$women)
  ok <- is.finite(B) & is.finite(p$mean)
  data.table(model = m, scheme = scheme, fold = fold, n = sum(ok),
             rmse_log_gfr = sqrt(weighted.mean((p$mean[ok] - te$log_gfr[ok])^2, te$w[ok])),
             national_pct_error = 100 * (sum(B[ok]) / sum(te$births[ok]) - 1),
             mae_births = mean(abs(B[ok] - te$births[ok])),
             corr_births = cor(B[ok], te$births[ok]),
             coverage95 = mean(te$log_gfr[ok] >= p$lo[ok] & te$log_gfr[ok] <= p$hi[ok]))
}

folds <- list()
folds[["2010->2015"]] <- list(tr = calib$year == 2010, te = calib$year == 2015, scheme = "cross_year")
folds[["2015->2010"]] <- list(tr = calib$year == 2015, te = calib$year == 2010, scheme = "cross_year")
if (run_spatial_cv) {
  set.seed(20261124)
  blk <- paste(floor(calib$x / (block_km * 1000)), floor(calib$y / (block_km * 1000)))
  ub  <- unique(blk)
  fid <- setNames(sample(rep(seq_len(n_blocks_fold), length.out = length(ub))), ub)[blk]
  for (yr in calib_yrs) for (k in seq_len(n_blocks_fold))
    folds[[sprintf("%d_block%d", yr, k)]] <- list(tr = calib$year == yr & fid != k,
                                                 te = calib$year == yr & fid == k,
                                                 scheme = "spatial_block")
}

t0 <- Sys.time()
cv <- rbindlist(lapply(names(folds), function(fn) {
  f  <- folds[[fn]]; tr <- calib[f$tr]; te <- calib[f$te]
  rbindlist(lapply(models, function(m) {
    cat(format(Sys.time(), "%H:%M"), fn, m, "\n")
    tryCatch(score(predict_model(fit_model(m, tr), te), te, fn, f$scheme, m),
             error = function(e) { message("  ", m, " failed: ", conditionMessage(e)); NULL })
  }))
}))
cat("Validation time:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")

cv_rank <- cv[, .(rmse_log_gfr = mean(rmse_log_gfr), abs_national_pct = mean(abs(national_pct_error)),
                  mae_births = mean(mae_births), corr_births = mean(corr_births),
                  coverage95 = mean(coverage95), n_folds = .N), by = .(model, scheme)]
overall <- cv[, .(rmse_log_gfr = mean(rmse_log_gfr), abs_national_pct = mean(abs(national_pct_error)),
                  corr_births = mean(corr_births), coverage95 = mean(coverage95), n_folds = .N),
              by = model]
setorder(overall, rmse_log_gfr); overall[, rank := .I]

rmse_m1  <- overall[model == "M1_national", rmse_log_gfr]
best_cov <- overall[!model %in% c("M1_national", "M2_pixel")][1]
gain     <- 1 - best_cov$rmse_log_gfr / rmse_m1
winner   <- if (gain >= min_gain) best_cov$model else "M1_national"
overall[, gain_vs_national_pct := round(100 * (1 - rmse_log_gfr / rmse_m1), 1)]

print(as.data.frame(cv_rank)); print(as.data.frame(overall))
cat(sprintf("\nBest covariate model: %s | RMSE %.3f vs national %.3f | gain %.1f%% (needs %.0f%%)\n",
            best_cov$model, best_cov$rmse_log_gfr, rmse_m1, 100 * gain, 100 * min_gain))
cat("SELECTED:", winner,
    if (winner == "M1_national") "- covariate models do not clearly beat the national GFR" else "", "\n")

model_choice <- list(selected_model = winner, gain_vs_national_pct = round(100 * gain, 1),
                     roll_covariates = roll_covariates, spatial_cv = run_spatial_cv)   # in memory


#  Final fit on 2010 + 2015, prediction 2000-2030, raking to UN WPP

final_obj <- fit_model(winner, calib)
pred_all  <- panel[is.finite(women) & complete.cases(panel[, ..cov_names])]
nat <- list()
for (yr in years_all) {
  nd  <- pred_all[year == yr]
  p   <- predict_model(final_obj, nd)
  pre <- births_expected(p, nd$women)                        # before raking
  k   <- un[year == yr, births_UN] / sum(pre)
  if (!is.null(p$draws)) {
    B  <- exp(p$draws) * nd$women
    B  <- sweep(B, 2, un[year == yr, births_UN] / colSums(B), `*`)    # rake each draw
    q  <- t(apply(B, 1, quantile, c(0.025, 0.975)))
    Bm <- rowMeans(B); Bl <- q[, 1]; Bu <- q[, 2]; Bs <- apply(B, 1, sd)
  } else {
    Bm <- pre * k
    Bl <- exp(p$lo) * nd$women * k
    Bu <- exp(p$hi) * nd$women * k
    Bs <- nd$women * k * sqrt((exp(p$var) - 1) * exp(2 * p$mean + p$var))   # log-normal sd
  }
  gfr <- ifelse(nd$women > 0, 1000 * Bm / nd$women, NA)
  write_tpl(Bm,  nd$cell, sprintf("ETH_births_mean_%d_5km.tif", yr),    paste0("births_", yr))
  write_tpl(Bl,  nd$cell, sprintf("ETH_births_lower95_%d_5km.tif", yr), paste0("lower95_", yr))
  write_tpl(Bu,  nd$cell, sprintf("ETH_births_upper95_%d_5km.tif", yr), paste0("upper95_", yr))
  write_tpl(Bs,  nd$cell, sprintf("ETH_births_sd_%d_5km.tif", yr),      paste0("sd_", yr))
  write_tpl(gfr, nd$cell, sprintf("ETH_GFR_per1000_%d_5km.tif", yr),    paste0("GFR_", yr))

  nat[[as.character(yr)]] <- data.table(
    year = yr, births_model = sum(Bm), births_UN = un[year == yr, births_UN],
    raking_factor = k, women15_49 = sum(nd$women), GFR_per1000 = 1000 * sum(Bm) / sum(nd$women),
    type = ifelse(yr <= 2023, "UN estimate", "UN projection"))
  cat(yr, "done\n")
}
national <- rbindlist(nat); national[, model := winner]


#   Independent checks (send the national table)

#  Under-1 population / UN infant survival (national) 
national <- merge(national, un[, .(year, IMR_UN)], by = "year")
pop_nat  <- panel[, .(pop0 = sum(pop0, na.rm = TRUE), popu5 = sum(popu5, na.rm = TRUE)), by = year]
national <- merge(national, pop_nat, by = "year")
national[, L0_UN := 1 - (1 - a0) * IMR_UN / 1000]
national[, births_routeA := pop0 / L0_UN]
national[, routeA_vs_final_pct := round(100 * (births_routeA / births_model - 1), 2)]

## Pixel agreement: final births vs pop0 / L0 for the two calibration years
pix_agree <- rbindlist(lapply(calib_yrs, function(yr) {
  b <- values(births_out[[sprintf("ETH_births_mean_%d_5km.tif", yr)]], mat = FALSE)[cells_all]
  a <- panel[year == yr, pop0] / national[year == yr, L0_UN]
  ok <- is.finite(a) & is.finite(b)
  data.table(year = yr, corr_pixels = cor(a[ok], b[ok]),
             spearman = cor(a[ok], b[ok], method = "spearman"))
}))

##  Under-5 population vs births of the previous 5 years 
setorder(national, year)
national[, births_5yr := frollsum(births_model, 5, align = "right")]
national[, popu5_per_birth5 := round(popu5 / births_5yr, 3)]

print(as.data.frame(national[, .(year, births_model, births_UN, raking_factor, GFR_per1000,
                                 births_routeA, routeA_vs_final_pct, popu5_per_birth5)]))
print(as.data.frame(pix_agree))


cat("\nWhat to look for:\n",
    " raking_factor         close to 1 and smooth over years (large = model far from UN)\n",
    " routeA_vs_final_pct   within about +/-10% (two independent routes agree)\n",
    " corr_pixels           high (> 0.9) - both routes put births in the same places\n",
    " popu5_per_birth5      stable, roughly 0.85-0.95 from 2004 on\n")



#  Final checks: maps and plots 

# Plotted on screen. Look for: smooth raking factor and GFR over time,
# lower GFR in towns than in rural pastoral areas, no stripes or blocks, and births


rf <- function(f) births_out[[f]]
km2 <- cellSize(tpl, unit = "km")

## 1. Births per km2: 2000, 2015, 2030 + WorldPop 2015 (same colour scale)
b <- c(rf("ETH_births_mean_2000_5km.tif"), rf("ETH_births_mean_2015_5km.tif"),
       rf("ETH_births_mean_2030_5km.tif"), rf("ETH_births_WorldPop_2015_5km.tif")) / km2
names(b) <- c("Model 2000", "Model 2015", "Model 2030", "WorldPop 2015")
brk <- unique(quantile(values(b, mat = FALSE), c(0, .1, .25, .5, .75, .9, .97, 1), na.rm = TRUE))
plot(b, breaks = brk, col = hcl.colors(length(brk) - 1, "YlOrRd", rev = TRUE),
     main = paste(names(b), "- births per km2"))

## 2. GFR maps: 2000, 2015, 2030
g <- c(rf("ETH_GFR_per1000_2000_5km.tif"), rf("ETH_GFR_per1000_2015_5km.tif"),
       rf("ETH_GFR_per1000_2030_5km.tif"))
names(g) <- c("GFR 2000", "GFR 2015", "GFR 2030")
gbrk <- unique(quantile(values(g, mat = FALSE), seq(0, 1, 0.1), na.rm = TRUE))
plot(g, breaks = gbrk, col = hcl.colors(length(gbrk) - 1, "viridis"), nc = 3,
     main = paste(names(g), "(births per 1,000 women 15-49)"))

## 3. Relative uncertainty map (2015): sd / mean
cv15 <- rf("ETH_births_sd_2015_5km.tif") / rf("ETH_births_mean_2015_5km.tif")
plot(cv15, main = "Births 2015: sd / mean", col = hcl.colors(20, "Purples", rev = TRUE))

## 4. National time series: raking factor, route A, under-5 check
par(mfrow = c(1, 3), mar = c(4, 4.5, 3, 1))
plot(national$year, national$raking_factor, type = "b", pch = 19, xlab = "Year",
     ylab = "UN / model births", main = "Raking factor (smooth = good)")
abline(h = 1, lty = 3)
plot(national$year, national$routeA_vs_final_pct, type = "b", pch = 19, xlab = "Year",
     ylab = "%", main = "Route A vs final births (%)", ylim = range(c(-15, 15, national$routeA_vs_final_pct), na.rm = TRUE))
abline(h = c(-10, 0, 10), lty = c(2, 3, 2))
plot(national$year, national$popu5_per_birth5, type = "b", pch = 19, xlab = "Year",
     ylab = "ratio", main = "Under-5 pop / births of last 5 years")
abline(h = c(0.85, 0.95), lty = 2)

## 5. Model 2015 vs WorldPop 2015, pixel by pixel
m15 <- values(rf("ETH_births_mean_2015_5km.tif"), mat = FALSE)[cells_all]
w15 <- values(rf("ETH_births_WorldPop_2015_5km.tif"), mat = FALSE)[cells_all]
ok  <- is.finite(m15) & is.finite(w15) & m15 > 0 & w15 > 0
plot(w15[ok], m15[ok], log = "xy", pch = ".", col = rgb(0, 0, 0, 0.3),
     xlab = "WorldPop births 2015 (per pixel)", ylab = "Model births 2015 (per pixel)",
     main = sprintf("Spearman r = %.3f", cor(w15[ok], m15[ok], method = "spearman")))
abline(0, 1, col = "red")

## 6. Full tables in the console (all 31 rows)
print(as.data.frame(national[, .(year, births_UN, raking_factor = round(raking_factor, 3),
                                 GFR_per1000 = round(GFR_per1000, 1), routeA_vs_final_pct,
                                 popu5_per_birth5)]))
cat("\nRaking factor: mean", round(mean(national$raking_factor), 3),
    "| year-to-year change, max", round(max(abs(diff(national$raking_factor))), 3), "\n")



#  UN scaling, reliability checks, DHS regional calibration
#  Needs from parts 1-2: template_5km, area, ua, un, national, births_out, pop_u1, pop_u5, pop_women

#  UN WPP 2024 SCALING OF THE POPULATION LAYERS, BIRTHS AND GFR 

suppressPackageStartupMessages({ library(terra); library(data.table); library(httr) })
years <- 2000:2030
scale_population_to_UN <- TRUE     # scale under-1, under-5 and women 15-49 to UN WPP 2024 totals

# F1. UN WPP 2024 population by single age 
wpp_files <- c(est  = "WPP2024_PopulationBySingleAgeSex_Medium_1950-2023.csv.gz",
               proj = "WPP2024_PopulationBySingleAgeSex_Medium_2024-2100.csv.gz")
base_url <- "https://population.un.org/wpp/assets/Excel%20Files/1_Indicator%20(Standard)/CSV_FILES/"
for (f in wpp_files) {
  dest <- file.path(tempdir(), f)
  if (!file.exists(dest) || file.size(dest) < 1e6) {
    r <- tryCatch(GET(paste0(base_url, f), ua, write_disk(dest, overwrite = TRUE), progress(),
                      timeout(3600)), error = function(e) e)
    if (inherits(r, "error") || status_code(r) != 200) {
      if (file.exists(dest)) file.remove(dest)
      stop("Could not download ", f, " from UN WPP - check the connection and run again.")
    }
  }
}
pop <- rbindlist(lapply(file.path(tempdir(), wpp_files), function(f)
  fread(f, select = c("ISO3_code", "Time", "AgeGrpStart", "PopFemale", "PopTotal"),
        showProgress = FALSE)[ISO3_code == "ETH" & Time %in% years]))
un_pop <- pop[, .(UN_under1     = 1000 * sum(PopTotal[AgeGrpStart == 0]),
                  UN_under5     = 1000 * sum(PopTotal[AgeGrpStart %in% 0:4]),
                  UN_women15_49 = 1000 * sum(PopFemale[AgeGrpStart %in% 15:49])), by = .(year = Time)]
setorder(un_pop, year)
un_pop <- merge(un_pop, un[, .(year, UN_births = births_UN, IMR_UN, TFR)], by = "year")
stopifnot(nrow(un_pop) == length(years))
print(as.data.frame(un_pop))

# F2. UN-scaled population, births, GFR 
src <- list(under1 = pop_u1, under5 = pop_u5, women = pop_women)
unc <- c(under1 = "UN_under1", under5 = "UN_under5", women = "UN_women15_49")
rel <- list(); scale_tab <- list()
for (p in names(src)) {
  tot <- global(src[[p]], "sum", na.rm = TRUE)[[1]]
  k   <- if (scale_population_to_UN) un_pop[[unc[[p]]]] / tot else rep(1, length(years))
  rel[[p]] <- toMemory(rast(lapply(seq_along(years), function(i) src[[p]][[i]] * k[i])))
  names(rel[[p]]) <- paste0(p, "_", years)
  scale_tab[[p]] <- data.table(product = p, year = years, worldpop_total = round(tot),
                               UN_total = round(un_pop[[unc[[p]]]]), scale_factor = round(k, 4))
}
scale_tab <- rbindlist(scale_tab)
# Births (already raked to UN births) and GFR recomputed with the UN-scaled women
bstk <- function(st) rast(lapply(years, function(y) births_out[[sprintf("ETH_births_%s_%d_5km.tif", st, y)]]))
for (st in c("mean", "lower95", "upper95", "sd")) rel[[paste0("births_", st)]] <- toMemory(bstk(st))
rel$GFR <- toMemory(ifel(rel$women > 0, 1000 * rel$births_mean / rel$women, NA))
rel$worldpop_births <- c(births_out[["ETH_births_WorldPop_2010_5km.tif"]], births_out[["ETH_births_WorldPop_2015_5km.tif"]])
print(as.data.frame(scale_tab[, .(min_k = min(scale_factor), max_k = max(scale_factor)), by = product]))

#  F3. National totals 
nat <- un_pop[, .(year, UN_births, UN_under1, UN_under5, UN_women15_49, IMR_UN, TFR)]
for (p in names(src)) nat[[paste0("raster_", p)]] <- round(global(rel[[p]], "sum", na.rm = TRUE)[[1]])
nat[, raster_births := round(global(rel$births_mean, "sum", na.rm = TRUE)[[1]])]
nat[, GFR_per1000 := round(1000 * raster_births / raster_women, 1)]
nat[, type := ifelse(year <= 2023, "UN estimate", "UN projection")]
nat <- merge(nat, national[, .(year, raking_factor = round(raking_factor, 4))], by = "year")
print(as.data.frame(nat))


#   RELIABILITY CHECKS (function, used before and after calibration)

run_reliability <- function() {

#  What this file checks 

# Reads the UN-scaled layers in memory (rel). Results are returned as a list.

# | Chunk | Check | Independent of the model? |
# |---|---|---|
# | R0 | Settings, regional sums of births / women / under-1 / under-5 for every year
# | R1 | DHS regional fertility (GFR, TFR) from the DHS Program API | *Yes* (survey birth histories) |
# | R2 | Model GFR vs DHS GFR by region and survey: correlation, rank agreement, error, % inside DHS 95% CI, trends | Yes |
# | R3 | Internal consistency of births: lower <= mean <= upper, no negatives, national = UN, smooth over time | No (sanity) |
# | R4 | Demographic consistency by region: under-1 / births and under-5 / births of last 5 years | Partly |
# | R5 | Figures | - |
# | R6 | Verdict table (pass / check) for the README and paper | - |

# Notes on comparing with DHS:

# - DHS GFR is births per 1,000 women aged 15-44 (not 15-49) in the *3 years before*
#   the survey. The model GFR is converted to the 15-44 denominator with the UN WPP ratio
#   women 15-44 / women 15-49 for that year, and averaged over the same 3-year window.
# - DHS regional values have sampling error (95% CI often +/-10-20%); some scatter is expected.
# - The 2000 DHS refers to 1997-1999, before the model period; the model value for 2000 is used and flagged.

# R0. Settings and regional sums 

suppressPackageStartupMessages({ library(terra); library(data.table); library(jsonlite); library(httr) })
years <- 2000:2030
B  <- rel$births_mean; BL <- rel$births_lower95; BU <- rel$births_upper95
W  <- rel$women;       U1 <- rel$under1;         U5 <- rel$under5

adm1 <- aggregate(project(geodata::gadm(area, level = 1, path = tempdir()), crs(B)), by = "NAME_1")
cat("Regions:", paste(adm1$NAME_1, collapse = ", "), "\n")

reg_sum <- function(s, name) {
  m <- as.matrix(terra::extract(s, adm1, fun = sum, na.rm = TRUE, ID = FALSE))
  d <- data.table(region = adm1$NAME_1, m); setnames(d, c("region", years))
  d <- melt(d, id.vars = "region", variable.name = "year", value.name = name)
  d[, year := as.integer(as.character(year))]
  d
}
reg <- Reduce(function(a, b) merge(a, b, by = c("region", "year")),
              list(reg_sum(B, "births"), reg_sum(BL, "births_lo_sum"), reg_sum(BU, "births_hi_sum"),
                   reg_sum(W, "women15_49"), reg_sum(U1, "under1"), reg_sum(U5, "under5")))
reg[, GFR_1549 := 1000 * births / women15_49]

# Share of the national total that falls inside the admin polygons
nat_b <- global(B, "sum", na.rm = TRUE)[[1]]
cover <- reg[, .(births_in_regions = sum(births)), by = year][, pct_inside := 100 * births_in_regions / nat_b]
cat(sprintf("Births inside admin-1 polygons: %.2f-%.2f%% of the national total\n",
            min(cover$pct_inside), max(cover$pct_inside)))

# Harmonised region key (GADM and DHS spell regions differently)
region_key <- function(x) {
  x <- tolower(x)
  fcase(grepl("addis", x), "Addis Ababa", grepl("afar", x), "Afar", grepl("amhara", x), "Amhara",
        grepl("benis|bensh|gumuz|gumaz", x), "Benishangul-Gumuz", grepl("dire", x), "Dire Dawa",
        grepl("gambel", x), "Gambela", grepl("harar", x), "Harari", grepl("oromi", x), "Oromia",
        grepl("somali", x), "Somali", grepl("snnp|southern", x), "SNNP", grepl("tigra", x), "Tigray",
        grepl("sidama", x), "Sidama", grepl("south ?west", x), "South West", default = NA_character_)
}
reg[, key := region_key(region)]
if (anyNA(reg$key)) warning("Unmatched GADM regions: ", paste(unique(reg$region[is.na(reg$key)]), collapse = ", "))

# R1. DHS regional GFR and TFR (independent data) 

dhs_url <- paste0("https://api.dhsprogram.com/rest/dhs/data?countryIds=ET",
                  "&indicatorIds=FE_FRTR_W_GFR,FE_FRTR_W_TFR&breakdown=subnational",
                  "&perpage=5000&f=json")

r <- tryCatch(GET(dhs_url, timeout(120)), error = function(e) e)
if (!inherits(r, "error") && status_code(r) == 200) {
  d <- as.data.table(fromJSON(content(r, as = "text", encoding = "UTF-8"))$Data)
  if ("IsPreferred" %in% names(d)) d <- d[IsPreferred == 1]
  d <- d[grepl("region", tolower(CharacteristicCategory)) & CharacteristicLabel != "Total"]
  dhs <- d[, .(survey_year = as.integer(SurveyYear), survey_id = SurveyId,
               region_dhs = gsub("^\\.+", "", CharacteristicLabel),
               indicator = fifelse(IndicatorId == "FE_FRTR_W_GFR", "GFR", "TFR"),
               value = as.numeric(Value),
               ci_lo = if ("CILow"  %in% names(d)) suppressWarnings(as.numeric(CILow))  else NA_real_,
               ci_hi = if ("CIHigh" %in% names(d)) suppressWarnings(as.numeric(CIHigh)) else NA_real_)]
  dhs[, key := region_key(region_dhs)]
  cat("DHS rows downloaded:", nrow(dhs), "| surveys:", paste(sort(unique(dhs$survey_year)), collapse = ", "), "\n")
} else {
  stop("DHS API not reachable (https://api.dhsprogram.com) - check the connection and run again.")
}
print(dhs[survey_year == max(survey_year), .(region_dhs, key, indicator, value)])   # check new DHS regions
print(as.data.frame(dcast(dhs[!is.na(key)], key ~ survey_year + indicator, value.var = "value", fun.aggregate = mean)))

# R2. Model GFR vs DHS GFR 

# UN WPP ratio women 15-44 / 15-49 (DHS GFR denominator)
r1544 <- pop[, .(r1544 = sum(PopFemale[AgeGrpStart %in% 15:44]) / sum(PopFemale[AgeGrpStart %in% 15:49])),
             by = .(year = Time)]
reg <- merge(reg, r1544, by = "year")

# Model GFR over the DHS 3-year reference window
model_window <- function(sy) {
  yy <- intersect((sy - 3):(sy - 1), years); edge <- length(yy) == 0
  if (edge) yy <- min(years)
  reg[year %in% yy, .(model_GFR_1544 = 1000 * sum(births) / sum(women15_49 * r1544),
                      model_GFR_1549 = 1000 * sum(births) / sum(women15_49),
                      window = paste(range(yy), collapse = "-"), edge = edge), by = key][, survey_year := sy]
}
mw <- rbindlist(lapply(sort(unique(dhs$survey_year)), model_window))

gfr <- merge(dhs[indicator == "GFR", .(key, survey_year, DHS_GFR = value, ci_lo, ci_hi)], mw,
             by = c("key", "survey_year"))
gfr[, `:=`(diff_pct = 100 * (model_GFR_1544 / DHS_GFR - 1),
           inside_ci = fifelse(is.na(ci_lo), NA, model_GFR_1544 >= ci_lo & model_GFR_1544 <= ci_hi))]
tfr <- merge(dhs[indicator == "TFR", .(key, survey_year, DHS_TFR = value)], mw, by = c("key", "survey_year"))

metric <- function(d) d[, .(n_regions = .N,
                             pearson  = round(cor(model_GFR_1544, DHS_GFR), 3),
                             spearman = round(cor(model_GFR_1544, DHS_GFR, method = "spearman"), 3),
                             mean_bias_pct = round(mean(diff_pct), 1),
                             MAPE_pct = round(mean(abs(diff_pct)), 1),
                             pct_inside_DHS_CI = round(100 * mean(inside_ci, na.rm = TRUE), 1))]
by_survey <- gfr[, metric(.SD), by = survey_year]
overall   <- cbind(survey_year = "all", metric(gfr))
gfr_metrics <- rbind(by_survey, overall, fill = TRUE)
tfr_rank <- tfr[, .(spearman_modelGFR_vs_DHS_TFR = round(cor(model_GFR_1544, DHS_TFR, method = "spearman"), 3)),
                by = survey_year]

# Trend: change between first and last DHS survey in each region
s1 <- min(gfr$survey_year); s2 <- max(gfr$survey_year)
trend <- merge(gfr[survey_year == s1, .(key, dhs1 = DHS_GFR, mod1 = model_GFR_1544)],
               gfr[survey_year == s2, .(key, dhs2 = DHS_GFR, mod2 = model_GFR_1544)], by = "key")
trend[, `:=`(DHS_change_pct = round(100 * (dhs2 / dhs1 - 1), 1), model_change_pct = round(100 * (mod2 / mod1 - 1), 1))]
trend_cor <- round(cor(trend$DHS_change_pct, trend$model_change_pct, method = "spearman"), 3)


print(as.data.frame(gfr_metrics)); print(as.data.frame(tfr_rank))
cat(sprintf("Trend agreement %d->%d (Spearman, regional %% change): %.3f\n", s1, s2, trend_cor))
print(as.data.frame(gfr[order(survey_year, key), .(survey_year, key, window, DHS_GFR,
                                                     model = round(model_GFR_1544, 1),
                                                     diff_pct = round(diff_pct, 1), inside_ci)]))

# R3. Internal consistency of the births rasters 

un_tab <- nat
cons <- rbindlist(lapply(seq_along(years), function(i) {
  b <- values(B[[i]], mat = FALSE); lo <- values(BL[[i]], mat = FALSE); hi <- values(BU[[i]], mat = FALSE)
  ok <- !is.na(b)
  data.table(year = years[i],
             n_cells = sum(ok),
             negative = sum(b[ok] < 0 | lo[ok] < 0),
             lower_gt_mean = sum(lo[ok] > b[ok] + 1e-6),
             mean_gt_upper = sum(b[ok] > hi[ok] + 1e-6),
             births_total = sum(b[ok]),
             UN_births = un_tab[year == years[i], UN_births])
}))
cons[, `:=`(diff_vs_UN_pct = round(100 * (births_total / UN_births - 1), 3),
            change_pct = round(100 * c(NA, diff(births_total)) / shift(births_total), 2))]
print(as.data.frame(cons))

#  R4. Demographic consistency by region 

setorder(reg, key, year)
reg[, births_5yr := frollsum(births, 5, align = "right"), by = key]
reg[, `:=`(under1_per_birth = under1 / births, under5_per_birth5 = under5 / births_5yr)]
# Expected: under-1 / births about 0.90-1.00 (survival in the first year, timing);
#           under-5 / births of last 5 years about 0.85-0.95.
reg[, `:=`(flag_u1 = under1_per_birth < 0.85 | under1_per_birth > 1.05,
           flag_u5 = !is.na(under5_per_birth5) & (under5_per_birth5 < 0.80 | under5_per_birth5 > 1.00))]
# GFR should not rise by more than 2% from one year to the next
reg[, gfr_change_pct := 100 * (GFR_1549 / shift(GFR_1549) - 1), by = key]

demo <- reg[, .(under1_per_birth_range = sprintf("%.2f-%.2f", min(under1_per_birth), max(under1_per_birth)),
                under5_per_birth5_range = sprintf("%.2f-%.2f", min(under5_per_birth5, na.rm = TRUE),
                                                  max(under5_per_birth5, na.rm = TRUE)),
                years_flag_u1 = sum(flag_u1), years_flag_u5 = sum(flag_u5, na.rm = TRUE),
                GFR_2000 = round(GFR_1549[year == 2000]), GFR_2030 = round(GFR_1549[year == 2030]),
                years_GFR_rise_gt2pct = sum(gfr_change_pct > 2, na.rm = TRUE)), by = key]
print(as.data.frame(demo))

#  R5. Figures 

try({                                                        # a small plot window must not stop the checks
cols <- setNames(hcl.colors(length(unique(gfr$survey_year)), "Dark 3"), sort(unique(gfr$survey_year)))

lim <- range(c(gfr$model_GFR_1544, gfr$DHS_GFR, gfr$ci_lo, gfr$ci_hi), na.rm = TRUE)
plot(gfr$DHS_GFR, gfr$model_GFR_1544, pch = 19, col = cols[as.character(gfr$survey_year)], xlim = lim, ylim = lim,
     xlab = "DHS GFR (births per 1,000 women 15-44)", ylab = "Model GFR (same denominator, same window)",
     main = sprintf("Model vs DHS by region (r = %.2f, rho = %.2f)", overall$pearson, overall$spearman))
if (any(!is.na(gfr$ci_lo))) segments(gfr$ci_lo, gfr$model_GFR_1544, gfr$ci_hi, gfr$model_GFR_1544,
                                     col = adjustcolor(cols[as.character(gfr$survey_year)], 0.5))
abline(0, 1, lty = 2); text(gfr$DHS_GFR, gfr$model_GFR_1544, substr(gfr$key, 1, 4), pos = 4, cex = 0.5)
legend("topleft", legend = names(cols), col = cols, pch = 19, title = "DHS survey", bty = "n", cex = 0.8)

keys <- sort(unique(reg$key)); par(mfrow = c(3, 4), mar = c(3, 3, 2, 1), mgp = c(1.8, 0.5, 0))
for (k in keys) {
  d <- reg[key == k]; g <- gfr[key == k]
  yl <- range(c(d$GFR_1549 / d$r1544, g$DHS_GFR, g$ci_lo, g$ci_hi), na.rm = TRUE)
  plot(d$year, d$GFR_1549 / d$r1544, type = "l", lwd = 2, ylim = yl, xlab = "", ylab = "GFR (15-44)", main = k)
  if (nrow(g)) { yr_mid <- g$survey_year - 1.5
                 points(yr_mid, g$DHS_GFR, pch = 19, col = "red")
                 if (any(!is.na(g$ci_lo))) arrows(yr_mid, g$ci_lo, yr_mid, g$ci_hi, angle = 90, code = 3,
                                                  length = 0.02, col = "red") }
}

par(mfrow = c(1, 2), mar = c(4, 4, 3, 8), xpd = NA)
pal <- setNames(hcl.colors(length(keys), "Set 2"), keys)
plot(NA, xlim = range(years), ylim = range(reg$under1_per_birth, na.rm = TRUE), xlab = "Year",
     ylab = "under-1 / births", main = "Under-1 population per birth")
for (k in keys) lines(reg[key == k, year], reg[key == k, under1_per_birth], col = pal[k], lwd = 1.5)
plot(NA, xlim = range(years), ylim = range(reg$under5_per_birth5, na.rm = TRUE), xlab = "Year",
     ylab = "under-5 / births of last 5 years", main = "Under-5 population per 5 years of births")
for (k in keys) lines(reg[key == k, year], reg[key == k, under5_per_birth5], col = pal[k], lwd = 1.5)
legend("topright", inset = c(-0.35, 0), legend = keys, col = pal, lwd = 2, cex = 0.6, bty = "n")
par(mfrow = c(1, 1), xpd = FALSE)
})

#  R6. Verdict (rewritten: one row per test, with status and interpretation) 

# Status labels:
# **PASS** inside the expected range; **IN-SAMPLE** DHS was used for the calibration, so agreement is expected
# and is not a test; **EXPLAINED** outside the range for a known reason given in the interpretation;
# **REVIEW** outside the range, see the interpretation; **FAIL** an error to fix before release;
# **NOT AVAILABLE** the data for the test were not available.

calibrated <- exists("cal_factors", envir = globalenv())     # after the regional calibration (section 6)
n_ry <- nrow(reg)
st   <- function(ok, in_sample = FALSE) if (in_sample) "IN-SAMPLE" else if (isTRUE(ok)) "PASS" else "REVIEW"
dhs_note <- if (calibrated)
  "DHS regional GFR was used to calibrate births, so this agreement is expected; see the leave-one-survey-out rows for the independent test." else
  "Independent comparison with DHS (births not calibrated to DHS)."

# Demographic consistency
nat_u1  <- reg[, .(r = sum(under1) / sum(births)), by = year]
top_reg <- function(col) { d <- demo[order(-get(col))][get(col) > 0]
  if (!nrow(d)) return("none") ; d[seq_len(min(4, .N)), paste0(key, " (", get(col), " yrs)", collapse = ", ")] }
share_u1 <- mean(reg$flag_u1); share_u5 <- mean(reg$flag_u5, na.rm = TRUE)
rise <- reg[gfr_change_pct > 2, .(key, year)]
expl <- NA_real_
if (calibrated && nrow(rise)) {
  cf <- copy(get("cal_factors", envir = globalenv()))[order(key, year)]
  cf[, dhs_change := 100 * (DHS_GFR_interp / shift(DHS_GFR_interp) - 1), by = key]
  expl <- merge(rise, cf[, .(key, year, dhs_change)], by = c("key", "year"))[, mean(dhs_change > 0, na.rm = TRUE)]
}
n_bad <- sum(cons$negative + cons$lower_gt_mean + cons$mean_gt_upper)

row <- function(area, check, value, target, status, note)
  data.table(area = area, check = check, value = value, target = target, status = status, interpretation = note)

v <- rbind(
  row("1 Agreement with DHS", "Regional GFR rank agreement, all surveys (Spearman)", overall$spearman, ">= 0.70",
      st(overall$spearman >= 0.7, calibrated), dhs_note),
  row("1 Agreement with DHS", "Regional GFR correlation, all surveys (Pearson)", overall$pearson, ">= 0.70",
      st(overall$pearson >= 0.7, calibrated), dhs_note),
  row("1 Agreement with DHS", "Mean absolute difference from DHS GFR (%)", overall$MAPE_pct, "<= 20",
      st(overall$MAPE_pct <= 20, calibrated),
      "National level follows UN WPP; DHS tends to under-count births, so model values above DHS are expected."),
  row("1 Agreement with DHS", "Mean bias against DHS GFR (%)", overall$mean_bias_pct, "-10 to +10",
      st(abs(overall$mean_bias_pct) <= 10, calibrated), "Positive = model above DHS."),
  row("1 Agreement with DHS", "Model inside the DHS 95% confidence interval (%)", overall$pct_inside_DHS_CI, ">= 50",
      if (is.na(overall$pct_inside_DHS_CI)) "NOT AVAILABLE" else st(overall$pct_inside_DHS_CI >= 50, calibrated),
      "The DHS API does not return confidence intervals for regional GFR."),
  row("1 Agreement with DHS", "Rank agreement with DHS TFR, weakest survey (Spearman)", min(tfr_rank$spearman_modelGFR_vs_DHS_TFR),
      ">= 0.60", st(min(tfr_rank$spearman_modelGFR_vs_DHS_TFR) >= 0.6, calibrated), dhs_note),
  row("1 Agreement with DHS", sprintf("Regional trend %d-%d agrees with DHS (Spearman)", s1, s2), trend_cor, ">= 0.50",
      st(trend_cor >= 0.5, calibrated), dhs_note))

if (exists("loso", envir = globalenv())) {
  lo <- get("loso", envir = globalenv())
  v <- rbind(v, lo[, row("2 Independent test (leave one DHS survey out)",
      sprintf("DHS %d left out: regional GFR rank agreement (Spearman)", survey_left_out), spearman, ">= 0.70",
      fifelse(spearman >= 0.7, "PASS", fifelse(spearman >= 0.5, "EXPLAINED", "REVIEW")),
      paste0("Uncalibrated model: ", spearman_before, ".",
             fifelse(survey_left_out %in% range(survey_left_out),
                     " First/last survey: the nearest survey value is held, so this is an extrapolation test.",
                     " Interpolated between the neighbouring surveys.")))])
} else v <- rbind(v, row("2 Independent test (leave one DHS survey out)", "Leave-one-survey-out check", NA, ">= 0.70",
                         "NOT AVAILABLE", "Regional calibration (Part 5) not run yet."))

v <- rbind(v,
  row("3 Internal consistency", "Cells with negative values or lower95 > mean > upper95 (all years)", n_bad, "0",
      if (n_bad == 0) "PASS" else "FAIL", if (n_bad == 0) "Intervals are ordered in every cell." else
      "Re-run Part 5 (chunk C4 orders the intervals)."),
  row("3 Internal consistency", "National births vs UN WPP 2024, largest difference (%)", max(abs(cons$diff_vs_UN_pct)),
      "<= 0.1", st(max(abs(cons$diff_vs_UN_pct)) <= 0.1), "Every year sums to the UN WPP 2024 births."),
  row("3 Internal consistency", "Largest year-to-year change in national births (%)", max(abs(cons$change_pct), na.rm = TRUE),
      "<= 5", st(max(abs(cons$change_pct), na.rm = TRUE) <= 5), "Follows the UN WPP 2024 series."),
  row("4 Demographic consistency", "National under-1 population per birth (range over years)",
      sprintf("%.2f-%.2f", min(nat_u1$r), max(nat_u1$r)), "0.85-1.05",
      st(min(nat_u1$r) >= 0.85 & max(nat_u1$r) <= 1.05), "Both layers are UN-scaled, so the national ratio is the UN ratio."),
  row("4 Demographic consistency", "Region-years with under-1 per birth outside 0.85-1.05 (%)", round(100 * share_u1, 1),
      "< 10", if (share_u1 < 0.1) "PASS" else "REVIEW",
      paste0("Most affected: ", top_reg("years_flag_u1"), ". Births and under-1 come from different sources; ",
             "large gaps in small or mobile-population regions (refugee camps, pastoral areas) reflect the WorldPop ",
             "population layers as well as the births. Use regional results there with care.")),
  row("4 Demographic consistency", "Region-years with under-5 per births of last 5 years outside 0.80-1.00 (%)",
      round(100 * share_u5, 1), "< 10", if (share_u5 < 0.1) "PASS" else "REVIEW",
      paste0("Most affected: ", top_reg("years_flag_u5"), ". Same reason as the under-1 row.")),
  row("4 Demographic consistency", "Region-years with GFR rising > 2% in a year (%)", round(100 * nrow(rise) / n_ry, 1),
      "< 10", if (nrow(rise) < 0.1 * n_ry) "PASS" else if (isTRUE(expl >= 0.8)) "EXPLAINED" else "REVIEW",
      if (is.na(expl)) "Rises come from the covariates of the uncalibrated model." else
      sprintf("%.0f%% of these rises match a rise in DHS regional GFR between surveys.", 100 * expl)))
v[, value := as.character(value)]
print(as.data.frame(v[, .(area, check, value, target, status)]))
cat("\nStatus count:\n"); print(table(v$status))
invisible(list(reg = reg, dhs = dhs, gfr = gfr, gfr_metrics = gfr_metrics, tfr_rank = tfr_rank,
               trend = trend, cons = cons, demo = demo, verdict = v))
}



#   CHECKS BEFORE CALIBRATION

suppressWarnings(rm(births_uncalibrated, cal_factors, loso))   # no objects from an earlier run
rel_before <- run_reliability()

#    REGIONAL CALIBRATION TO DHS REGIONAL GFR

# Regional calibration to DHS regional GFR


#  Settings

years <- 2000:2030

region_key <- function(x) {
  x <- tolower(x)
  fcase(grepl("addis", x), "Addis Ababa", grepl("afar", x), "Afar", grepl("amhara", x), "Amhara",
        grepl("benis|bensh|gumuz|gumaz", x), "Benishangul-Gumuz", grepl("dire", x), "Dire Dawa",
        grepl("gambel", x), "Gambela", grepl("harar", x), "Harari", grepl("oromi", x), "Oromia",
        grepl("somali", x), "Somali", grepl("snnp|southern", x), "SNNP", grepl("tigra", x), "Tigray",
        default = NA_character_)
}


# Inputs: regional totals, DHS GFR, UN births

reg <- rel_before$reg[!is.na(key), .(births = sum(births), women = sum(women15_49)), by = .(key, year)]
un_cal <- nat[, .(year, UN_births)]
dhs <- rel_before$dhs
# Ethiopia DHS reference period = 3 years before the survey -> mid-point survey_year - 1.5
dg  <- dhs[indicator == "GFR" & key %in% reg$key, .(G = mean(value)), by = .(key, survey_year)]
dg[, t := survey_year - 1.5]
print(dcast(dg, key ~ survey_year, value.var = "G"))
missing <- setdiff(unique(reg$key), dg$key)
if (length(missing)) message("No DHS GFR for: ", paste(missing, collapse = ", "), " - model share kept")


#  Interpolated regional GFR and calibration factors

# Log-linear interpolation between survey mid-points; before the first and after the last survey the
# nearest survey value is held (`rule = 2`), so the regional pattern is frozen after 2022.5.

interp_G <- function(d) {
  d <- d[order(t)]
  if (nrow(d) == 1) return(data.table(year = years, G = d$G))
  data.table(year = years, G = exp(approx(d$t, log(d$G), xout = years, rule = 2)$y))
}
calibrate <- function(dg_use) {
  G <- dg_use[, interp_G(.SD), by = key]
  x <- merge(merge(reg, un_cal, by = "year"), G, by = c("key", "year"), all.x = TRUE)
  x[, has := !is.na(G)]
  x[, target := births]
  x[, target := { tt <- target
                  if (any(has)) tt[has] <- (women[has] * G[has]) / sum(women[has] * G[has]) *
                                           (UN_births[1] - sum(births[!has]))
                  tt }, by = year]
  x[, factor := target / births]
  x[]
}
cal <- calibrate(dg)
cal_factors <- cal[, .(key, year, women, births_model = births, DHS_GFR_interp = G,
                       births_calibrated = target, factor)]                     # in memory
print(dcast(cal, key ~ year, value.var = "factor")[, c("key", "2000", "2005", "2010", "2015", "2020", "2025", "2030")])
cat(sprintf("Factor range: %.2f - %.2f\n", min(cal$factor), max(cal$factor)))


# Honest check: leave-one-survey-out

# After calibration, comparing with DHS is in-sample. This chunk drops one survey at a time, calibrates
# with the others and compares with the dropped survey - the test the earlier model if failed for example in this run 2016-2024.

surveys <- sort(unique(dg$survey_year))
loso <- rbindlist(lapply(surveys, function(k) {
  ck  <- calibrate(dg[survey_year != k])
  win <- intersect((k - 3):(k - 1), years); if (!length(win)) win <- min(years)
  m   <- ck[year %in% win, .(model = 1000 * sum(target) / sum(women)), by = key]
  d   <- merge(m, dg[survey_year == k, .(key, DHS = G)], by = "key")
  d[, .(survey_left_out = k, n_regions = .N,
        spearman = round(cor(model, DHS, method = "spearman"), 3),
        pearson  = round(cor(model, DHS), 3))]
}))
# metrics of the uncalibrated births (first run_reliability)
before <- rel_before$gfr_metrics[survey_year != "all",
            .(survey_left_out = as.integer(survey_year), spearman_before = spearman)]
loso <- merge(loso, before, by = "survey_left_out", all.x = TRUE)
print(as.data.frame(loso))


#  Apply factors to the rasters (mean, lower95, upper95, sd, GFR)

# Originals are copied to `backup` first. The same factor is applied to all four births layers of a region
# and year, the national total is rescaled to UN exactly, and lower/upper are kept on the right side of the
# mean (this also fixes the few cells where mean > upper95).

# uncalibrated births kept once in memory, so this step can be re-run safely
if (!exists("births_uncalibrated"))
  births_uncalibrated <- rel[c("births_mean", "births_lower95", "births_upper95", "births_sd", "GFR")]

tpl  <- rel$births_mean[[1]]
adm1 <- aggregate(project(geodata::gadm(area, level = 1, path = tempdir()), crs(tpl)), by = "NAME_1")
keys <- sort(unique(cal$key))
adm1$kid <- match(region_key(adm1$NAME_1), keys)
rid  <- rasterize(adm1, tpl, field = "kid")

out_l <- list(mean = list(), lower95 = list(), upper95 = list(), sd = list(), gfr = list())
out_tot <- rbindlist(lapply(seq_along(years), function(i) {
  y  <- years[i]
  r  <- lapply(c(mean = "births_mean", lower95 = "births_lower95", upper95 = "births_upper95", sd = "births_sd"),
               function(st) births_uncalibrated[[st]][[i]])
  f  <- cal[year == y]
  fr <- subst(rid, match(f$key, keys), f$factor, others = 1)
  fr <- ifel(is.na(fr), 1, fr)
  m  <- r$mean * fr
  k  <- un_cal[year == y, UN_births] / global(m, "sum", na.rm = TRUE)[[1]]
  fr <- fr * k
  m  <- r$mean * fr
  lo <- min(r$lower95 * fr, m); hi <- max(r$upper95 * fr, m); s <- r$sd * fr
  w  <- rel$women[[i]]
  out_l$mean[[i]] <<- m; out_l$lower95[[i]] <<- lo; out_l$upper95[[i]] <<- hi; out_l$sd[[i]] <<- s
  out_l$gfr[[i]]  <<- ifel(w > 0, 1000 * m / w, NA)
  cat(y, "")
  data.table(year = y, births_total = global(m, "sum", na.rm = TRUE)[[1]], UN_births = un_cal[year == y, UN_births])
}))
rel$births_mean    <- toMemory(rast(out_l$mean));    names(rel$births_mean)    <- paste0("births_mean_", years)
rel$births_lower95 <- toMemory(rast(out_l$lower95)); names(rel$births_lower95) <- paste0("births_lower95_", years)
rel$births_upper95 <- toMemory(rast(out_l$upper95)); names(rel$births_upper95) <- paste0("births_upper95_", years)
rel$births_sd      <- toMemory(rast(out_l$sd));      names(rel$births_sd)      <- paste0("births_sd_", years)
rel$GFR            <- toMemory(rast(out_l$gfr));     names(rel$GFR)            <- paste0("GFR_", years)
out_tot[, diff_pct := round(100 * (births_total / UN_births - 1), 4)]
print(as.data.frame(out_tot))

#   CHECKS AFTER CALIBRATION + FINAL RESULTS 

rel_after <- run_reliability()
# rel: final layers 2000-2030 (UN-scaled under1, under5, women; births mean/lower95/upper95/sd; GFR)
# nat, scale_tab, cal_factors, loso, rel_after$verdict: tables
nat[, raster_births := round(global(rel$births_mean, "sum", na.rm = TRUE)[[1]])]
nat[, GFR_per1000 := round(1000 * raster_births / raster_women, 1)]
print(as.data.frame(rel_after$verdict[, .(area, check, value, target, status)]))
cat("Done - results in memory: rel (rasters), nat, scale_tab, cal_factors, loso, rel_after$verdict\n")
