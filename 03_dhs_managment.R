
## This code does not include DHS or GBD data. Their owners do not allow them to be shared, so you need to download both yourself before running this file.

## **DHS data.** Register at https://dhsprogram.com and request access to the Ethiopia surveys (EDHS 2000, 2005, 2011, 2016, EMDHS 2019 and DHS 2024) or your study area. Download the Births Recode (BR) and GPS (GE) files, prepare them, and load them into R. Then run this file.

## **GBD data.** Register at https://ghdx.healthdata.org and accept the IHME non-commercial user agreement. Download the GBD rasters (education, WASH, water, HIV, diarrhoea, anaemia, stunting, DPT1, DPT3, exclusive breastfeeding and severe wasting), save them on your computer, and point R to their folder. Then run this file.

## **Covariates and births.** This file continues from the two earlier scripts of this software: 01_covariates_5km.R (covariates) and 02_births_5km.R (births).
## - *Other countries or study areas:* run 01_covariates_5km.R and 02_births_5km.R first for your own study area, then run this file.
## - *Ethiopia (this work):* those two scripts have already been run, and their outputs are published on Zenodo. Running all three scripts in one R session needs more memory than most computers have, so this file downloads the ready covariate rasters from Zenodo instead. Every input used in this work is shared on Zenodo except the DHS and GBD source data. Boundaries are downloaded automatically.


#   LIBRARIES, OPTIONS, SEED
#   Run once at the start of the session.
#   All packages must already be installed.


suppressPackageStartupMessages({
# Core data processing 
  library(haven)          # Read DHS .dta files
  library(dplyr)          # Data manipulation
  library(tidyr)          # Data reshaping
  library(purrr)          # Functional programming
  library(stringr)        # String manipulation
  library(data.table)     # Fast data frames
  library(tidyverse)      # ggplot2, readr, tibble, etc.
#  Spatial  
  library(terra)          # Raster processing
  library(sf)             # Vector spatial data
  library(exactextractr)  # Raster extraction over polygons
  library(geodata)
#  Statistical & survival 
  library(survival)         # Cox models
  library(randomForestSRC)  # Random Survival Forest
  library(gbm)              # Gradient boosting
  library(pec)              # Prediction error curves
  library(Hmisc)            # C-index (rcorr.cens)
  library(survivalROC)      # Time-dependent ROC
#  Diagnostics & statistics 
  library(moments)        # Skewness, kurtosis
  library(e1071)          # Extra skewness / kurtosis
  library(car)            # VIF
  library(corrr)          # Correlation analysis
#  ROC & evaluation 
  library(pROC)           # ROC curves
  library(timeROC)        # Time-dependent ROC
#  Visualisation  
  library(ggplot2)        # Plotting
  library(corrplot)       # Correlation plots
#   INLA stack 
  library(INLA)
  library(fmesher)
#  Machine learning 
  library(lightgbm)
  library(glmnet)
  library(ranger)
  library(quadprog)
#  Spatial graph / sparse matrices 
  library(spdep)
  library(Matrix)
  library(mgcv)
#  Matching / graph 
  library(fastLink)
  library(igraph)
#  I/O 
  library(jsonlite)
  library(writexl)
  library(curl)
})

#    NATIONAL BOUNDARY + 5-KM TEMPLATE GRID  (in memory)
# Template definition (change these for another study area)
TARGET_CRS    <- "EPSG:32637"            # UTM zone 37N (Ethiopia)  you can change based on your study areas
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


#===============================================================================
# DHS Cross-Survey Record Linkage Module: 
# Deterministic and Bayesian Fellegi–Sunter Matching with Unique-Survey Union-Find Grouping
#===============================================================================

#  CONFIG: DHS and GBD data
#  These two sources cannot be shared with this code. Download them manually
#  from their sources, then call them here by setting the two lines below.
#   DHS : https://dhsprogram.com  - Ethiopia BR + GE files (2000, 2005, 2011,
#         2016, 2019, 2024), prepared as one .rds file (dhs_all.rds)
#   GBD : https://ghdx.healthdata.org - 11 rasters, one sub-folder each
#         (education, wash, water, hiv, diarrhea, Anaemia, stunting,
#          dpt1, dpt3, ebf, wast)
if (!exists("dhs_file")) stop("Set dhs_file <- \"path/to/your/dhs_all.rds\" before running this script")
if (!exists("gbd_root")) stop("Set gbd_root <- \"path/to/your/GBD/folder\" before running this script")

if (!file.exists(dhs_file))
  stop("DHS file not found: ", dhs_file,
       "\nDownload the DHS data from https://dhsprogram.com and set dhs_file.", call. = FALSE)
if (!dir.exists(gbd_root))
  stop("GBD folder not found: ", gbd_root,
       "\nDownload the GBD data from https://ghdx.healthdata.org and set gbd_root.", call. = FALSE)

cfg <- list(dhs_all_rds = dhs_file,                              # used by the chunks below
            gbd_root    = gbd_root,
            zenodo_zip  = file.path(tempdir(), "zenodo_zips"))   # Zenodo covariates, deleted when R closes
dir.create(cfg$zenodo_zip, showWarnings = FALSE)

# Session-level options 
options(timeout          = 600,
        scipen           = 999,
        stringsAsFactors = FALSE)

#  Reproducibility 
set.seed(123)

#  INLA thread safety 
inla.setOption(blas.num.threads = 1L)
inla.setOption(num.threads      = "1:1")

#  terra memory management 
terraOptions(memfrac = 0.2, progress = 0)

#  Sanity check 
pkgs <- c("haven","dplyr","tidyr","purrr","stringr","data.table","tidyverse",
          "terra","sf","exactextractr",
          "survival","randomForestSRC","gbm","pec","Hmisc","survivalROC",
          "moments","e1071","car","corrr",
          "pROC","timeROC",
          "ggplot2","corrplot",
          "INLA","fmesher",
          "lightgbm","glmnet","ranger","quadprog",
          "spdep","Matrix","mgcv",
          "fastLink","igraph",
          "jsonlite","writexl","curl")
cat("[CHUNK 0] Package check:\n")
for (p in pkgs) {
  ver <- tryCatch(as.character(packageVersion(p)), error = function(e) "MISSING")
  cat(sprintf("  %-18s : %s\n", p, ver))
}
cat("\n[CHUNK 0] Ready.\n")
set.seed(123)
DHS_all <- readRDS(cfg$dhs_all_rds)


# ----- Conversion from Ethiopian Calendar to Gregorian Birth Year (For DHS 2000, 2005, 2011, 2016, 2019) — the +7/+8 rule paragraph ----

# CONVERT ETHIOPIAN BIRTH YEAR TO GREGORIAN (GC)
# Surveys: 2000, 2005, 2011, 2016, 2019 (EC) -> convert
# Survey:  2024 (GC) -> already Gregorian, keep as is
# Rule (exact DOB unknown; month-level resolution only):
#   EC months 1-4  (Meskerem 1  - Tahsas 30)  -> GC = EC + 7
#   EC months 5-13 (Tir 1       - Pagume 5/6) -> GC = EC + 8
DHS_all$gc_birth_year <- DHS_all$b2
need_conversion <- DHS_all$DHS_year != 2024 & !is.na(DHS_all$b1)
DHS_all$gc_birth_year[need_conversion] <- ifelse(
  DHS_all$b1[need_conversion] >= 1 & DHS_all$b1[need_conversion] <= 4,
  DHS_all$b2[need_conversion] + 7,   # EC months 1-4 -> GC year + 7
  DHS_all$b2[need_conversion] + 8    # EC months 5-13 -> GC year + 8
)

# CONVERT BIRTH YEAR FROM ETHIOPIAN CALENDAR (EC) TO GREGORIAN CALENDAR (GC)
# Surveys: 2000, 2005, 2011, 2016, 2019 -> EC -> convert to GC
# 2024 -> GC -> keep as is
# DHS BR variables:
#   v010 = Mother's/respondent's year of birth
#   v011 = Mother's/respondent's date of birth (CMC)
# Initialize GC mother's birth year
DHS_all$gc_mother_birth_year <- DHS_all$v010

# Obtain mother's birth month
# v011 is the DHS Century Month Code (CMC).
# Convert CMC to month using modul 12.
# Standard DHS CMC:
#   month = ((CMC - 1) %% 12) + 1
DHS_all$mother_birth_month <- ifelse(
  !is.na(DHS_all$v011),
  ((DHS_all$v011 - 1) %% 12) + 1,
  NA
)

need_conversion_mother <- DHS_all$DHS_year != 2024 &
  !is.na(DHS_all$v010) &
  !is.na(DHS_all$mother_birth_month)

DHS_all$gc_mother_birth_year[need_conversion_mother] <- ifelse(
  DHS_all$mother_birth_month[need_conversion_mother] >= 1 &
    DHS_all$mother_birth_month[need_conversion_mother] <= 4,
  DHS_all$v010[need_conversion_mother] + 7,
  DHS_all$v010[need_conversion_mother] + 8
)

#---- Substituting Analysis Period and Preparing Year-Specific DHS Data set ----
# Year-by-year processing (avoids memory limits):
# data restricted to births from 2000 onward; one birth year is processed at a time,
# and the same steps are repeated for each year.
# Keeps: child and maternal variables (sex, birth order, ...), survival variables
# (survival status, age at death, age in months) and GPS coordinates for covariate extraction.
# Missing-value check identifies variables to impute later.
# Restrict dataset to analysis period (year >= 2000)

nrow(DHS_all)
data1 <- DHS_all[DHS_all$gc_birth_year >= 2000, ]
nrow(data1)
nrow(DHS_all)-nrow(data1)

#---- Recode survival status for survival analysis: ----
# DHS b5 = 1 alive, 0 dead  ->  event = 1 death, 0 alive/censored
table(DHS_all$b5)
data1$event <- ifelse(data1$b5 == 0, 1,
                      ifelse(data1$b5 == 1, 0, data1$b5))
table(data1$event)

# for neonatal mortality
data1 <- data1 %>%
  mutate(
    neonatal = case_when(
      event == 1 & b6 >= 100 & b6 <= 128 ~ 1,
      event == 1 & b6 > 128 ~ 0,
      event == 0 ~ 0,
      TRUE ~ NA_real_
    ),
    neonatal = factor(
      neonatal,
      levels = c(0, 1),
      labels = c("No", "Yes")
    ))  
table(data1$neonatal, useNA = "ifany")

data1$neonatal<-as.numeric(data1$neonatal)
data1$neonatal[data1$neonatal==1]<-0
data1$neonatal[data1$neonatal==2]<-1
table(data1$neonatal, useNA = "ifany")
data1$iid <- seq_len(nrow(data1))

# Define your desired variables for DHS_data1 (including iid)
vars_DHS1 <- c(
  "iid","b4","v025","v201","b0","b5","b6","b7","b3","b8","b19",
  "dhsregna","latnum","longnum","event","neonatal","b5_ori",
  "gc_birth_year","gc_mother_birth_year","DHS_year",
  "b1","b2","bord","v212","v221","v215","v511","v531","m13",
  "v005","v008","v010","v011","v021","v022","v023","v024",
  "v106","v107","v113","v116","v119","v120","v190",
  "b11","b17","b18",
  "v006","v007","v008a","v009","v012","v016","v018",
  "hw1",
  "m1","m4","m15","m17","m18","m19",
  "v202","v203","v204","v205","v206","v207",
  "caseid","bidx"
)
# Keep only those that actually exist in data1
existing_vars <- intersect(vars_DHS1, names(data1))
# Check if any are missing
missing_vars <- setdiff(vars_DHS1, existing_vars)
if (length(missing_vars) > 0) {
  warning("These variables are missing: ", paste(missing_vars, collapse = ", "))
}
# Create DHS_data1 with the existing variables
DHS_data1 <- data1[, existing_vars]
# Create DHS_data2: iid + all columns NOT in DHS_data1
# (We exclude the columns we used in DHS_data1)
cols_DHS2 <- setdiff(names(data1), existing_vars)
# But we must keep 'iid' in both, so add it back
DHS_data2 <- data1[, c("iid", cols_DHS2)]


#---- Alignment of Survival Status with Under-Five Risk Definition ----

# Under-five risk definition (death before 60 months):
# age at death b7 > 59  -> treated as alive (non-event)
# missing b7            -> set to 61 (beyond the under-five window)
# check: no missing values left in b5 and b7
# Recode children older than 59 months as non-events
over_59 <- which(!is.na(DHS_data1$b7) & DHS_data1$b7 > 59)
if (length(over_59) > 0) {
  DHS_data1$event[over_59] <- 0
}
# Assign age >60 months for missing age values
if (any(is.na(DHS_data1$b7))) {
  DHS_data1$b7[is.na(DHS_data1$b7)] <- 61
}
table(DHS_data1$b5)
table(DHS_data1$event)
table(DHS_data1$neonatal)


#---- Annual Sample Size and Mortality Summary ----

# Diagnostic: children and deaths by GC birth year
# b5     = deaths after the under-five alignment
# b5_ori = deaths as originally coded in DHS
DHS_data1$b5_ori<-1-DHS_data1$b5

# Annual sample size and mortality summaries
year_counts <- table(DHS_data1$gc_birth_year)
death_counts_U5  <- tapply(DHS_data1$event, DHS_data1$gc_birth_year, sum, na.rm = TRUE)
death_counts<- tapply(DHS_data1$b5_ori, DHS_data1$gc_birth_year, sum, na.rm = TRUE)
death_counts_NEO <- tapply(DHS_data1$neonatal, DHS_data1$gc_birth_year, sum, na.rm = TRUE)
samples_table <- data.frame(
  year = as.numeric(names(year_counts)),
  n_samples = as.vector(year_counts),
  n_deaths_any_age = as.vector(death_counts[names(year_counts)]),
  n_deaths_U5 = as.vector(death_counts_U5[names(year_counts)]),
  n_deaths_NEO= as.vector(death_counts_NEO[names(year_counts)])
)
print(samples_table)
samples_table <- DHS_data1 %>%
  group_by(gc_birth_year) %>%
  summarise(
    n_samples = n(),
    n_deaths_original = sum(b5_ori, na.rm = TRUE),
    n_deaths_U5 = sum(event, na.rm = TRUE),
    n_deaths_neonatal = sum(neonatal, na.rm=TRUE),
    .groups = "drop"
  )

# identify the missing 
na_counts <- colSums(is.na(DHS_data1))
print(na_counts[na_counts > 0])

#  CREATE GREGORIAN CHILD BIRTH YEAR
DHS_data1$gc_birth_year <- DHS_data1$b2

# Convert Ethiopian-calendar birth year to
# Gregorian birth year for surveys requiring it.
# b1 = birth month
# b2 = birth year
idx_ec <- DHS_data1$DHS_year != 2024 &
  !is.na(DHS_data1$b1) &
  !is.na(DHS_data1$b2)

DHS_data1$gc_birth_year[idx_ec & DHS_data1$b1 %in% 1:4] <-
  DHS_data1$b2[idx_ec & DHS_data1$b1 %in% 1:4] + 7

DHS_data1$gc_birth_year[idx_ec & DHS_data1$b1 %in% 5:13] <-
  DHS_data1$b2[idx_ec & DHS_data1$b1 %in% 5:13] + 8

# 2024 observations retained on their existing year scale
idx_2024 <- DHS_data1$DHS_year == 2024 &
  !is.na(DHS_data1$b2)

DHS_data1$gc_birth_year[idx_2024] <-
  DHS_data1$b2[idx_2024]
cat("\nChild birth-year distribution:\n")
print(table(DHS_data1$gc_birth_year, useNA = "ifany"))



# CrEATE GREGORIAN MATERNAL BIRTH YEAR
DHS_data1$gc_mother_birth_year <- DHS_data1$v010

# Mother birth CMC
# v011 = century month code
if ("v011" %in% names(DHS_data1)) {
  DHS_data1$mother_birth_year_from_cmc <-
    floor((as.numeric(DHS_data1$v011) - 1) / 12) + 1900
  
  DHS_data1$mother_birth_month_from_cmc <-
    ((as.numeric(DHS_data1$v011) - 1) %% 12) + 1
  
}

# Existing EC to GC conversion where required
if ("v011" %in% names(DHS_data1)) {
  mother_month <- DHS_data1$mother_birth_month_from_cmc
  
  idx_mother_ec <-
    DHS_data1$DHS_year != 2024 &
    !is.na(DHS_data1$v010) &
    !is.na(mother_month)
  
  DHS_data1$gc_mother_birth_year[
    idx_mother_ec & mother_month %in% 1:4
  ] <-
    DHS_data1$v010[
      idx_mother_ec & mother_month %in% 1:4
    ] + 7
  
  DHS_data1$gc_mother_birth_year[
    idx_mother_ec & mother_month %in% 5:12
  ] <-
    DHS_data1$v010[
      idx_mother_ec & mother_month %in% 5:12
    ] + 8
}

# 2024 retained as recorded
idx_2024_mother <-
  DHS_data1$DHS_year == 2024 &
  !is.na(DHS_data1$v010)

DHS_data1$gc_mother_birth_year[idx_2024_mother] <-
  DHS_data1$v010[idx_2024_mother]

cat("\nMaternal birth-year summary:\n")
print(
  DHS_data1 %>%
    group_by(DHS_year) %>%
    summarise(
      n = n(),
      mean_mother_birth_year =
        mean(gc_mother_birth_year, na.rm = TRUE),
      min_mother_birth_year =
        min(gc_mother_birth_year, na.rm = TRUE),
      max_mother_birth_year =
        max(gc_mother_birth_year, na.rm = TRUE),
      .groups = "drop"
    )
)

# RESTRICT TO RELEVANT CHILD BIRTH YEARS + SEQUENTIAL iid
data1 <- DHS_data1 %>%
  filter(
    !is.na(gc_birth_year),
    gc_birth_year >= 2000 & gc_birth_year <= 2024
  )

cat("\nOriginal observations:", nrow(DHS_data1), "\n")
cat("Observations after birth-year restriction:", nrow(data1), "\n")
cat("Excluded:", nrow(DHS_data1) - nrow(data1), "\n")

cat("\nSurvey-year distribution:\n")
print(table(data1$DHS_year, useNA = "ifany"))

# ensure iid is sequential 1:nrow(data1) after the filter 
data1 <- data1 %>%
  mutate(iid = seq_len(n()))
stopifnot(all(data1$iid == seq_len(nrow(data1))))
cat("\niid sequential:", all(data1$iid == seq_len(nrow(data1))), "\n")
cat("n rows:         ", nrow(data1), "\n")

#  DEFINE LINKAGE VARIABLES
id_var <- "iid"
survey_var <- "DHS_year"

# BLOCKING VARIABLES
blocking_vars <- c(
  "gc_birth_year",
  "b1"
)

# CHILD VARIABLES
child_vars <- c(
  "b4",
  "bord",
  "b0"
)

# MATERNAL VARIABLES
mother_vars <- c(
  "gc_mother_birth_year",
  "v212",
  "v221",
  "v215",
  "v511",
  "v531",
  "m13"
)

# ALL PROBABILISTIC VARIABLES
linkage_vars <- c(
  child_vars,
  mother_vars
)

# STRICT DETERMINISTIC CORE
deterministic_core <- c(
  "b4",
  "bord",
  "b0",
  "gc_mother_birth_year",
  "v212"
)

# ADDITIONAL SUPPORTING VARIABLES
deterministic_extra <- c(
  "v221",
  "v215",
  "v511",
  "v531",
  "m13"
)
required_vars <- unique(c(
  id_var,
  survey_var,
  blocking_vars,
  linkage_vars
))
missing_vars <- setdiff(
  required_vars,
  names(data1)
)
if (length(missing_vars) > 0) {
  stop(
    "Missing linkage variables: ",
    paste(missing_vars, collapse = ", ")
  )
}
cat("\nAll required linkage variables are present.\n")

#  CLEAN DHS SPECIAL MISSING CODES
special_codes <- c(
  995, 996, 997, 998, 999,
  9995, 9996, 9997, 9998, 9999
)

clean_vars <- unique(c(
  child_vars,
  mother_vars
))

for (v in clean_vars) {
  
  x <- data1[[v]]
  
  if (is.numeric(x)) {
    
    x[x %in% special_codes] <- NA
    
    data1[[v]] <- x
  }
}

cat("\nMissingness after special-code cleaning:\n")
missing_summary <- data1 %>%
  summarise(
    across(
      all_of(clean_vars),
      ~ sum(is.na(.))
    )
  ) %>%
  pivot_longer(
    everything(),
    names_to = "variable",
    values_to = "n_missing"
  ) %>%
  mutate(
    percent_missing =
      100 * n_missing / nrow(data1)
  )
print(missing_summary)
for (v in clean_vars) {
  cat("\n============================================\n")
  cat("VARIABLE:", v, "\n")
  cat("============================================\n")
  
  print(
    data1 %>%
      count(DHS_year, .data[[v]]) %>%
      arrange(DHS_year, .data[[v]]) %>%
      tail(30)
  )
}

#  CREATE BLOCKING KEY
linkage_data <- data1 %>%
  select(
    all_of(required_vars)
  ) %>%
  mutate(
    across(
      all_of(required_vars),
      ~ as.numeric(.)
    )
  ) %>%
  mutate(
    block_key = paste(
      gc_birth_year,
      b1,
      sep = "_"
    )
  )

cat("\nNumber of records:", nrow(linkage_data), "\n")

cat(
  "Records with missing block key:",
  sum(is.na(linkage_data$block_key)),
  "\n"
)

cat(
  "Number of blocks:",
  n_distinct(linkage_data$block_key, na.rm = TRUE),
  "\n"
)

# GENERATE CROSS-SURVEY CANDIDATE PAIRS
setDT(linkage_data)
candidate_pairs_list <- list()

pair_counter <- 1
years <- sort(unique(linkage_data$DHS_year))
for (i in seq_len(length(years) - 1)) {
  for (j in (i + 1):length(years)) {
    
    year_A <- years[i]
    year_B <- years[j]
    
    A <- linkage_data[
      DHS_year == year_A
    ]
    B <- linkage_data[
      DHS_year == year_B
    ]

    # Match only within identical birth-year/month block
    pairs_AB <- merge(
      A,
      B,
      by = "block_key",
      suffixes = c("_A", "_B"),
      allow.cartesian = TRUE
    )
    if (nrow(pairs_AB) > 0) {
      pairs_AB <- pairs_AB[
        iid_A != iid_B
      ]
      candidate_pairs_list[[pair_counter]] <- pairs_AB
      
      pair_counter <- pair_counter + 1
    }
  }
}

candidate_pairs <- rbindlist(
  candidate_pairs_list,
  use.names = TRUE,
  fill = TRUE
)
cat("\n================================================\n")
cat("CANDIDATE PAIRS\n")
cat("================================================\n")
cat(
  "Total candidate pairs:",
  format(nrow(candidate_pairs), big.mark = ","),
  "\n"
)
cat(
  "Same-survey pairs:",
  sum(
    candidate_pairs$DHS_year_A ==
      candidate_pairs$DHS_year_B,
    na.rm = TRUE
  ),
  "\n"
)

# CHUNK 9b (diagnostic): BLOCK SIZE AND PAIR DISTRIBUTION
cat("Blocks:            ",
    n_distinct(linkage_data$block_key), "\n")
cat("Median block size: ",
    median(table(linkage_data$block_key)), "\n")
cat("Max block size:    ",
    max(table(linkage_data$block_key)), "\n")
cat("\nPair distribution across survey pairs:\n")
print(
  candidate_pairs[, .N, by = .(DHS_year_A, DHS_year_B)][order(-N)]
)

#  VARIABLE-LEVEL AGREEMENT
# MEMORY-EFFICIENT VERSION
agreement_vars <- character(
  length(linkage_vars)
)

for (k in seq_along(linkage_vars)) {
  
  v <- linkage_vars[k]
  
  A_name <- paste0(v, "_A")
  B_name <- paste0(v, "_B")
  
  agreement_name <- paste0(
    "agree_",
    v
  )
  
  agreement_vars[k] <- agreement_name
  candidate_pairs[, (agreement_name) := fifelse(
    !is.na(get(A_name)) &
      !is.na(get(B_name)),
    fifelse(
      get(A_name) == get(B_name),
      1,
      0
    ),
    
    NA_real_
  )]
}

# Agreement count
candidate_pairs[, agreement_count :=
                  rowSums(
                    as.matrix(.SD) == 1,
                    na.rm = TRUE
                  ),
                .SDcols = agreement_vars
]

# Observed in BOTH records
candidate_pairs[, observed_count := 0L]
for (v in linkage_vars) {
  A_name <- paste0(v, "_A")
  B_name <- paste0(v, "_B")
  
  candidate_pairs[
    !is.na(get(A_name)) &
      !is.na(get(B_name)),
    observed_count := observed_count + 1L
  ]
}

# Child variables observed in BOTH records
candidate_pairs[, child_observed_count := 0L]
for (v in child_vars) {
  
  A_name <- paste0(v, "_A")
  B_name <- paste0(v, "_B")
  
  candidate_pairs[
    !is.na(get(A_name)) &
      !is.na(get(B_name)),
    child_observed_count :=
      child_observed_count + 1L
  ]
}

# Diagnostics
cat("\n================================================\n")
cat("AGREEMENT DIAGNOSTICS\n")
cat("================================================\n")
cat(
  "Candidate pairs:",
  format(nrow(candidate_pairs), big.mark = ","),
  "\n"
)
cat(
  "Pairs with >=2 agreements:",
  format(
    sum(candidate_pairs$agreement_count >= 2),
    big.mark = ","
  ),
  "\n"
)
cat(
  "Pairs with >=3 observed variables:",
  format(
    sum(candidate_pairs$observed_count >= 3),
    big.mark = ","
  ),
  "\n"
)
cat(
  "Pairs with >=2 observed child variables:",
  format(
    sum(candidate_pairs$child_observed_count >= 2),
    big.mark = ","
  ),
  "\n"
)

#----  STRICT DETERMINISTIC LINKAGE ----

# A deterministic match requires:
#   CORE VARIABLES: b4, bord, b0, gc_mother_birth_year, v212
#   - all observed in both records
#   - all agree exactly
#   PLUS:
#   At least one additional maternal variable agrees.
# Memory-safe version: no rowSums() over a matrix.
# Every count is built one column at a time.
core_agreement_vars <- paste0("agree_", deterministic_core)
extra_agreement_vars <- paste0("agree_", deterministic_extra)

# deterministic_core_match: all core agreement vars == 1 
candidate_pairs[, det_core_match := 1L]
for (v in core_agreement_vars) {
  candidate_pairs[is.na(get(v)) | get(v) != 1, det_core_match := 0L]
}

#  deterministic_core_complete: all core vars observed on both sides 
candidate_pairs[, det_core_complete := 1L]
for (v in deterministic_core) {
  A_name <- paste0(v, "_A")
  B_name <- paste0(v, "_B")
  candidate_pairs[
    is.na(get(A_name)) | is.na(get(B_name)),
    det_core_complete := 0L
  ]
}

# deterministic_extra_match: at least one extra agreement == 1 
candidate_pairs[, det_extra_match := 0L]
for (v in extra_agreement_vars) {
  candidate_pairs[!is.na(get(v)) & get(v) == 1, det_extra_match := 1L]
}

#  combine rules 
candidate_pairs[, deterministic_match :=
                  det_core_match == 1L &
                  det_core_complete == 1L &
                  det_extra_match == 1L
]

det_edges <- candidate_pairs[deterministic_match == TRUE]

#  drop helper columns immediately 
candidate_pairs[, `:=`(
  det_core_match     = NULL,
  det_core_complete  = NULL,
  det_extra_match    = NULL
)]

gc(verbose = FALSE)

cat("\nDeterministic matches:",
    format(nrow(det_edges), big.mark = ","),
    "\n")

# REMOVE DETERMINISTIC MATCHES (memory-safe)
# deterministic pair keys as integers, not strings 
det_A <- det_edges$iid_A
det_B <- det_edges$iid_B
det_keys <- sort(as.numeric(det_A) * 1e7 + as.numeric(det_B))

#  flag non-deterministic rows in chunks 
keep_flag <- logical(nrow(candidate_pairs))
chunk_size <- 1e6
n_chunks   <- ceiling(nrow(candidate_pairs) / chunk_size)

for (ch in seq_len(n_chunks)) {
  idx_start <- (ch - 1) * chunk_size + 1
  idx_end   <- min(ch * chunk_size, nrow(candidate_pairs))
  idx       <- idx_start:idx_end
  
  k <- as.numeric(candidate_pairs$iid_A[idx]) * 1e7 +
    as.numeric(candidate_pairs$iid_B[idx])
  keep_flag[idx] <- !(k %in% det_keys)
}
candidate_pairs <- candidate_pairs[keep_flag]

prob_pairs <- candidate_pairs
rm(candidate_pairs, keep_flag, det_keys, det_A, det_B)
gc(verbose = FALSE)
cat(
  "\nPairs remaining for probabilistic linkage:",
  format(nrow(prob_pairs), big.mark = ","),
  "\n"
)

# PROBABILISTIC PRE-SCREEN (memory-safe)
#  observed_total 
prob_pairs[, observed_total := 0L]
for (v in linkage_vars) {
  A_name <- paste0(v, "_A")
  B_name <- paste0(v, "_B")
  prob_pairs[
    !is.na(get(A_name)) & !is.na(get(B_name)),
    observed_total := observed_total + 1L
  ]
}

# agreement_total 
prob_pairs[, agreement_total := 0L]
for (v in linkage_vars) {
  ag <- paste0("agree_", v)
  prob_pairs[get(ag) == 1, agreement_total := agreement_total + 1L]
}

#  child_observed 
prob_pairs[, child_observed := 0L]
for (v in child_vars) {
  A_name <- paste0(v, "_A")
  B_name <- paste0(v, "_B")
  prob_pairs[
    !is.na(get(A_name)) & !is.na(get(B_name)),
    child_observed := child_observed + 1L
  ]
}

#  apply screening rule 
prob_pairs_screened <- prob_pairs[
  observed_total >= 3 &
    agreement_total >= 2 &
    child_observed  >= 2
]
cat(
  "\nScreened probabilistic pairs:",
  format(nrow(prob_pairs_screened), big.mark = ","),
  "\n"
)

# free prob_pairs immediately 
rm(prob_pairs)
gc(verbose = FALSE)

#  FELLEGI-SUNTER PARAMETERS
m_prob <- c(
  b4 = 0.99,
  bord = 0.95,
  b0 = 0.98,
  gc_mother_birth_year = 0.90,
  v212 = 0.85,
  v221 = 0.75,
  v215 = 0.70,
  v511 = 0.70,
  v531 = 0.70,
  m13 = 0.75
)

u_prob <- c(
  b4 = 0.50,
  bord = 0.10,
  b0 = 0.90,
  gc_mother_birth_year = 0.02,
  v212 = 0.05,
  v221 = 0.05,
  v215 = 0.10,
  v511 = 0.10,
  v531 = 0.10,
  m13 = 0.20
)
prior_match <- 0.05
stopifnot(
  all(m_prob > 0 & m_prob < 1),
  all(u_prob > 0 & u_prob < 1),
  prior_match > 0 & prior_match < 1
)
log_prior_odds <- log(
  prior_match / (1 - prior_match)
)
logLR_agree <- log(
  m_prob / u_prob
)
logLR_disagree <- log(
  (1 - m_prob) /
    (1 - u_prob)
)
weights <- data.frame(
  variable = linkage_vars,
  m_probability = m_prob[linkage_vars],
  u_probability = u_prob[linkage_vars],
  logLR_agreement = logLR_agree[linkage_vars],
  logLR_disagreement = logLR_disagree[linkage_vars]
)
print(weights)

#  MEMORY-EFFICIENT FELLEGI–SUNTER / BAYESIAN LINKAGE
# IMPORTANT:
# prob_pairs_screened contains approximately 16 million pairs.
# Calculating and storing the complete log_odds and posterior
# vectors at once can exceed available R memory.
#
# Therefore:
#
#   1. Process pairs in chunks.
#   2. Calculate the Fellegi-Sunter log-odds within each chunk.
#   3. Convert to posterior probability.
#   4. Retain only pairs meeting the primary threshold.
#   5. Remove the temporary chunk from memory.
#
# This produces the same mathematical score as the previous
# implementation but avoids creating a huge additional object.

# PRIMARY POSTERIOR THRESHOLD
posterior_threshold <- 0.99

# CHUNK SIZE
# 250,000 is a reasonable starting value.
# If memory is still limited, use 100,000.
# If your computer has substantial RAM, 500,000 may work.

chunk_size <- 250000

# Number of candidate pairs
n_pairs <- nrow(
  prob_pairs_screened
)
n_chunks <- ceiling(
  n_pairs / chunk_size
)
cat("\n================================================\n")
cat("MEMORY-EFFICIENT BAYESIAN LINKAGE\n")
cat("================================================\n")
cat(
  "Total screened pairs:",
  format(n_pairs, big.mark = ","),
  "\n"
)
cat(
  "Chunk size:",
  format(chunk_size, big.mark = ","),
  "\n"
)
cat(
  "Number of chunks:",
  format(n_chunks, big.mark = ","),
  "\n"
)
cat(
  "Posterior threshold:",
  posterior_threshold,
  "\n"
)

# Store only accepted Bayesian edges
bayes_edges_list <- vector(
  "list",
  n_chunks
)

# Process chunks
for (chunk_id in seq_len(n_chunks)) {
  start_row <- (
    (chunk_id - 1) * chunk_size
  ) + 1
  end_row <- min(
    chunk_id * chunk_size,
    n_pairs
  )
  cat(
    "\nProcessing chunk ",
    chunk_id,
    " of ",
    n_chunks,
    " | rows ",
    format(start_row, big.mark = ","),
    " - ",
    format(end_row, big.mark = ","),
    "\n",
    sep = ""
  )

  # Extract only this chunk
  idx <- start_row:end_row
  chunk <- prob_pairs_screened[
    idx,
  ]

  # Initialize log-odds
  chunk_log_odds <- rep(
    log_prior_odds,
    nrow(chunk)
  )
  
  # Add Fellegi-Sunter contribution for each
  # linkage variable
  for (v in linkage_vars) {
    agreement_name <- paste0(
      "agree_",
      v
    )
    agreement_values <-
      chunk[[agreement_name]]

    # Agreement contribution
    agree_idx <-
      !is.na(agreement_values) &
      agreement_values == 1
    
    disagree_idx <-
      !is.na(agreement_values) &
      agreement_values == 0

    # Add agreement log-LR
    if (any(agree_idx)) {
      
      chunk_log_odds[agree_idx] <-
        chunk_log_odds[agree_idx] +
        logLR_agree[[v]]
      
    }
    
       # Add disagreement log-LR
    if (any(disagree_idx)) {
      
      chunk_log_odds[disagree_idx] <-
        chunk_log_odds[disagree_idx] +
        logLR_disagree[[v]]
    }
  }
    # Convert log-odds to posterior probability
  chunk_probability <-
    plogis(chunk_log_odds)

  # Retain only high-confidence pairs
  keep_idx <-
    chunk_probability >=
    posterior_threshold
  
    n_kept <- sum(
    keep_idx
  )
  cat(
    "  Accepted in chunk:",
    format(n_kept, big.mark = ","),
    "\n"
  )
  
  # Save only accepted pairs
  if (n_kept > 0) {
    accepted_chunk <- chunk[
      keep_idx,
    ]
    accepted_chunk$log_odds <-
      chunk_log_odds[
        keep_idx
      ]
    accepted_chunk$posterior_probability <-
      chunk_probability[
        keep_idx
      ]
    bayes_edges_list[[chunk_id]] <-
      accepted_chunk
  }
  
  # Remove temporary objects
  rm(
    chunk,
    idx,
    chunk_log_odds,
    chunk_probability,
    agreement_values,
    agree_idx,
    disagree_idx,
    keep_idx
  )
  gc(verbose = FALSE)

  # Progress
  cat(
    "  Progress:",
    round(
      100 * end_row / n_pairs,
      1
    ),
    "%\n"
  )
}

# COMBINE ACCEPTED BAYESIAN EDGES
bayes_edges <- rbindlist(
  bayes_edges_list,
  use.names = TRUE,
  fill = TRUE
)

# Remove empty list elements
bayes_edges_list <- NULL
gc(verbose = FALSE)

# Diagnostics
cat("\n================================================\n")
cat("BAYESIAN LINKAGE COMPLETE\n")
cat("================================================\n")
cat(
  "Screened pairs:",
  format(n_pairs, big.mark = ","),
  "\n"
)
cat(
  "Accepted Bayesian edges:",
  format(
    nrow(bayes_edges),
    big.mark = ","
  ),
  "\n"
)
if (nrow(bayes_edges) > 0) {
  cat(
    "Minimum accepted posterior:",
    round(
      min(
        bayes_edges$posterior_probability,
        na.rm = TRUE
      ),
      6
    ),
    "\n"
  )
  cat(
    "Maximum accepted posterior:",
    round(
      max(
        bayes_edges$posterior_probability,
        na.rm = TRUE
      ),
      6
    ),
    "\n"
  )
  cat(
    "Mean accepted posterior:",
    round(
      mean(
        bayes_edges$posterior_probability,
        na.rm = TRUE
      ),
      6
    ),
    "\n"
  )
}

# Bayesian edges stay in memory
cat(
  "\nAccepted Bayesian edges retained in memory.\n"
)

# PRIMARY PROBABILISTIC LINKAGE
posterior_threshold <- 0.99

# Bayesian edges have already been filtered and retained
# Therefore, DO NOT filter prob_pairs_screened again.
# The object bayes_edges already contains only accepted edges.

if (!exists("bayes_edges")) {
  stop(
    "Object 'bayes_edges' does not exist. ",
    "Please run CHUNK 16 first."
  )
}
if (nrow(bayes_edges) == 0) {
  stop(
    "No Bayesian edges were accepted at posterior threshold ",
    posterior_threshold
  )
}

# Verify posterior threshold
if (any(
  bayes_edges$posterior_probability <
  posterior_threshold,
  na.rm = TRUE
)) {
  stop(
    "Some Bayesian edges have posterior probability below ",
    posterior_threshold
  )
}

# Diagnostics
cat("\n================================================\n")
cat("PRIMARY PROBABILISTIC LINKAGE COMPLETE\n")
cat("================================================\n")
cat(
  "Posterior threshold:",
  posterior_threshold,
  "\n"
)
cat(
  "Accepted Bayesian edges:",
  format(
    nrow(bayes_edges),
    big.mark = ","
  ),
  "\n"
)
cat(
  "Minimum posterior:",
  round(
    min(
      bayes_edges$posterior_probability,
      na.rm = TRUE
    ),
    6
  ),
  "\n"
)
cat(
  "Mean posterior:",
  round(
    mean(
      bayes_edges$posterior_probability,
      na.rm = TRUE
    ),
    6
  ),
  "\n"
)
cat(
  "Maximum posterior:",
  round(
    max(
      bayes_edges$posterior_probability,
      na.rm = TRUE
    ),
    6
  ),
  "\n"
)
cat("\nPrimary probabilistic edges retained in memory.\n")

#  COMBINE CONFIRMED LINKAGE EDGES
det_edges_final <- det_edges %>%
  mutate(
    linkage_method = "deterministic",
    linkage_probability = 1
  )
bayes_edges_final <- bayes_edges %>%
  mutate(
    linkage_method = "probabilistic",
    linkage_probability =
      posterior_probability
  )
all_edges <- bind_rows(
  det_edges_final,
  bayes_edges_final
)

# Remove duplicate pair definitions
all_edges <- all_edges %>%
  mutate(
    pair_min = pmin(iid_A, iid_B),
    pair_max = pmax(iid_A, iid_B),
    pair_key = paste(
      pair_min,
      pair_max,
      sep = "_"
    )
  ) %>%
  arrange(
    desc(linkage_probability)
  ) %>%
  distinct(
    pair_key,
    .keep_all = TRUE
  )

cat(
  "\nTotal confirmed linkage edges:",
  format(nrow(all_edges), big.mark = ","),
  "\n"
)

cat("\nBy method:\n")
print(
  table(
    all_edges$linkage_method
  )
)

#  UNIQUE-SURVEY LINKAGE GROUPS
# FAST UNION-FIND + INTEGER BITMASK

# Purpose:
#   Build transitive linkage groups while enforcing:
#   1. Strongest linkage edges are processed first.
#   2. Two records can be merged only if their current groups
#      contain no duplicate DHS survey year.
#   3. Path compression makes union-find very fast.
# Expected size:
#   ~26,560 edges
#   ~138,000 records
#  Verify input

if (!exists("data1")) {
  stop("Object 'data1' does not exist.")
}
if (!exists("all_edges")) {
  stop("Object 'all_edges' does not exist.")
}
if (nrow(all_edges) == 0) {
  stop("No linkage edges available in 'all_edges'.")
}
if (!"iid" %in% names(data1)) {
  stop("Column 'iid' is missing from data1.")
}
if (!all(data1$iid == seq_len(nrow(data1)))) {
  stop(
    "data1$iid must be sequential 1:nrow(data1). ",
    "Please recreate iid before running CHUNK 19."
  )
}

#   DHS year -> integer bitmask
year_levels <- sort(
  unique(
    data1$DHS_year[
      !is.na(data1$DHS_year)
    ]
  )
)
n_years <- length(year_levels)
if (n_years == 0) {
  stop("No valid DHS_year values found.")
}
if (n_years > 30) {
  stop(
    "More than 30 DHS years detected. ",
    "Integer bitmask is not suitable."
  )
}
year_bit <- setNames(
  bitwShiftL(
    1L,
    0:(n_years - 1)
  ),
  as.character(year_levels)
)
cat("\nDHS years:\n")
cat(
  paste(year_levels, collapse = ", "),
  "\n"
)
cat("\nYear bitmasks:\n")
for (y in year_levels) {
  cat(
    y,
    " = ",
    year_bit[as.character(y)],
    "\n",
    sep = ""
  )
}

#  Initialise union-find
n <- nrow(data1)
parent <- seq_len(n)
year_mask <- as.integer(
  year_bit[
    as.character(data1$DHS_year)
  ]
)
if (anyNA(year_mask)) {
  stop(
    "Some records have missing/invalid DHS_year values. ",
    "Cannot construct year bitmask."
  )
}

#  Sort linkage edges by descending probability
#  Highest-confidence links are processed first.
all_edges <- all_edges[
  order(
    -all_edges$linkage_probability
  )
]
cat(
  "\nTotal linkage edges:",
  format(
    nrow(all_edges),
    big.mark = ","
  ),
  "\n"
)

#   Fast union-find processing
#   Merge A and B only when their current components do not
#   already contain the same DHS survey year.
n_edges_processed <- 0L
n_edges_accepted  <- 0L
n_edges_rejected  <- 0L

# NEW: logical vector to record which edges are accepted
accepted_flag <- logical(nrow(all_edges))
for (i in seq_len(nrow(all_edges))) {
  a <- all_edges$iid_A[i]
  b <- all_edges$iid_B[i]
  n_edges_processed <- n_edges_processed + 1L
  
  #  Find root of A using path halving
  ra <- a
  while (parent[ra] != ra) {
    parent[ra] <- parent[parent[ra]]
    ra <- parent[ra]
  }
  rb <- b        #  Find root of b using path halving
  while (parent[rb] != rb) {
    parent[rb] <- parent[parent[rb]]
    rb <- parent[rb]
  }
  if (ra == rb) {         #  Already in same component
    n_edges_rejected <- n_edges_rejected + 1L
    next
  }
  
  #  Check DHS-year conflict
  # If bitwise AND is non-zero, the two components already contain
  # at least one common DHS survey year.
  # Therefore they must NOT be merged.
  if (
    bitwAnd(
      year_mask[ra],
      year_mask[rb]
    ) != 0L
  ) {
    n_edges_rejected <- n_edges_rejected + 1L
    next
  }
  
  parent[rb] <- ra       #  Merge components
  year_mask[ra] <- bitwOr(
    year_mask[ra],
    year_mask[rb]
  )
  n_edges_accepted <- n_edges_accepted + 1L

  accepted_flag[i] <- TRUE      # NEW: mark this edge as accepted
  
  if (
    i %% 5000 == 0 ||    #   Progress every 5,000 edges
    i == nrow(all_edges)
  ) {
    cat(
      "Processed:",
      format(i, big.mark = ","),
      "/",
      format(
        nrow(all_edges),
        big.mark = ","
      ),
      " | Accepted:",
      format(
        n_edges_accepted,
        big.mark = ","
      ),
      " | Rejected:",
      format(
        n_edges_rejected,
        big.mark = ","
      ),
      "\n"
    )
  }
}

# NEW: keep only the accepted edges for downstream chunks
accepted_edges <- all_edges[accepted_flag, ]

#   Final root for every record
roots <- seq_len(n)
for (i in seq_len(n)) {
  r <- i
  while (parent[r] != r) {
    parent[r] <- parent[parent[r]]
    r <- parent[r]
  }
  roots[i] <- r
}

# Identify records that actually participated in an edge
# Logical vector is faster and more memory-efficient than
# data1$iid %in% appeared for this purpose.
appeared <- logical(n)
appeared[
  all_edges$iid_A
] <- TRUE
appeared[
  all_edges$iid_B
] <- TRUE
linkage_groups <- tibble(        #   Construct linkage_groups
  iid = data1$iid,
  linkage_group_id = ifelse(
    appeared,
    roots,
    NA_integer_
  )
)
group_ids <- unique(                    #   Number of linkage groups
  linkage_groups$linkage_group_id[
    !is.na(
      linkage_groups$linkage_group_id
    )
  ]
)
n_groups <- length(group_ids)
n_linked_records <- sum(
  appeared
)
n_singletons <- n - n_linked_records

#   Main diagnostics
cat("\n================================================\n")
cat("UNIQUE-SURVEY LINKAGE GROUPS COMPLETE\n")
cat("================================================\n")
cat(
  "Total records:           ",
  format(
    n,
    big.mark = ","
  ),
  "\n",
  sep = ""
)
cat(
  "Total linkage edges:     ",
  format(
    nrow(all_edges),
    big.mark = ","
  ),
  "\n",
  sep = ""
)
cat(
  "Edges accepted:          ",
  format(
    n_edges_accepted,
    big.mark = ","
  ),
  "\n",
  sep = ""
)
cat(
  "Edges rejected:          ",
  format(
    n_edges_rejected,
    big.mark = ","
  ),
  "\n",
  sep = ""
)
cat(
  "Records in groups:       ",
  format(
    n_linked_records,
    big.mark = ","
  ),
  "\n",
  sep = ""
)
cat(
  "Singleton records:       ",
  format(
    n_singletons,
    big.mark = ","
  ),
  "\n",
  sep = ""
)
cat(
  "Number of groups:        ",
  format(
    n_groups,
    big.mark = ","
  ),
  "\n",
  sep = ""
)

#  Verify unique DHS year within every group
check <- data.frame(
  iid  = data1$iid,
  year = data1$DHS_year,
  grp  = linkage_groups$linkage_group_id
)
check <- check[
  !is.na(check$grp),
]
dup_check <- aggregate(
  year ~ grp,
  data = check,
  FUN = function(y) {
    length(y) -
      length(unique(y))
  }
)
n_bad <- sum(
  dup_check$year > 0
)
cat("\n--------------\n")
cat("UNIQUE-SURVEY VALIDATION\n")
cat("--------------\n")
if (n_bad == 0) {
  cat(
    "OK: no linkage group contains duplicate DHS years.\n"
  )
} else {
  cat(
    "WARNING:",
    n_bad,
    "groups contain duplicate DHS years.\n"
  )
}
group_size_values <- table(                           # Group-size distribution
  check$grp
)
grp_sizes <- table(
  group_size_values
)
cat("\n--------------\n")
cat("GROUP-SIZE DISTRIBUTION\n")
cat("--------------\n")
print(grp_sizes)
max_group_size <- max(                   #  Maximum group size
  group_size_values
)
cat(
  "\nMaximum group size:",
  max_group_size,
  "records\n"
)
cat("\nLinkage groups retained in memory.\n")

# CREATE LINKAGE GROUP IDENTIFIERS
# Purpose:
#   Finalise linkage group identifiers using the union-find
#   - accepted_edges
#   - roots              (integer vector, one per record)
#   - linkage_groups     (tibble with iid + linkage_group_id)
#   - data1
#
# Verify inputs 

if (!exists("accepted_edges")) {
  stop(
    "Object 'accepted_edges' does not exist. ",
    "Please run the updated CHUNK 19 first."
  )
}
if (!exists("roots")) {
  stop(
    "Object 'roots' does not exist. ",
    "Please run the updated CHUNK 19 first."
  )
}
if (!exists("linkage_groups")) {
  stop(
    "Object 'linkage_groups' does not exist. ",
    "Please run the updated CHUNK 19 first."
  )
}
if (!exists("data1")) {
  stop("Object 'data1' does not exist.")
}

linked_iids <- unique(                #  Records that participated in an accepted edge
  c(
    accepted_edges$iid_A,
    accepted_edges$iid_B
  )
)
cat(
  "Records appearing in accepted edges:",
  format(length(linked_iids), big.mark = ","),
  "\n"
)

#  Rebuild linkage_groups cleanly from roots
# roots[i] is the union-find root for record i (1-indexed).
# Records that never appeared in any accepted edge get NA.
appeared_accepted <- logical(nrow(data1))
appeared_accepted[
  accepted_edges$iid_A
] <- TRUE
appeared_accepted[
  accepted_edges$iid_B
] <- TRUE
linkage_groups <- tibble::tibble(
  iid = data1$iid,
  linkage_group_id = ifelse(
    appeared_accepted,
    roots,
    NA_integer_
  )
)

#  Diagnostics
n_linked_records <- sum(appeared_accepted)
n_singletons     <- nrow(data1) - n_linked_records
group_ids <- unique(
  linkage_groups$linkage_group_id[
    !is.na(linkage_groups$linkage_group_id)
  ]
)
n_groups <- length(group_ids)
cat("\n================================================\n")
cat("LINKAGE GROUP IDENTIFIERS COMPLETE\n")
cat("================================================\n")
cat(
  "Total records:      ",
  format(nrow(data1), big.mark = ","),
  "\n",
  sep = ""
)
cat(
  "Records in groups:  ",
  format(n_linked_records, big.mark = ","),
  "\n",
  sep = ""
)
cat(
  "Singleton records:  ",
  format(n_singletons, big.mark = ","),
  "\n",
  sep = ""
)
cat(
  "Number of groups:   ",
  format(n_groups, big.mark = ","),
  "\n",
  sep = ""
)

#  Group-size distribution
check <- data.frame(
  iid  = data1$iid,
  year = data1$DHS_year,
  grp  = linkage_groups$linkage_group_id
)
check <- check[!is.na(check$grp), ]
group_size_values <- table(check$grp)
grp_sizes         <- table(group_size_values)
cat("\n--------------\n")
cat("GROUP-SIZE DISTRIBUTION\n")
cat("--------------\n")
print(grp_sizes)
cat(
  "\nMaximum group size:",
  max(group_size_values),
  "records\n"
)

dup_check <- aggregate(     #  Verify unique DHS year within every group
  year ~ grp,
  data = check,
  FUN = function(y) {
    length(y) - length(unique(y))
  }
)
n_bad <- sum(dup_check$year > 0)
if (n_bad == 0) {
  cat(
    "\nOK: no linkage group contains duplicate DHS years.\n"
  )
} else {
  cat(
    "\nWARNING:",
    n_bad,
    "groups contain duplicate DHS years.\n"
  )
}
cat("\nLinkage group identifiers retained in memory.\n")

# (in-memory): BUILD DHS_linked + DHS_unique_child_linked
library(data.table)
setDT(data1)
setDT(linkage_groups)

# audit file: one row per child-survey observation 
DHS_linked <- linkage_groups[data1, on = "iid"]
DHS_linked[, linkage_status := fifelse(
  is.na(linkage_group_id), "UNIQUE", "DUPLICATE"
)]
DHS_linked[, linkage_group_size := .N, by = linkage_group_id]
DHS_linked[, linkage_n_surveys  := uniqueN(DHS_year), by = linkage_group_id]
cat("DHS_linked rows:", format(nrow(DHS_linked), big.mark = ","), "\n")
print(DHS_linked[, .N, by = linkage_status])

# canonical child selection (completeness rule, in memory) 
analysis_vars <- c("b4","bord","b0","gc_mother_birth_year",
                   "v212","v221","v215","v511","v531","m13")
present <- intersect(analysis_vars, names(DHS_linked))
DHS_linked[, completeness := rowSums(!is.na(.SD)), .SDcols = present]
DHS_linked[, canonical := FALSE]
DHS_linked[is.na(linkage_group_id), canonical := TRUE]
setorderv(DHS_linked,
          cols  = c("linkage_group_id","completeness","DHS_year","iid"),
          order = c( 1L, -1L, 1L, 1L),
          na.last = TRUE)
DHS_linked[!is.na(linkage_group_id),
           canonical := seq_len(.N) == 1L,
           by = linkage_group_id]
DHS_unique_child_linked <- DHS_linked[canonical == TRUE]
cat("Canonical children:", format(nrow(DHS_unique_child_linked),
                                  big.mark = ","), "\n")

#  (in-memory): LINKAGE GROUP VERIFICATION
comp_vars <- c("b4","bord","b0","gc_mother_birth_year",
               "v212","v221","v215","v511","v531","m13")
comp_vars <- intersect(comp_vars, names(DHS_linked))
DHS_linked[, linkage_completeness := rowSums(!is.na(.SD)),
           .SDcols = comp_vars]
duplicate_groups_verification <- DHS_linked[
  !is.na(linkage_group_id),
  .(
    group_size         = .N,
    n_surveys          = uniqueN(DHS_year),
    surveys            = paste(sort(unique(DHS_year)),   collapse = ", "),
    birth_years        = paste(sort(unique(gc_birth_year)), collapse = ", "),
    birth_months       = paste(sort(unique(b1)),         collapse = ", "),
    completeness_range = paste(
      min(linkage_completeness, na.rm = TRUE),
      max(linkage_completeness, na.rm = TRUE),
      sep = "-"
    )
  ),
  by = linkage_group_id
][order(-group_size, linkage_group_id)]
cat("Groups verified:", nrow(duplicate_groups_verification), "\n")
group_size_distribution <- DHS_linked[
  !is.na(linkage_group_id),
  .(group_size = .N),
  by = linkage_group_id
][, .(n_groups = .N), by = group_size][order(group_size)]
print(group_size_distribution)

#  LINKAGE BY SURVEY PAIR
stopifnot(exists("accepted_edges"))
linkage_pair_summary <- as.data.table(accepted_edges)[
  , survey_pair := paste(
    pmin(DHS_year_A, DHS_year_B),
    pmax(DHS_year_A, DHS_year_B), sep = "-")
][, .(
  n_links          = .N,
  mean_probability = mean(linkage_probability, na.rm = TRUE),
  min_probability  = min (linkage_probability, na.rm = TRUE)
), by = survey_pair
][order(-n_links)]
print(linkage_pair_summary)

# LINKAGE DEGREE DIAGNOSTICS
edge_degree <- rbindlist(list(
  accepted_edges[, .(iid = iid_A)],
  accepted_edges[, .(iid = iid_B)]
))[, .(linkage_degree = .N), by = iid]
degree_summary <- edge_degree[, .(n_records = .N), by = linkage_degree][
  order(linkage_degree)]
print(degree_summary)

#  POSTERIOR THRESHOLD SENSITIVITY
stopifnot(exists("bayes_edges"))
thresholds <- c(0.99, 0.995, 0.9975, 0.999, 0.9995)

threshold_sensitivity <- data.table(
  threshold = thresholds,
  n_links   = sapply(thresholds,
                     function(x) sum(bayes_edges$posterior_probability >= x))
)
threshold_sensitivity[, fraction_of_0.99 := n_links / nrow(bayes_edges)]

print(threshold_sensitivity)

#   PRIOR SENSITIVITY
stopifnot(exists("bayes_edges"), exists("prior_match"), "log_odds" %in% names(bayes_edges))
log_prior_odds <- log(prior_match / (1 - prior_match))
priors <- c(0.01, 0.02, 0.05, 0.10)
prior_sensitivity <- rbindlist(lapply(priors, function(p) {
  adj <- bayes_edges$log_odds - log_prior_odds + log(p / (1 - p))
  data.table(prior = p,
             n_links = sum(plogis(adj) >= 0.99),
             retained = sum(plogis(adj) >= 0.99) / nrow(bayes_edges))
}))
print(prior_sensitivity)

#  PRECISION VALIDATION SAMPLE
library(dplyr); set.seed(20260910)
validation_edges <- as.data.table(accepted_edges)[
  , survey_pair := paste(pmin(DHS_year_A, DHS_year_B),
                         pmax(DHS_year_A, DHS_year_B), sep = "-")
][, probability_band := fcase(
  linkage_method == "deterministic", "deterministic",
  linkage_probability >= 0.999,      "0.999-1.000",
  linkage_probability >= 0.995,      "0.995-0.999",
  linkage_probability >= 0.990,      "0.990-0.995",
  default = "<0.990"
)]
validation_edges <- validation_edges[
  , .SD[sample(.N, min(.N, 20L))],
  by = .(survey_pair, probability_band)
]
validation_edges[, `:=`(reviewer_correct = NA,
                        reviewer_notes   = NA_character_)]
cat("Edges sampled:", nrow(validation_edges), "\n")
print(validation_edges[, .N, by = .(survey_pair, probability_band)][
  order(survey_pair, probability_band)])

#  SYNTHETIC RECALL SETUP
set.seed(20260910)
stopifnot(exists("data1"))
n_syn <- min(200L, nrow(data1))
synthetic_source <- as.data.table(data1)[
  sample(.N, n_syn)
][, synthetic_id := max(data1$iid) + .I]
synthetic_duplicate <- copy(synthetic_source)
synthetic_duplicate[, iid := synthetic_id]

#  strip haven_labelled class from v221 before perturbing 
if ("v221" %in% names(synthetic_duplicate)) {
  synthetic_duplicate[, v221 := as.numeric(v221)]
  ok <- synthetic_duplicate$v221[!is.na(synthetic_duplicate$v221)]
  if (length(ok) > 0) {
    synthetic_duplicate[, v221 := fifelse(
      !is.na(v221),
      as.numeric(sample(ok, .N, replace = TRUE)),
      NA_real_
    )]
  }
}
synthetic_truth <- data.table(
  original_iid   = synthetic_source$iid,
  synthetic_iid  = synthetic_duplicate$iid,
  true_duplicate = TRUE
)
cat("Synthetic pairs:", nrow(synthetic_truth), "\n")

#  FINAL RECORD ACCOUNTING
n_original   <- nrow(DHS_data1)
n_eligible   <- nrow(data1)
n_det        <- nrow(det_edges)
n_prob       <- nrow(bayes_edges)
n_accepted   <- nrow(accepted_edges)
n_linked     <- sum(DHS_linked$linkage_status == "DUPLICATE", na.rm = TRUE)
n_singletons <- sum(is.na(DHS_linked$linkage_group_id))
n_groups     <- length(unique(
  DHS_linked$linkage_group_id[!is.na(DHS_linked$linkage_group_id)]))
n_canonical  <- nrow(DHS_unique_child_linked)
record_accounting <- data.frame(
  measure = c("Original DHS records","Eligible records",
              "Deterministic edges","Probabilistic edges",
              "Total accepted edges","Records in linked groups",
              "Unique canonical children","Records not linked"),
  value   = c(n_original, n_eligible, n_det, n_prob, n_accepted,
              n_linked, n_canonical, n_singletons)
)
print(record_accounting)

#   CONFIGURATION + SESSION SUMMARY
config <- data.frame(
  parameter = c("blocking_variables","child_variables",
                "mother_variables","deterministic_core",
                "deterministic_extra","posterior_threshold",
                "prior_match_probability"),
  value = c(paste(blocking_vars, collapse = ", "),
            paste(child_vars,    collapse = ", "),
            paste(mother_vars,   collapse = ", "),
            paste(deterministic_core,  collapse = ", "),
            paste(deterministic_extra, collapse = ", "),
            as.character(posterior_threshold),
            as.character(prior_match))
)
print(config)
print(sessionInfo())

#  BUILD ANALYSIS FRAME
stopifnot(exists("DHS_unique_child_linked"))
setDT(DHS_unique_child_linked)
keep <- intersect(c(
  "iid","linkage_group_id","DHS_year","gc_birth_year",
  "gc_mother_birth_year","b1","b2","b3","b4","b5","b6","b7","b0","bord",
  "v005","v008","v010","v011","v021","v022","v023",
  "v024","v025","v106","v107","v113","v116","v119",
  "v120","v190","v212","v215","v221","v511","v531",
  "m13","dhsregna","latnum","longnum"
), names(DHS_unique_child_linked))
analysis_df <- DHS_unique_child_linked[, ..keep]
cat("Analysis frame:", nrow(analysis_df), "x", ncol(analysis_df), "\n")

#  OUTCOMES
setDT(analysis_df)
analysis_df[, `:=`(
  died_u5       = fifelse(b5 == 0, 1L, 0L, 0L),
  died_infant   = fifelse(b5 == 0 & b7 < 12, 1L, 0L, 0L),
  died_neonatal = fifelse(b5 == 0 & b7 < 1,  1L, 0L, 0L),
  surv_months   = fifelse(b5 == 0,
                          as.numeric(b7),
                          pmin(60, v008 - b3),
                          60),
  event_u5      = fifelse(b5 == 0 & b7 <= 59, 1L, 0L, 0L),
  child_age_months = v008 - b3
)]
cat("U5 deaths:",     sum(analysis_df$died_u5), "\n")
cat("Infant deaths:", sum(analysis_df$died_infant), "\n")
cat("Neonatal:",      sum(analysis_df$died_neonatal), "\n")

#   COVARIATES
special_codes <- c(8, 9, 98, 99, 995:999, 9995:9999)
for (v in c("v106","v107","v113","v116","v119","v120",
            "v190","v212","v215","v221","v511","v531","m13")) {
  if (v %in% names(analysis_df)) {
    x <- as.numeric(analysis_df[[v]])
    x[x %in% special_codes] <- NA
    set(analysis_df, j = v, value = x)
  }
}
analysis_df[, `:=`(
  sex            = factor(b4,  c(1,2), c("Male","Female")),
  residence      = factor(v025,c(1,2), c("Urban","Rural")),
  mother_edu     = factor(v106,c(0,1,2,3),
                          c("None","Primary","Secondary","Higher")),
  wealth         = factor(v190,1:5,
                          c("Poorest","Poorer","Middle","Richer","Richest")),
  birth_order    = factor(pmin(bord,6), 1:6, c("1","2","3","4","5","6+")),
  multiple_birth = factor(b0, c(0,1), c("Singleton","Multiple")),
  mother_age_birth = as.numeric(v212),
  birth_interval   = as.numeric(v221),
  age_first_birth  = as.numeric(v215),
  weight   = as.numeric(v005) / 1e6,
  psu      = as.numeric(v021),
  strata   = as.numeric(v022),
  region   = factor(v024),
  dhs_region = factor(dhsregna),
  survey_year = factor(DHS_year)
)]

#  SPATIAL COVARIATES (optional)
if (exists("spatial_dir") && dir.exists(spatial_dir)) {
  raster_files <- list.files(spatial_dir, "\\.tif$",
                             full.names = TRUE, recursive = TRUE)
  cat("Rasters found:", length(raster_files), "\n")
  pts <- analysis_df[!is.na(latnum) & !is.na(longnum),
                     .(iid, lon = longnum, lat = latnum)]
  pts_sv <- terra::vect(pts, geom = c("lon","lat"), crs = "EPSG:4326")
  for (rf in raster_files) {
    nm <- tools::file_path_sans_ext(basename(rf))
    v  <- terra::extract(terra::rast(rf), pts_sv, ID = FALSE)
    v  <- if (is.data.frame(v)) v[[1]] else as.numeric(v)
    analysis_df[iid %in% pts$iid, (nm) := v[match(iid, pts$iid)]]
    cat("  extracted:", nm, "\n")
  }
} else {
  cat("spatial_dir not defined or missing — skipping spatial extraction.\n")
}

#  DESCRIPTIVES
by_year <- analysis_df[, .(
  n_children    = .N,
  n_u5_deaths   = sum(died_u5),
  u5mr_per_1000 = round(1000 * sum(died_u5) / .N, 1),
  n_infant      = sum(died_infant),
  imr_per_1000  = round(1000 * sum(died_infant) / .N, 1),
  n_neonatal    = sum(died_neonatal),
  nmr_per_1000  = round(1000 * sum(died_neonatal) / .N, 1)
), by = .(survey_year = DHS_year)][order(survey_year)]
by_region <- analysis_df[, .(
  n_children    = .N,
  n_u5_deaths   = sum(died_u5),
  u5mr_per_1000 = round(1000 * sum(died_u5) / .N, 1)
), by = dhs_region][order(dhs_region)]
cat("\nU5MR by survey year:\n");  print(by_year)
cat("\nU5MR by region:\n");       print(by_region)

# SURVIVAL MODELS
library(survival); library(randomForestSRC); library(gbm)
model_vars <- c("surv_months","event_u5","sex","residence",
                "mother_edu","wealth","birth_order","multiple_birth",
                "mother_age_birth","birth_interval","survey_year")
mod_df <- analysis_df[complete.cases(analysis_df[, ..model_vars])]
cat("Model N:", nrow(mod_df), "\n")
form <- Surv(surv_months, event_u5) ~ sex + residence + mother_edu +
  wealth + birth_order + multiple_birth + mother_age_birth +
  birth_interval + survey_year
cox_fit <- coxph(form, data = mod_df)
print(summary(cox_fit))
rsf_fit <- rfsrc(form, data = mod_df, ntree = 500, importance = TRUE)
print(rsf_fit)
gbm_fit <- gbm(
  Surv(surv_months, event_u5) ~ sex + residence + mother_edu +
    wealth + birth_order + multiple_birth + mother_age_birth +
    birth_interval,
  data = mod_df, distribution = "coxph",
  n.trees = 2000, interaction.depth = 3, shrinkage = 0.01,
  cv.folds = 5, n.cores = 4
)

# SMALL-AREA ESTIMATION + VALIDATION
# SMALL-AREA ESTIMATION (direct + model-based)
design <- svydesign(
  ids     = ~psu,
  strata  = ~strata,
  weights = ~weight,
  nest    = TRUE,
  data    = analysis_df
)
direct <- svyby(
  ~died_u5, ~dhs_region, design,
  svymean, na.rm = TRUE
)
direct_df <- data.frame(
  region      = direct$dhs_region,
  u5mr_direct = direct$died_u5 * 1000,
  se          = direct$se     * 1000
)
cat("\n=== Direct U5MR by DHS region ===\n")
print(direct_df)
analysis_df[, surv_risk := predict(cox_fit,
                                   newdata = analysis_df,
                                   type    = "risk")]
model_based <- analysis_df[, .(
  n             = .N,
  mean_risk     = mean(surv_risk,  na.rm = TRUE),
  observed_u5mr = 1000 * mean(died_u5, na.rm = TRUE)
), by = dhs_region][order(dhs_region)]
cat("\n=== Model-based U5MR by DHS region ===\n")
print(model_based)

#   VALIDATION (memory-safe)
library(Hmisc); library(timeROC); set.seed(123)

#  5-fold CV C-index using survival::concordance (robust to NA) 
folds <- cut(seq_len(nrow(mod_df)), breaks = 5, labels = FALSE)
c_idx <- numeric(5)
for (k in 1:5) {
  tr <- mod_df[folds != k]
  te <- mod_df[folds == k]
  fit <- coxph(form, data = tr)
  lp  <- predict(fit, newdata = te, type = "lp")
  keep <- !is.na(lp) & !is.na(te$surv_months) & !is.na(te$event_u5)
  conc <- survival::concordance(
    Surv(te$surv_months[keep], te$event_u5[keep]) ~ lp[keep],
    reverse = TRUE
  )
  c_idx[k] <- conc$concordance
}
cat("\nCV C-index: mean =", round(mean(c_idx, na.rm = TRUE), 4),
    " sd =", round(sd(c_idx, na.rm = TRUE), 4), "\n")

#  timeROC without influence matrix 
roc_t <- timeROC(
  T      = mod_df$surv_months,
  delta  = mod_df$event_u5,
  marker = predict(cox_fit, type = "lp"),
  cause  = 1,
  times  = c(12, 24, 36, 60),
  iid    = FALSE
)
print(data.frame(time = roc_t$times, auc = as.numeric(roc_t$AUC)))

# FIGURES
print(
  ggplot(by_year, aes(survey_year, u5mr_per_1000)) +
    geom_line() + geom_point() +
    labs(x = "Survey year", y = "U5MR per 1,000",
         title = "Under-five mortality trend, Ethiopia 2000-2024") +
    theme_minimal()
)
print(
  ggplot(direct_df, aes(reorder(region, u5mr_direct), u5mr_direct)) +
    geom_col() + coord_flip() +
    labs(x = NULL, y = "U5MR per 1,000",
         title = "Direct U5MR by DHS region") +
    theme_minimal()
)
print(
  ggplot(data.frame(time = roc_t$times, auc = as.numeric(roc_t$AUC)),
         aes(time, auc)) +
    geom_line() + geom_point() + ylim(0.5, 1) +
    labs(x = "Time (months)", y = "AUC",
         title = "Time-dependent AUC, Cox model") +
    theme_minimal()
)

#  FINAL SUMMARY
cat("\n================================================\n")
cat("PIPELINE COMPLETE (single session, no disk I/O)\n")
cat("================================================\n")
cat("Original DHS records   :", format(nrow(DHS_data1),    big.mark = ","), "\n")
cat("Eligible records       :", format(nrow(data1),      big.mark = ","), "\n")
cat("Accepted edges         :", format(nrow(accepted_edges), big.mark = ","), "\n")
cat("Unique children        :", format(nrow(DHS_unique_child_linked), big.mark = ","), "\n")
cat("Analysis frame         :", format(nrow(analysis_df), big.mark = ","), "\n")
cat("U5 deaths              :", sum(analysis_df$died_u5), "\n")
stopifnot(exists("analysis_df"), nrow(analysis_df) > 100000)
cat("Phase A OK:", nrow(analysis_df), "rows\n")


#================================================
# Covariates from Zenodo (direct download)
#================================================

# These 24 covariates were produced by 01_covariates_5km.R. Running that script and
# this one in the same session needs a lot of memory and many steps, so this file
# downloads the ready 5-km outputs from Zenodo (record 24542787) instead.
# Two ways to continue:
#   - Zenodo (default): download the shared covariates; nothing is saved on your computer.
#   - In memory: run 01_covariates_5km.R first in the same R session and use its
#     covariates directly, without interruption.
# Either the standardized or the adjusted raw layers can be used.
# This chunk only declares the manifest: the 24 covariates, their ZIP file names,
# internal layer names and static/dynamic flag. Nothing is loaded yet; the next chunks use it.

zip_dir <- cfg$zenodo_zip
if (!dir.exists(zip_dir))
  stop("Zenodo ZIP folder not found: ", zip_dir,
       "\nSet SAE_ZENODO_ZIP_DIR or place the ZIPs in ", zip_dir)


zenodo_record <- "24542787"        # Zenodo record holding the covariate ZIP files

years_all <- 2000:2030    #   Full target period  
 
extract_dir <- file.path(tempdir(), "covariate_extracted")     #   Extract / cache folders 
dir.create(extract_dir, recursive = TRUE, showWarnings = FALSE)

#  The 24 covariates and their ZIP file names 
covariate_zips <- list(
  elevation                 = "elevation_5km_v1.0.0.zip",
  slope                     = "slope_5km_v1.0.0.zip",
  ntl                       = "ntl_5km_v1.0.0.zip",
  built                     = "built_5km_v1.0.0.zip",
  smod                      = "smod_5km_v1.0.0.zip",
  rainfall                  = "Rainfall_5km_V1.0.0.zip",
  spi3                      = "SPI3_5km_V1.0.0.zip",
  total_precipitation       = "total_precipitation_5km_v1.0.0.zip",
  runoff                    = "runoff_5km_v1.0.0.zip",
  total_evaporation         = "total_evaporation_5km_v1.0.0.zip",
  potential_evaporation     = "potential_evaporation_5km_v1.0.0.zip",
  temperature_2m            = "2m_temperature_5km_v1.0.0.zip",
  total_column_water_vapour = "total_column_water_vapour_5km_v1.0.0.zip",
  soil_water_1              = "volumetric_soil_water_layer_1_5km_v1.0.0.zip",
  soil_water_2              = "volumetric_soil_water_layer_2_5km_v1.0.0.zip",
  soil_water_3              = "volumetric_soil_water_layer_3_5km_v1.0.0.zip",
  soil_water_4              = "volumetric_soil_water_layer_4_5km_v1.0.0.zip",
  ndvi                      = "ndvi_5km_v1.0.0.zip",
  pm25                      = "pm25_5km_v1.0.0.zip",
  dust                      = "dust_5km_v1.0.0.zip",
  o3                        = "o3_5km_v1.0.0.zip",
  pfpr                      = "PfPR_5km_v1.0.0.zip",
  travel_time_city          = "TravelTimeCities_5km_v1.0.0.zip",
  travel_time_health        = "TravelTimeHealthcare_5km_v1.0.0.zip"
)
stopifnot(length(covariate_zips) == 24L)

#  Download the ZIP files from Zenodo into zip_dir (skipped if already there)
for (z in unlist(covariate_zips)) {
  dest <- file.path(zip_dir, z)
  if (!file.exists(dest))
    curl::curl_download(sprintf("https://zenodo.org/records/%s/files/%s?download=1", zenodo_record, z), dest)
}
#  Naming contract  
covariate_spec <- tibble(
  cov_key       = names(covariate_zips),
  zip_name      = unlist(covariate_zips, use.names = FALSE),
  internal_name = c(
    "ETH_elevation",
    "eth_slope",
    "ETH_ntl",
    "ETH_GHSL_BUILT",
    "ETH_SMOD",
    "ETH_rainfall_annual",
    "ETH_SPI3_annual",
    "ETH_total_precipitation",
    "ETH_runoff",
    "ETH_total_evaporation",
    "ETH_potential_evaporation",
    "ETH_2m_temperature",
    "ETH_total_column_water_vapour",
    "ETH_volumetric_soil_water_layer_1",
    "ETH_volumetric_soil_water_layer_2",
    "ETH_volumetric_soil_water_layer_3",
    "ETH_volumetric_soil_water_layer_4",
    "ETH_NDVI_5km",
    "ETH_PM25",
    "ETH_DUST",
    "ETH_O3",
    "ETH_PfPR",
    "ETH_TravelTimeCities",
    "ETH_TravelTimeHealthcare"
  ),
  is_static = c(
    TRUE, TRUE,
    FALSE, FALSE, FALSE,
    FALSE, FALSE,
    FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,
    FALSE, FALSE, FALSE, FALSE,
    FALSE,
    FALSE, FALSE, FALSE,
    FALSE,
    TRUE, TRUE
  ),
  # Transformation for each covariate (same order as the covariates above).
  # Taken from 01_covariates_5km.R, where it was chosen by skewness. It is not set
  # by hand here, and the skewness check does not need to be repeated.
  # raw = no transformation; log1p = log(1 + x); sqrt = square root
  preferred_transform = c(
    "raw",   "log1p",
    "log1p", "sqrt", "log1p",
    "sqrt",  "raw",
    "log1p", "log1p", "raw", "raw", "raw", "raw",
    "raw", "raw", "raw", "raw",
    "raw",
    "log1p", "log1p", "log1p",
    "raw",
    "log1p", "log1p"
  )
)
stopifnot(
  nrow(covariate_spec)                       == 24,
  length(covariate_spec$internal_name)       == 24,
  length(covariate_spec$is_static)           == 24,
  length(covariate_spec$preferred_transform) == 24
)
cat(sprintf("[INFO] Loader will process %d covariates.\n", nrow(covariate_spec)))
print(covariate_spec %>% select(cov_key, internal_name, is_static, preferred_transform))
#  Sanity check: are all 24 ZIPs present? 
on_disk      <- list.files(zip_dir, pattern = "\\.zip$", ignore.case = TRUE)
missing_zips <- setdiff(covariate_spec$zip_name, on_disk)
if (length(missing_zips)) {
  cat("\n[WARN] These ZIPs are NOT in", zip_dir, ":\n")
  for (m in missing_zips) cat("   -", m, "\n")
  cat("[INFO] Files present in folder:\n")
  for (m in on_disk) cat("   +", m, "\n")
} else {
  cat("[OK] All 24 ZIPs found in", zip_dir, "\n")
}

# READ ZIPs FROM cfg$zenodo_zip AND EXTRACT mean/
get_year <- function(bnames) {
  x <- sub("\\.[Tt][Ii][Ff]$", "", bnames)
  m <- regmatches(x, gregexpr("(?<!\\d)\\d{4}(?!\\d)", x, perl = TRUE))
  sapply(m, function(v) if (length(v)) as.numeric(tail(v, 1)) else NA_real_)
}
extract_from_local_zip <- function(zip_name) {
  zip_path <- file.path(zip_dir, zip_name)
  if (!file.exists(zip_path)) {
    warning("ZIP not found: ", zip_path)
    return(NULL)
  }
  cat(sprintf("  reading %s ...\n", zip_name))
  contents <- tryCatch(utils::unzip(zip_path, list = TRUE),
                       error = function(e) NULL)
  if (is.null(contents)) return(NULL)
  mean_tifs <- contents$Name[
    grepl("(^|/)mean/", contents$Name, perl = TRUE) &
      grepl("\\.tif$",     contents$Name, ignore.case = TRUE)]
  if (!length(mean_tifs)) {
    warning("No mean/ TIFFs in ", zip_name); return(NULL)
  }
  dest_sub <- file.path(extract_dir, tools::file_path_sans_ext(zip_name))
  dir.create(dest_sub, recursive = TRUE, showWarnings = FALSE)
  utils::unzip(zip_path, files = mean_tifs, exdir = dest_sub, overwrite = TRUE)
  tifs <- list.files(dest_sub, pattern = "\\.tif$",
                     recursive = TRUE, full.names = TRUE)
  if (!length(tifs)) return(NULL)
  yrs  <- get_year(basename(tifs))
  keep <- !is.na(yrs) & yrs %in% years_all
  if (!any(keep)) {
    warning("No years 2000-2030 in ", zip_name); return(NULL)
  }
  tifs <- tifs[keep]; yrs <- yrs[keep]
  ord  <- order(yrs)
  list(tifs = tifs[ord], years = yrs[ord])
}
cat("\n============================================================\n")
cat("READING LOCAL ZENODO ZIPs FROM:", zip_dir, "\n")
cat("============================================================\n")
extracted <- list()
for (i in seq_len(nrow(covariate_spec))) {
  k <- covariate_spec$cov_key[i]              # FIXED: was $key
  cat(sprintf("\n[%2d/%d] %s\n", i, nrow(covariate_spec), k))
  extracted[[k]] <- extract_from_local_zip(covariate_spec$zip_name[i])
}
ok_keys <- names(extracted)[!vapply(extracted, is.null, logical(1))]
cat(sprintf("\n[INFO] Successfully extracted: %d of %d\n",
            length(ok_keys), nrow(covariate_spec)))
cat("      ", paste(ok_keys, collapse = ", "), "\n")

# LOAD EVERY COVARIATE (2000-2030)
#   • static: one layer (elevation, slope, travel-time city, travel-time health)
#   • dynamic: every year 2000-2030 found in the ZIP
all_rasters <- list()
cat("\n============================================================\n")
cat("LOADING RASTERS 2000-2030\n")
cat("============================================================\n")
for (k in ok_keys) {
  spec <- covariate_spec %>% filter(cov_key == k)   # FIXED: was key
  ext  <- extracted[[k]]
  cat(sprintf("\n[%s]\n", k))
  #  Static 
  if (spec$is_static) {
    r <- rast(ext$tifs[1])
    if (nlyr(r) > 1) r <- r[[1]]
    names(r) <- spec$internal_name
    all_rasters[[k]] <- r
    cat(sprintf("  static, 1 layer (name = %s)\n", names(r)))
    next
  }
  #   Dynamic 
  r <- rast(ext$tifs)
  names(r) <- paste0(spec$internal_name, "_", ext$years)
  missing_years <- setdiff(years_all, ext$years)
  all_rasters[[k]] <- r
  cat(sprintf("  %d layers (%d-%d)\n",
              nlyr(r), min(ext$years), max(ext$years)))
  if (length(missing_years)) {
    cat(sprintf("  WARNING: %d years missing from ZIP: %s\n",
                length(missing_years),
                paste(missing_years, collapse = ", ")))
  }
}
cat(sprintf("\n[INFO] Loaded %d covariates into all_rasters.\n", length(all_rasters)))

#  COVERAGE REPORT
coverage <- bind_rows(lapply(names(all_rasters), function(k) {
  spec <- covariate_spec %>% filter(cov_key == k)   # FIXED: was key
  r    <- all_rasters[[k]]
  if (spec$is_static) {
    return(tibble(cov_key = k, is_static = TRUE,
                  n_layers = 1L,
                  min_year = NA_integer_, max_year = NA_integer_,
                  years_missing = ""))
  }
  yrs  <- get_year(names(r))
  miss <- setdiff(years_all, yrs)
  tibble(cov_key = k, is_static = FALSE,
         n_layers = nlyr(r),
         min_year = min(yrs), max_year = max(yrs),
         years_missing = if (length(miss)) paste(miss, collapse = ",") else "")
}))
cat("\n============================================================\n")
cat("COVERAGE 2000-2030\n")
cat("============================================================\n")
print(coverage, n = 40)
bad <- coverage %>% filter(!is_static, n_layers != 31)
if (nrow(bad)) {
  cat("\n[WARN] These covariates do not cover all 31 years:\n")
  print(bad)
} else {
  cat("\n[OK] Every dynamic covariate covers 2000-2030 (31 layers).\n")
}

#  STANDARDISE EVERY LAYER 2000-2030
#   Baseline for z-score is 2000-2025 (comparable to SAE pipeline),
#   but all 31 layers (2000-2030) are produced and kept.
clean_raster   <- function(r) { r[!is.finite(r)] <- NA; r }
baseline_years <- 2000:2025
select_transform <- function(r, preferred) {
  vals <- as.vector(values(r))
  vals <- vals[!is.na(vals) & is.finite(vals)]
  if (!length(vals)) return("raw")
  if (length(vals) > 50000) vals <- sample(vals, 50000)
  skew <- function(x) {
    m2 <- mean((x - mean(x))^2); m3 <- mean((x - mean(x))^3)
    if (m2 == 0) return(0); m3 / (m2^(3/2))
  }
  skew_raw <- skew(vals)
  min_val  <- min(vals, na.rm = TRUE)
  can_log  <- min_val >= 0
  can_sqrt <- min_val >= 0
  cand <- c(raw = abs(skew_raw))
  if (can_log)  cand <- c(cand, log1p = abs(skew(log1p(vals))))
  if (can_sqrt) cand <- c(cand, sqrt  = abs(skew(sqrt(vals))))
  best     <- names(cand)[which.min(cand)]
  best_val <- cand[best]
  raw_val  <- abs(skew_raw)
  if (raw_val < 0.5)                               return("raw")
  if (best != "raw" && (raw_val - best_val) < 0.2) return("raw")
  if (preferred %in% names(cand) &&
      abs(cand[preferred] - best_val) < 0.05)      return(preferred)
  return(best)
}
apply_transform <- function(r, method) {
  switch(method,
         raw   = r,
         log1p = app(r, function(x) log1p(x)),
         sqrt  = app(r, function(x) sqrt(x)),
         r)
}
cat("\n============================================================\n")
cat("STANDARDISING EVERY LAYER 2000-2030\n")
cat("============================================================\n")
all_standardized <- list()
manifest         <- list()
for (k in names(all_rasters)) {
  spec <- covariate_spec %>% filter(cov_key == k)   # FIXED: was key
  cat(sprintf("\n[%s]\n", k))
  #  Static 
  if (spec$is_static) {
    r_raw  <- all_rasters[[k]]
    r_cln  <- clean_raster(r_raw)
    method <- select_transform(r_cln, spec$preferred_transform)
    r_tr   <- apply_transform(r_cln, method)
    mu  <- global(r_tr, "mean", na.rm = TRUE)[1, 1]
    sdv <- global(r_tr, "sd",   na.rm = TRUE)[1, 1]
    if (is.na(sdv) || sdv == 0) { cat("  SD zero — skipping\n"); next }
    r_std <- app(r_tr, function(x) (x - mu) / sdv)
    names(r_std) <- spec$internal_name
    all_standardized[[k]] <- r_std
    manifest[[k]] <- tibble(
      cov_key = k, internal_name = spec$internal_name,
      is_static = TRUE, n_layers = 1L,
      year_min = NA_integer_, year_max = NA_integer_,
      transform = method, mean_baseline = mu, sd_baseline = sdv)
    cat(sprintf("  static  transform=%s  mu=%.4f  sd=%.4f\n", method, mu, sdv))
    next
  }
  #  Dynamic  
  r_raw <- all_rasters[[k]]
  yrs   <- get_year(names(r_raw))
  r_cln  <- clean_raster(r_raw)
  method <- select_transform(r_cln, spec$preferred_transform)
  r_tr   <- apply_transform(r_cln, method)
  base_pos <- which(yrs %in% baseline_years)
  if (!length(base_pos)) { cat("  no baseline — skipping\n"); next }
  r_base <- r_tr[[base_pos]]
  mu     <- global(r_base, "mean", na.rm = TRUE)[1, 1]
  sdv    <- global(r_base, "sd",   na.rm = TRUE)[1, 1]
  if (is.na(sdv) || sdv == 0) { cat("  SD zero — skipping\n"); next }
  r_std <- app(r_tr, function(x) (x - mu) / sdv)
  names(r_std) <- paste0(spec$internal_name, "_", yrs)
  all_standardized[[k]] <- r_std
  manifest[[k]] <- tibble(
    cov_key = k, internal_name = spec$internal_name,
    is_static = FALSE, n_layers = nlyr(r_std),
    year_min = min(yrs), year_max = max(yrs),
    transform = method, mean_baseline = mu, sd_baseline = sdv)
  cat(sprintf("  %d layers (%d-%d)  transform=%s  mu=%.4f  sd=%.4f\n",
              nlyr(r_std), min(yrs), max(yrs), method, mu, sdv))
}
covariate_manifest <- bind_rows(manifest)
cat("\n============================================================\n")
cat("STANDARDISATION COMPLETE\n")
cat("============================================================\n")
print(covariate_manifest)

#  VERIFY OUTPUT
cat("\n============================================================\n")
cat("OUTPUT CONTRACT CHECK\n")
cat("============================================================\n")

missing_keys <- setdiff(covariate_spec$cov_key, names(all_standardized))
cat(sprintf("  Expected covariates : %d\n", length(covariate_spec$cov_key)))
cat(sprintf("  Present             : %d\n", length(all_standardized)))
if (length(missing_keys)) {
  cat("  MISSING             :", paste(missing_keys, collapse = ", "), "\n")
} else {
  cat("  MISSING             : none\n")
}
n_static_expected  <- sum(covariate_spec$is_static)
n_dynamic_expected <- sum(!covariate_spec$is_static)
ok_dynamic <- 0; ok_static <- 0; problems <- character(0)
for (k in names(all_standardized)) {
  spec <- covariate_spec %>% filter(cov_key == k)   # FIXED: was key
  r    <- all_standardized[[k]]
  n    <- nlyr(r)
  if (spec$is_static) {
    if (n == 1) ok_static <- ok_static + 1
    else problems <- c(problems, sprintf("%s: expected 1 layer, got %d", k, n))
  } else {
    yrs <- get_year(names(r))
    if (n == 31 && min(yrs) == 2000 && max(yrs) == 2030) {
      ok_dynamic <- ok_dynamic + 1
    } else {
      problems <- c(problems,
                    sprintf("%s: expected 31 layers (2000-2030), got %d (%d-%d)",
                            k, n, min(yrs), max(yrs)))
    }
  }
}
cat(sprintf("  Static OK           : %d / %d\n", ok_static,  n_static_expected))
cat(sprintf("  Dynamic OK          : %d / %d\n", ok_dynamic, n_dynamic_expected))
if (length(problems)) {
  cat("\n  PROBLEMS:\n")
  for (p in problems) cat("   -", p, "\n")
}
cat("\nLayer-name preview (first 2 + last 1 per covariate):\n")
for (k in names(all_standardized)) {
  nm <- names(all_standardized[[k]])
  cat(sprintf("  %-30s : %s ... %s\n",
              k,
              paste(head(nm, 2), collapse = ", "),
              tail(nm, 1)))
}
stopifnot(exists("all_standardized"),
          length(all_standardized) == 24)
cat("Phase B OK:", length(all_standardized), "covariates\n")

#  MODEL COMPARISON (train/test only)
# This stage answers: "Which model formulation best predicts the held-out
edu_dir <- file.path(cfg$gbd_root, "education")
save_dir <- NULL  # you can seva any out put on you computer 

#  Dependencies 
if (!exists("all_standardized") || length(all_standardized) == 0) {
  stop("\n  `all_standardized` not found.\n",
       "Run the Zenodo covariate loader BEFORE this pipeline.\n",
       call. = FALSE)
}
if (!is.character(edu_dir) || !nzchar(edu_dir) || !dir.exists(edu_dir)) {
  stop("\n  `edu_dir` is not set or does not exist:\n    ", edu_dir,
       "\n  Unzip the GBD education ZIP and set `edu_dir` to that folder.\n",
       call. = FALSE)
}

#================================================
# Covariates from GBD (IHME): manual download
#================================================
# These covariates come from the IHME Global Burden of Disease (GBD) geospatial
# estimates. They cannot be shared with this code (IHME non-commercial user agreement),
# so each user must download them from GHDx:
#   1. Register at https://ghdx.healthdata.org and accept the user agreement.
#   2. Download the rasters: education, WASH, water, HIV, diarrhoea, anaemia,
#      stunting, DPT1, DPT3, exclusive breastfeeding and severe wasting.
#   3. Save each covariate in its own sub-folder of your GBD folder (gbd_root,
#      set in the CONFIG).
# The GHDx files cover many countries; the code clips them to the study area
# and reads them directly. Nothing is saved on your computer.

#---- 1. Education ----
edu_prefix     <- "ETH_education_"
edu_years_hist <- 2000:2017
years_train    <- 2000:2014
years_test     <- 2015:2017
years_all      <- edu_years_hist
n_bins         <- 30
set.seed(20260829)

# Covariate map (short name -> key in all_standardized) this covaraites are use for as independent for education 
covariate_defs <- list(
  ntl   = list(std_key = "ntl",       is_static = FALSE),
  built = list(std_key = "built",     is_static = FALSE),
  smod  = list(std_key = "smod",      is_static = FALSE),
  spi   = list(std_key = "spi3",      is_static = FALSE),
  elev  = list(std_key = "elevation", is_static = TRUE),
  slope = list(std_key = "slope",     is_static = TRUE)
)
missing_keys <- character(0)
for (nm in names(covariate_defs))
  if (!covariate_defs[[nm]]$std_key %in% names(all_standardized))
    missing_keys <- c(missing_keys, covariate_defs[[nm]]$std_key)
if (length(missing_keys))
  stop("\n  Missing from `all_standardized`:\n    ",
       paste(unique(missing_keys), collapse = "\n    "),
       "\n  Re-run the Zenodo covariate loader.\n", call. = FALSE)

# Cache helpers — silent no-ops when save_dir is NULL 
edu_path <- function(name) {
  if (is.null(save_dir)) return(NA_character_)
  file.path(save_dir, paste0("EDU_", name))
}
has_edu <- function(name) {
  p <- edu_path(name); !is.na(p) && file.exists(p)
}
save_edu <- function(obj, name) {
  p <- edu_path(name); if (is.na(p)) return(invisible(FALSE))
  dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(obj, p); invisible(TRUE)
}
load_edu <- function(name) {
  p <- edu_path(name)
  if (is.na(p)) stop("load_edu() called but save_dir is NULL.")
  readRDS(p)
}
step_msg <- function(name, cached)
  message(if (cached) "[cache] " else "[run]   ", name)

# Read GBD target rasters + extract covariate values 
expected_edu <- file.path(edu_dir, paste0(edu_prefix, edu_years_hist, ".tif"))
missing_edu  <- expected_edu[!file.exists(expected_edu)]
if (length(missing_edu))
  stop("\n  Education rasters missing (first 3 of ", length(missing_edu), "):\n    ",
       paste(head(missing_edu, 3), collapse = "\n    "),
       "\n  Expected: ", edu_prefix, "2000.tif … ", edu_prefix, "2017.tif\n",
       call. = FALSE)

edu_stack   <- rast(expected_edu)
template    <- edu_stack[[1]]
valid_cells <- which(!is.na(values(template)))
coords      <- xyFromCell(template, valid_cells)
n_pix       <- length(valid_cells)
edu_vals    <- values(edu_stack)[valid_cells, , drop = FALSE]

get_cov_vals <- function(r, wanted) {
  yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
  idx <- match(wanted, yrs)
  if (any(is.na(idx)))
    stop("Covariate missing years: ",
         paste(wanted[is.na(idx)], collapse = ", "), call. = FALSE)
  values(r[[idx]])[valid_cells, , drop = FALSE]
}

cov_vals      <- list()
cov_is_static <- list()
for (nm in names(covariate_defs)) {
  spec <- covariate_defs[[nm]]
  r    <- all_standardized[[spec$std_key]]
  if (spec$is_static) {
    cov_vals[[nm]]      <- values(r[[1]])[valid_cells]
    cov_is_static[[nm]] <- TRUE
  } else {
    cov_vals[[nm]]      <- get_cov_vals(r, years_all)
    cov_is_static[[nm]] <- FALSE
  }
}

message("[setup] GBD rasters OK        : ", edu_dir)
message("[setup] Covariates from memory : ", length(all_standardized), " covariates")
message("[setup] Education years        : ", min(edu_years_hist), "-", max(edu_years_hist))

#   HISTORICAL PANEL (2000-2017 only)
if (has_edu("panel.rds")) {
  step_msg("panel.rds", TRUE)
  panel_data <- load_edu("panel.rds")
  panel      <- panel_data$panel
} else {
  step_msg("panel.rds", FALSE)
  
  panel_list <- vector("list", length(edu_years_hist))
  for (i in seq_along(edu_years_hist)) {
    yr <- edu_years_hist[i]
    d  <- data.frame(
      pixel_id  = seq_len(n_pix),
      x         = coords[, 1],
      y         = coords[, 2],
      year      = yr,
      education = edu_vals[, i])
    for (nm in names(cov_vals))
      d[[nm]] <- if (cov_is_static[[nm]]) cov_vals[[nm]] else cov_vals[[nm]][, i]
    panel_list[[i]] <- d
  }
  panel <- bind_rows(panel_list) |> filter(!is.na(education))
  for (nm in names(cov_vals)) panel <- panel[!is.na(panel[[nm]]), ]
  
  panel <- panel |>
    group_by(pixel_id) |> arrange(year, .by_group = TRUE) |>
    mutate(edu_lag = dplyr::lag(education)) |> ungroup() |>
    filter(!is.na(edu_lag))
  
  panel$year_id <- panel$year - min(edu_years_hist) + 1L
  panel$time    <- panel$year - min(edu_years_hist)
  
  save_edu(list(panel = panel), "panel.rds")
}

cat("Panel rows:", nrow(panel), "\n")

# VIF + CORRELATION SELECTION (on training years only)
if (has_edu("vif_selection.rds")) {
  step_msg("vif_selection.rds", TRUE)
  vif_out       <- load_edu("vif_selection.rds")
  selected_covs <- vif_out$selected_covs
} else {
  step_msg("vif_selection.rds", FALSE)
  
  cat("\n--- VIF selection (threshold > 10) ---\n")
  vif_data <- panel[panel$year %in% years_train,
                    names(covariate_defs), drop = FALSE] |> na.omit()
  if (nrow(vif_data) > 10000) {
    set.seed(20260829)
    vif_data <- vif_data[sample.int(nrow(vif_data), 10000), , drop = FALSE]
  }
  remaining <- names(covariate_defs)
  repeat {
    if (length(remaining) <= 2) break
    df_v <- vif_data[, remaining, drop = FALSE]; df_v$.dummy <- 1:nrow(df_v)
    v <- car::vif(lm(.dummy ~ ., data = df_v)); df_v$.dummy <- NULL
    if (max(v) <= 10) { vif_vals <- v; break }
    cat(sprintf("  Drop %-8s (VIF = %.2f)\n",
                names(v)[which.max(v)], max(v)))
    remaining <- setdiff(remaining, names(v)[which.max(v)])
  }
  if (!exists("vif_vals")) vif_vals <- v
  cat("  Surviving after VIF:", paste(remaining, collapse = ", "), "\n")
  cat("\n--- Correlation selection (|r| > 0.8) ---\n")
  cm <- cor(vif_data[, remaining, drop = FALSE], use = "pairwise.complete.obs")
  hp <- which(abs(cm) > 0.8 & abs(cm) < 1, arr.ind = TRUE)
  dropped_for_corr <- character(0)
  if (nrow(hp) > 0) {
    hp <- hp[order(-abs(cm[hp])), , drop = FALSE]
    for (i in seq_len(nrow(hp))) {
      r1 <- rownames(cm)[hp[i, 1]]; r2 <- colnames(cm)[hp[i, 2]]
      if (r1 == r2 || !r1 %in% remaining || !r2 %in% remaining) next
      v1 <- vif_vals[r1] %||% 1; v2 <- vif_vals[r2] %||% 1
      drop <- if (v1 >= v2) r1 else r2
      cat(sprintf("  Drop %-8s (r = %.2f with %s)\n", drop,
                  cm[r1, r2], setdiff(c(r1, r2), drop)))
      dropped_for_corr <- c(dropped_for_corr, drop)
      remaining <- setdiff(remaining, drop)
    }
  } else cat("  None above 0.8\n")
  selected_covs <- remaining
  vif_out <- list(vif_values       = vif_vals,
                  cor_matrix       = cm,
                  dropped_for_corr = dropped_for_corr,
                  selected_covs    = selected_covs)
  save_edu(vif_out, "vif_selection.rds")
}
cat(sprintf("\n[SELECTION] Final (%d): %s\n",
            length(selected_covs), paste(selected_covs, collapse = ", ")))

#  TRAIN/TEST SPLIT + RW2 BINNING
if (has_edu("binned_train_test.rds")) {
  step_msg("binned_train_test.rds", TRUE)
  bt <- load_edu("binned_train_test.rds")
  panel_train_inla <- bt$panel_train_inla
  panel_test_inla  <- bt$panel_test_inla
} else {
  step_msg("binned_train_test.rds", FALSE)
  panel_train_inla <- panel[panel$year %in% years_train, ]
  panel_test_inla  <- panel[panel$year %in% years_test, ]
  for (v in selected_covs) {
    panel_train_inla[[paste0(v, "_bin")]] <-
      inla.group(panel_train_inla[[v]], n = n_bins, method = "quantile")
    bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
    panel_test_inla[[paste0(v, "_bin")]] <- vapply(
      panel_test_inla[[v]], function(x) bv[which.min(abs(bv - x))], numeric(1))
  }
  panel_train_inla$Intercept <- 1; panel_test_inla$Intercept <- 1
  panel_train_inla$response  <- panel_train_inla$education
  panel_test_inla$response   <- panel_test_inla$education
  save_edu(list(panel_train_inla = panel_train_inla,
                panel_test_inla  = panel_test_inla),
           "binned_train_test.rds")
}
cat("Train rows:", nrow(panel_train_inla),
    "| Test rows:", nrow(panel_test_inla), "\n")

#  SPDE MESH (needed by M4)
if (has_edu("mesh_spde.rds")) {
  step_msg("mesh_spde.rds", TRUE)
  mesh_obj <- load_edu("mesh_spde.rds")
  mesh <- mesh_obj$mesh; spde <- mesh_obj$spde; spde_index <- mesh_obj$spde_index
} else {
  step_msg("mesh_spde.rds", FALSE)
  set.seed(123)
  coords_mesh <- as.matrix(unique(panel[, c("x", "y")]))
  if (nrow(coords_mesh) > 3000L)
    coords_mesh <- coords_mesh[sample.int(nrow(coords_mesh), 3000L), ]
  mesh <- fm_mesh_2d_inla(loc = coords_mesh,
                          max.edge = c(120000, 300000),
                          cutoff = 30000,
                          offset = c(200000, 400000))
  spde <- inla.spde2.pcmatern(mesh, alpha = 2,
                              prior.range = c(100000, 0.5),
                              prior.sigma = c(1, 0.01), constr = TRUE)
  spde_index <- inla.spde.make.index("spatial", n.spde = spde$n.spde)
  save_edu(list(mesh = mesh, spde = spde, spde_index = spde_index), "mesh_spde.rds")
}

cat("Mesh nodes:", mesh$n, "\n")

# MODEL FORMULAS
rw2_terms <- paste(
  paste0("f(", selected_covs, "_bin, model='rw2', scale.model=TRUE, constr=TRUE)"),
  collapse = " + ")
n_year <- length(edu_years_hist)
formula_M1 <- as.formula(paste(
  "response ~ -1 + Intercept + edu_lag +", rw2_terms,
  "+ f(year_id, model='ar1', values = 1:", n_year, ")"))
formula_M2 <- as.formula(paste(
  "response ~ -1 + Intercept +", rw2_terms,
  "+ f(year_id, model='ar1', values = 1:", n_year, ")"))
formula_M3 <- as.formula(paste(
  "response ~ -1 + Intercept + edu_lag + time +", rw2_terms))
formula_M4 <- as.formula(paste(
  "response ~ -1 + Intercept + edu_lag +", rw2_terms,
  "+ f(spatial, model=spde) + f(year_id, model='ar1', values = 1:", n_year, ")"))
model_formulas <- list(M1 = formula_M1, M2 = formula_M2,
                       M3 = formula_M3, M4 = formula_M4)

#  FIT M1, M2, M3, M4
inla.setOption(num.threads = "1:1")   # single-threaded, most memory-efficient
fit_non_spatial_test <- function(formula, name) {
  cache_name <- paste0("fit_", name, "_test.rds")
  if (has_edu(cache_name)) { step_msg(cache_name, TRUE); return(load_edu(cache_name)) }
  step_msg(cache_name, FALSE)
  combined <- bind_rows(panel_train_inla,
                        panel_test_inla |> mutate(response = NA_real_))
  fit <- tryCatch(
    inla(formula, data = combined, family = "gaussian",
         control.predictor = list(compute = TRUE),
         control.compute   = list(dic = TRUE, waic = TRUE),
         control.inla      = list(strategy = "simplified.laplace",
                                  int.strategy = "eb"),
         verbose = FALSE),
    error = function(e) {
      message("[INLA] ", name, " retrying with gaussian strategy...")
      inla(formula, data = combined, family = "gaussian",
           control.predictor = list(compute = TRUE),
           control.compute   = list(dic = TRUE, waic = TRUE),
           control.inla      = list(strategy = "gaussian",
                                    int.strategy = "eb"),
           verbose = FALSE)
    }
  )
  pred <- fit$summary.fitted.values[(nrow(panel_train_inla) + 1):nrow(combined), ]
  res <- list(name = name, fit_summary_fixed = fit$summary.fixed,
              dic = fit$dic$dic, waic = fit$waic$waic,
              test_truth = panel_test_inla$education,
              test_pred_mean = pred$mean, test_pred_sd = pred$sd,
              test_pred_low = pred$`0.025quant`,
              test_pred_high = pred$`0.975quant`)
  save_edu(res, cache_name); res
}
fit_spatial_test <- function(formula, name) {
  cache_name <- paste0("fit_", name, "_test.rds")
  if (has_edu(cache_name)) { step_msg(cache_name, TRUE); return(load_edu(cache_name)) }
  step_msg(cache_name, FALSE)
  A_train <- inla.spde.make.A(mesh, loc = as.matrix(panel_train_inla[, c("x","y")]))
  A_test  <- inla.spde.make.A(mesh, loc = as.matrix(panel_test_inla[,  c("x","y")]))
  effects_cols <- c("Intercept", "edu_lag",
                    paste0(selected_covs, "_bin"), "year_id")
  s_tr <- inla.stack(data = list(response = panel_train_inla$response),
                     A = list(1, A_train),
                     effects = list(panel_train_inla[, effects_cols],
                                    spatial = spde_index$spatial),
                     tag = "train")
  s_te <- inla.stack(data = list(response = rep(NA_real_, nrow(panel_test_inla))),
                     A = list(1, A_test),
                     effects = list(panel_test_inla[, effects_cols],
                                    spatial = spde_index$spatial),
                     tag = "test")
  full <- inla.stack(s_tr, s_te)
  fit <- tryCatch(
    inla(formula, data = inla.stack.data(full), family = "gaussian",
         control.predictor = list(A = inla.stack.A(full), compute = TRUE),
         control.compute   = list(dic = TRUE, waic = TRUE),
         control.inla      = list(strategy = "simplified.laplace",
                                  int.strategy = "eb"),
         verbose = FALSE),
    error = function(e) {
      message("[INLA] ", name, " retrying with gaussian strategy...")
      inla(formula, data = inla.stack.data(full), family = "gaussian",
           control.predictor = list(A = inla.stack.A(full), compute = TRUE),
           control.compute   = list(dic = TRUE, waic = TRUE),
           control.inla      = list(strategy = "gaussian",
                                    int.strategy = "eb"),
           verbose = FALSE)
    }
  )
  pred <- fit$summary.fitted.values[inla.stack.index(full, "test")$data, ]
  res <- list(name = name, fit_summary_fixed = fit$summary.fixed,
              dic = fit$dic$dic, waic = fit$waic$waic,
              test_truth = panel_test_inla$education,
              test_pred_mean = pred$mean, test_pred_sd = pred$sd,
              test_pred_low = pred$`0.025quant`,
              test_pred_high = pred$`0.975quant`)
  save_edu(res, cache_name); res
}
results <- list(
  M1 = fit_non_spatial_test(formula_M1, "M1"),
  M2 = fit_non_spatial_test(formula_M2, "M2"),
  M3 = fit_non_spatial_test(formula_M3, "M3"),
  M4 = fit_spatial_test    (formula_M4, "M4")
)
#   M5 LightGBM

ml_feature_cols <- c(selected_covs, "edu_lag", "time")
if (has_edu("fit_M5_test.rds")) {
  step_msg("fit_M5_test.rds", TRUE)
  results$M5 <- load_edu("fit_M5_test.rds")
} else {
  step_msg("fit_M5_test.rds", FALSE)
  tr_fit <- panel_train_inla[panel_train_inla$year <= 2013, ]
  tr_val <- panel_train_inla[panel_train_inla$year == 2014, ]
  lgb_fit <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data   = lgb.Dataset(as.matrix(tr_fit[, ml_feature_cols]), label = tr_fit$response),
    valids = list(val = lgb.Dataset(as.matrix(tr_val[, ml_feature_cols]),
                                    label = tr_val$response)),
    nrounds = 2000, early_stopping_rounds = 50, verbose = -1)
  results$M5 <- list(
    name = "M5", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$education,
    test_pred_mean = predict(lgb_fit, as.matrix(panel_test_inla[, ml_feature_cols])),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    best_iter = lgb_fit$best_iter)
  save_edu(results$M5, "fit_M5_test.rds")
}

#  M6 Elastic Net
if (has_edu("fit_M6_test.rds")) {
  step_msg("fit_M6_test.rds", TRUE)
  results$M6 <- load_edu("fit_M6_test.rds")
} else {
  step_msg("fit_M6_test.rds", FALSE)
  x_train <- as.matrix(panel_train_inla[, ml_feature_cols])
  y_train <- panel_train_inla$response
  x_test  <- as.matrix(panel_test_inla[,  ml_feature_cols])
  enet_fit  <- cv.glmnet(x_train, y_train, alpha = 0.5, nfolds = 5)
  pred_mean <- as.numeric(predict(enet_fit, newx = x_test, s = "lambda.min"))
  results$M6 <- list(
    name = "M6", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$education,
    test_pred_mean = pred_mean, test_pred_sd = NA_real_,
    test_pred_low = NA_real_, test_pred_high = NA_real_,
    lambda_min = enet_fit$lambda.min)
  save_edu(results$M6, "fit_M6_test.rds")
}

# M7 Stacking (weights learned on 2014 validation)
if (has_edu("fit_M7_test.rds")) {
  step_msg("fit_M7_test.rds", TRUE)
  results$M7    <- load_edu("fit_M7_test.rds")
  stack_weights <- results$M7$stack_weights
} else {
  step_msg("fit_M7_test.rds", FALSE)
  val_fit_years <- 2000:2013
  val_year      <- 2014
  panel_valfit  <- panel_train_inla[panel_train_inla$year %in% val_fit_years, ]
  panel_val     <- panel_train_inla[panel_train_inla$year == val_year, ]
  
  # --- M1 on validation split ---
  combined <- bind_rows(panel_valfit, panel_val |> mutate(response = NA_real_))
  fit <- inla(formula_M1, data = combined, family = "gaussian",
              control.predictor = list(compute = TRUE),
              control.inla      = list(strategy = "gaussian", int.strategy = "eb"))
  val_M1 <- fit$summary.fitted.values[(nrow(panel_valfit)+1):nrow(combined), "mean"]
  
  # --- M4 on validation split ---
  effects_cols <- c("Intercept", "edu_lag",
                    paste0(selected_covs, "_bin"), "year_id")
  A_valfit <- inla.spde.make.A(mesh, loc = as.matrix(panel_valfit[, c("x","y")]))
  A_val    <- inla.spde.make.A(mesh, loc = as.matrix(panel_val[,  c("x","y")]))
  s_vf <- inla.stack(data = list(response = panel_valfit$response),
                     A = list(1, A_valfit),
                     effects = list(panel_valfit[, effects_cols],
                                    spatial = spde_index$spatial), tag = "fit")
  s_v  <- inla.stack(data = list(response = rep(NA_real_, nrow(panel_val))),
                     A = list(1, A_val),
                     effects = list(panel_val[, effects_cols],
                                    spatial = spde_index$spatial), tag = "val")
  full <- inla.stack(s_vf, s_v)
  fit4 <- inla(formula_M4, data = inla.stack.data(full), family = "gaussian",
               control.predictor = list(A = inla.stack.A(full), compute = TRUE),
               control.inla      = list(strategy = "gaussian", int.strategy = "eb"))
  val_M4 <- fit4$summary.fitted.values[inla.stack.index(full, "val")$data, "mean"]
  
  # --- M5 on validation split ---
  lgb_val <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data   = lgb.Dataset(as.matrix(panel_valfit[, ml_feature_cols]),
                         label = panel_valfit$response),
    nrounds = results$M5$best_iter, verbose = -1)
  val_M5 <- predict(lgb_val, as.matrix(panel_val[, ml_feature_cols]))
  
  # --- QP weights ---
  P <- cbind(M1 = val_M1, M4 = val_M4, M5 = val_M5)
  y <- panel_val$response
  Amat <- cbind(rep(1, ncol(P)), diag(ncol(P)))
  qp <- solve.QP(crossprod(P) + diag(1e-8, ncol(P)),
                 crossprod(P, y),
                 Amat, c(1, rep(0, ncol(P))), meq = 1)
  stack_weights <- setNames(qp$solution, colnames(P))
  cat("Stacking weights (M1, M4, M5):",
      paste(round(stack_weights, 3), collapse = ", "), "\n")
  
  test_pred_mean <- stack_weights["M1"] * results$M1$test_pred_mean +
    stack_weights["M4"] * results$M4$test_pred_mean +
    stack_weights["M5"] * results$M5$test_pred_mean
  
  results$M7 <- list(
    name = "M7", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$education,
    test_pred_mean = test_pred_mean, test_pred_sd = NA_real_,
    test_pred_low = NA_real_, test_pred_high = NA_real_,
    stack_weights = stack_weights)
  save_edu(results$M7, "fit_M7_test.rds")
}

#  COMPARISON TABLE + BEST MODEL
score_model <- function(r) {
  err <- r$test_pred_mean - r$test_truth
  data.frame(
    model       = r$name,
    test_RMSE   = sqrt(mean(err^2, na.rm = TRUE)),
    test_MAE    = mean(abs(err),   na.rm = TRUE),
    coverage_95 = if (all(is.na(r$test_pred_low))) NA_real_ else
      mean(r$test_truth >= r$test_pred_low &
             r$test_truth <= r$test_pred_high, na.rm = TRUE),
    DIC  = r$dic, WAIC = r$waic,
    stringsAsFactors = FALSE)
}
comparison_table <- bind_rows(lapply(
  results[c("M1","M2","M3","M4","M5","M6","M7")], score_model)) |>
  arrange(test_RMSE)
print(comparison_table)
best_model_name <- comparison_table$model[1]
cat("\n[BEST MODEL]", best_model_name, "\n")

best_info <- list(
  best_model_name  = best_model_name,
  best_formula     = if (best_model_name %in% names(model_formulas))
    model_formulas[[best_model_name]] else NULL,
  selected_covs    = selected_covs,
  stack_weights    = if (best_model_name == "M7") stack_weights else NULL,
  comparison_table = comparison_table)
save_edu(comparison_table, "comparison_table.rds")
save_edu(best_info,        "best_model.rds")

cat("\n=== STAGE 1 COMPLETE ===\n")
cat("Objects in memory for the FORECAST stage:\n")
cat("  panel                  :", nrow(panel),            "rows\n")
cat("  panel_train_inla       :", nrow(panel_train_inla), "rows\n")
cat("  panel_test_inla        :", nrow(panel_test_inla),  "rows\n")
cat("  results (M1..M7)       :", length(results),        "models\n")
cat("  comparison_table       :", nrow(comparison_table), "rows\n")
cat("  best_model_name        :", best_model_name,        "\n")
cat("  selected_covs          :", paste(selected_covs, collapse = ", "), "\n")
cat("  stack_weights          :",
    if (!is.null(stack_weights)) paste(round(stack_weights, 3), collapse = ", ") else "n/a", "\n")
cat("  mesh / spde / spde_index : available for the forecast script\n")
cat("  formula_M1..M4         : available for the forecast script\n")
cat("  template, coords, valid_cells, n_pix : available\n")
cat("\nNEXT STEP: run the forecast script (2018-2030). It reads `best_model_name`,\n")
cat("           `results`, `stack_weights`, `mesh`, `spde_index`, `selected_covs`,\n")
cat("           and `formula_M1..M4` from this session — no disk round-trip needed.\n")


#  Confirm required in-memory objects
required <- c("panel", "template", "valid_cells", "coords", "n_pix",
              "panel_train_inla", "selected_covs", "best_info",
              "stack_weights", "best_model_name",
              "mesh", "spde", "spde_index",
              "covariate_defs", "all_standardized",
              "edu_prefix", "edu_years_hist")
missing <- required[!vapply(required, exists, logical(1))]
if (length(missing))
  stop("\n  These objects are not in the R session:\n    ",
       paste(missing, collapse = "\n    "),
       "\n  Run Stage 1 (model comparison) first.\n", call. = FALSE)

train_df      <- panel_train_inla
best_info     <- best_info
selected_covs <- best_info$selected_covs

#   Stacking weights 
if (!exists("stack_weights") || is.null(stack_weights)) {
  stack_weights <- results$M7$stack_weights
}
cat("Stacking weights:\n"); print(stack_weights)

#   Parameters and binning helper
edu_years_hist <- 2000:2017
forecast_years <- 2018:2030
n_bins         <- 30
n_pix          <- length(valid_cells)
make_bin_map <- function(train_vals, n_bins) {
  force(train_vals); force(n_bins)
  probs  <- seq(0, 1, length.out = n_bins + 1)
  breaks <- unique(quantile(train_vals, probs = probs, na.rm = TRUE))
  bin_idx_train <- cut(train_vals, breaks = breaks, include.lowest = TRUE, labels = FALSE)
  bin_means <- tapply(train_vals, bin_idx_train, mean, na.rm = TRUE)
  bin_means <- bin_means[!is.na(bin_means)]
  function(new_vals) {
    if (anyNA(new_vals)) new_vals[is.na(new_vals)] <- median(train_vals, na.rm = TRUE)
    bin_idx <- cut(new_vals, breaks = breaks, include.lowest = TRUE, labels = FALSE)
    mapped  <- bin_means[bin_idx]
    if (anyNA(mapped)) {
      mn <- min(bin_means, na.rm = TRUE); mx <- max(bin_means, na.rm = TRUE)
      mapped[is.na(mapped)] <- ifelse(new_vals[is.na(mapped)] < mn, mn, mx)
    }
    if (any(!is.finite(mapped))) mapped[!is.finite(mapped)] <- mean(bin_means, na.rm = TRUE)
    mapped
  }
}

bin_maps <- list()
for (v in selected_covs) bin_maps[[v]] <- make_bin_map(train_df[[v]], n_bins)

#   Build full historical dataset with binned covariates
hist_df <- panel %>%
  select(pixel_id, x, y, year, year_id, time, education, all_of(selected_covs)) %>%
  rename(response = education) %>%
  mutate(Intercept = 1)

for (v in selected_covs)
  hist_df[[paste0(v, "_bin")]] <- bin_maps[[v]](hist_df[[v]])

hist_df <- hist_df %>%
  left_join(panel %>% select(pixel_id, year, edu_lag), by = c("pixel_id", "year")) %>%
  filter(!is.na(edu_lag))

#  Fit M1
rw2_terms <- paste(
  paste0("f(", selected_covs, "_bin, model='rw2', scale.model=TRUE, constr=TRUE)"),
  collapse = " + ")
formula_M1_full <- as.formula(
  paste("response ~ -1 + Intercept + edu_lag +", rw2_terms,
        "+ f(year_id, model='ar1', values = 1:31)"))

fit_M1_full <- inla(
  formula_M1_full,
  data = hist_df,
  family = "gaussian",
  control.predictor = list(compute = TRUE),
  control.inla      = list(strategy = "gaussian", int.strategy = "eb"),
  verbose = FALSE)
gc()

 #  Save M1 linear components (in memory) 
m1_fixed_coef <- setNames(fit_M1_full$summary.fixed$mean,
                          rownames(fit_M1_full$summary.fixed))
m1_rw2_summaries <- list()
for (v in selected_covs)
  m1_rw2_summaries[[v]] <- fit_M1_full$summary.random[[paste0(v, "_bin")]][, c("ID","mean")]
m1_ar1_summary <- fit_M1_full$summary.random[["year_id"]][, c("ID","mean")]

m1_lin <- list(fixed_coef    = m1_fixed_coef,
               rw2_summaries = m1_rw2_summaries,
               ar1_summary   = m1_ar1_summary)

#   Train global M5 (LightGBM, in memory)
ml_feature_cols <- c(selected_covs, "edu_lag", "time")
best_iter <- if (!is.null(results$M5$best_iter)) results$M5$best_iter else 500
dtrain_full <- lgb.Dataset(as.matrix(hist_df[, ml_feature_cols]),
                           label = hist_df$response)
lgb_full <- lgb.train(
  params = list(objective = "regression", metric = "rmse",
                learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50,
                seed = 123),
  data = dtrain_full, nrounds = best_iter, verbose = -1)
rm(dtrain_full); gc()

#   Fit M4 per spatial tile (in memory)
formula_M4_full <- as.formula(
  paste("response ~ -1 + Intercept + edu_lag +", rw2_terms,
        "+ f(year_id, model='ar1', values = 1:31) + f(spatial, model=spde)"))
n_tiles_x <- 3
n_tiles_y <- 3
x_breaks <- quantile(coords[,1], probs = seq(0, 1, length.out = n_tiles_x + 1))
y_breaks <- quantile(coords[,2], probs = seq(0, 1, length.out = n_tiles_y + 1))
tile_id <- integer(n_pix)
for (ix in 1:n_tiles_x) for (iy in 1:n_tiles_y) {
  xmin <- x_breaks[ix]; xmax <- x_breaks[ix+1]
  ymin <- y_breaks[iy]; ymax <- y_breaks[iy+1]
  idx <- which(coords[,1] >= xmin & coords[,1] <= xmax &
                 coords[,2] >= ymin & coords[,2] <= ymax)
  tile_id[idx] <- (ix-1)*n_tiles_y + iy
}
tiles <- unique(tile_id)
cat("Number of spatial tiles:", length(tiles), "\n")
fit_M4_tiles <- list()
for (t in tiles) {
  cat("\nProcessing tile", t, "\n")
  pix_in_tile <- which(tile_id == t)
  tile_coords <- coords[pix_in_tile, ]
  mesh_tile <- fm_mesh_2d_inla(loc = tile_coords,
                               max.edge = c(120000, 300000),
                               cutoff = 30000,
                               offset = c(100000, 300000))
  spde_tile <- inla.spde2.pcmatern(mesh_tile, alpha = 2,
                                   prior.range = c(100000, 0.5),
                                   prior.sigma = c(1, 0.01), constr = TRUE)
  spde_index_tile <- inla.spde.make.index("spatial", n.spde = spde_tile$n.spde)
  hist_tile <- hist_df %>% filter(pixel_id %in% pix_in_tile)
  A_tile    <- inla.spde.make.A(mesh_tile, loc = as.matrix(hist_tile[, c("x","y")]))
  effects_cols <- c("Intercept", "edu_lag",
                    paste0(selected_covs, "_bin"), "year_id")
  stack_tile <- inla.stack(
    data = list(response = hist_tile$response),
    A = list(1, A_tile),
    effects = list(hist_tile[, effects_cols], spatial = spde_index_tile$spatial),
    tag = "hist")
  rm(A_tile); gc()
  spde <- spde_tile
  fit_tile <- inla(
    formula_M4_full,
    data = inla.stack.data(stack_tile),
    family = "gaussian",
    control.predictor = list(A = inla.stack.A(stack_tile), compute = TRUE),
    control.inla      = list(strategy = "gaussian", int.strategy = "eb"),
    verbose = FALSE)
  
  fixed_coef <- fit_tile$summary.fixed$mean
  names(fixed_coef) <- rownames(fit_tile$summary.fixed)
  
  rw2_summaries <- list()
  for (v in selected_covs)
    rw2_summaries[[v]] <- fit_tile$summary.random[[paste0(v, "_bin")]][, c("ID","mean")]
  
  fit_M4_tiles[[as.character(t)]] <- list(
    mesh          = mesh_tile,
    spde          = spde_tile,
    spde_index    = spde_index_tile,
    fixed_coef    = fixed_coef,
    spatial_means = fit_tile$summary.random$spatial$mean,
    rw2_summaries = rw2_summaries,
    ar1_summary   = fit_tile$summary.random[["year_id"]][, c("ID","mean")],
    pixels        = pix_in_tile,
    fixed_names   = rownames(fit_tile$summary.fixed))
  rm(stack_tile, fit_tile); gc()
}

#  Projection matrices per tile 
A_pix_tiles <- list()
for (t in tiles) {
  fo <- fit_M4_tiles[[as.character(t)]]
  A_pix_tiles[[as.character(t)]] <- list(
    A      = inla.spde.make.A(fo$mesh, loc = coords[fo$pixels, , drop = FALSE]),
    pixels = fo$pixels,
    spde_index = fo$spde_index)
}

#  Recursive forecast 2018–2030 (in memory, no subprocess)
lookup_effect <- function(summary_df, values) {
  idx <- match(values, summary_df$ID)
  if (anyNA(idx)) {
    miss <- which(is.na(idx))
    for (m in miss) idx[m] <- which.min(abs(summary_df$ID - values[m]))
  }
  summary_df$mean[idx]
}
read_cov_year <- function(nm, yr) {
  spec   <- covariate_defs[[nm]]
  src_yr <- if (yr <= 2025) yr else 2025
  if (spec$is_static)
    return(values(all_standardized[[spec$std_key]][[1]])[valid_cells])
  r   <- all_standardized[[spec$std_key]]
  yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
  idx <- match(src_yr, yrs)
  if (is.na(idx)) idx <- which.min(abs(yrs - src_yr))
  values(r[[idx]])[valid_cells]
}
lag_2017_df <- panel %>% filter(year == 2017) %>% select(pixel_id, education)
current_lag <- rep(NA_real_, n_pix)
current_lag[lag_2017_df$pixel_id] <- lag_2017_df$education
if (anyNA(current_lag))
  current_lag[is.na(current_lag)] <- mean(current_lag, na.rm = TRUE)
forecast_list    <- list()
forecast_rasters <- list()

for (yr in forecast_years) {
  cat("Forecast", yr, "\n")
  pred_df <- data.frame(
    pixel_id  = seq_len(n_pix),
    x         = coords[, 1],
    y         = coords[, 2],
    year      = yr,
    year_id   = yr - min(edu_years_hist) + 1,
    time      = yr - min(edu_years_hist),
    Intercept = 1,
    edu_lag   = current_lag)
  for (nm in names(covariate_defs)) pred_df[[nm]] <- read_cov_year(nm, yr)
  for (v  in selected_covs)         pred_df[[paste0(v, "_bin")]] <- bin_maps[[v]](pred_df[[v]])
  
  # ---- M1 ----
  m1_mean <- pred_df$Intercept * m1_lin$fixed_coef["Intercept"] +
    pred_df$edu_lag   * m1_lin$fixed_coef["edu_lag"] +
    lookup_effect(m1_lin$ar1_summary, pred_df$year_id)
  for (v in selected_covs)
    m1_mean <- m1_mean + lookup_effect(m1_lin$rw2_summaries[[v]],
                                       pred_df[[paste0(v, "_bin")]])
  
  # ---- M5 ----
  m5_mean <- predict(lgb_full, as.matrix(pred_df[, ml_feature_cols]))
  
  # ---- M4 ----
  m4_mean <- numeric(n_pix)
  for (t in names(fit_M4_tiles)) {
    fo  <- fit_M4_tiles[[t]]
    pix <- fo$pixels
    A   <- A_pix_tiles[[t]]$A
    lin <- pred_df$Intercept[pix] * fo$fixed_coef["Intercept"] +
      pred_df$edu_lag[pix]   * fo$fixed_coef["edu_lag"]   +
      lookup_effect(fo$ar1_summary, pred_df$year_id[pix])
    for (v in selected_covs)
      lin <- lin + lookup_effect(fo$rw2_summaries[[v]],
                                 pred_df[[paste0(v, "_bin")]][pix])
    m4_mean[pix] <- lin + as.numeric(A %*% fo$spatial_means)
  }
  
  # ---- Ensemble ----
  m7_mean <- stack_weights["M1"] * m1_mean +
    stack_weights["M4"] * m4_mean +
    stack_weights["M5"] * m5_mean
  
  year_df <- data.frame(pixel_id = seq_len(n_pix), year = yr,
                        x = coords[, 1], y = coords[, 2],
                        pred_mean = m7_mean, pred_sd = NA_real_)
  forecast_list[[as.character(yr)]] <- year_df
  current_lag <- m7_mean
  
  r <- template; values(r) <- NA
  values(r)[valid_cells] <- m7_mean
  names(r) <- paste0(edu_prefix, yr, "_forecast_mean")
  forecast_rasters[[as.character(yr)]] <- r
}

forecast_df <- bind_rows(forecast_list)
message("Forecasting complete. Forecasts for ", nrow(forecast_df), " pixel-years.")

#  Forecast summary 
summary_stats <- forecast_df %>%
  group_by(year) %>%
  summarise(
    n_pixels   = dplyr::n(),
    mean_edu   = mean(pred_mean,   na.rm = TRUE),
    sd_edu     = sd(pred_mean,     na.rm = TRUE),
    min_edu    = min(pred_mean,    na.rm = TRUE),
    q10_edu    = quantile(pred_mean, 0.10, na.rm = TRUE),
    q25_edu    = quantile(pred_mean, 0.25, na.rm = TRUE),
    median_edu = median(pred_mean, na.rm = TRUE),
    q75_edu    = quantile(pred_mean, 0.75, na.rm = TRUE),
    q90_edu    = quantile(pred_mean, 0.90, na.rm = TRUE),
    max_edu    = max(pred_mean,    na.rm = TRUE),
    .groups = "drop")

print(summary_stats)

# STANDARDIZE EDUCATION - FULLY DATA-DRIVEN
# Period: 2000-2030
# USER INPUT — if you save the folder that contains the education rasters
# This must be the folder holding ETH_education_YYYY.tif for the years
# you want to standardise (typically the full 2000-2030 that you forecast
# in the previous stage). No other path is needed.

education_rasters_dir <- file.path(cfg$gbd_root, "education")
if (!is.character(education_rasters_dir) ||
    !nzchar(education_rasters_dir) ||
    !dir.exists(education_rasters_dir)) {
  stop("\n  `education_rasters_dir` is not set or does not exist:\n    ",
       education_rasters_dir,
       "\n  Point it at the folder with ETH_education_YYYY.tif for 2000-2030.\n",
       call. = FALSE)
}

# YEARS
years      <- 2000:2030
years_hist <- 2000:2025   # used ONLY for mean/SD and transform selection

#  DETECT EDUCATION PREFIX
cat("\n============================================================\n")
cat("Scanning folder for education rasters...\n")
cat("============================================================\n")

all_files <- list.files(
  education_rasters_dir,
  pattern = "^ETH_education_\\d{4}\\.tif$",
  full.names = TRUE,
  ignore.case = TRUE
)
if (length(all_files) == 0)
  stop("No education files found in: ", education_rasters_dir, call. = FALSE)

base_names <- tools::file_path_sans_ext(basename(all_files))
prefixes   <- sort(unique(gsub("_\\d{4}$", "", base_names)))

cat("Found", length(prefixes), "prefix(es):\n")
cat(paste("  -", prefixes), sep = "\n")
cat("\n")

# Objects that this script produces (declared up front, filled in the loop)
education_standardized   <- NULL
education_summary        <- NULL
education_metadata       <- NULL
education_readme_lines   <- character(0)

for (prefix in prefixes) {
  cat("\n============================================================\n")
  cat("Processing prefix:", prefix, "\n")
  cat("============================================================\n")
  #  Locate files, sort by year 
  file_pattern <- paste0("^", prefix, "_\\d{4}\\.tif$")
  files <- list.files(education_rasters_dir, pattern = file_pattern,
                      full.names = TRUE, ignore.case = TRUE)
  year_from_file <- as.numeric(gsub(paste0("^", prefix, "_(\\d{4})\\.tif$"),
                                    "\\1", basename(files)))
  files      <- files[order(year_from_file)]
  file_years <- year_from_file[order(year_from_file)]
  
  missing_years <- setdiff(years, file_years)
  if (length(missing_years) > 0) {
    warning("Missing years for ", prefix, ": ",
            paste(missing_years, collapse = ", "),
            " — those years will be skipped.")
    keep       <- which(file_years %in% years)
    files      <- files[keep]
    file_years <- file_years[keep]
  }
  if (length(files) == 0) {
    warning("No valid files found for ", prefix, " — skipping.")
    next
  }
  cat("  Found", length(files), "rasters (years",
      min(file_years), "-", max(file_years), ")\n")
  
  #   Geometry check 
  ref <- rast(files[1])
  for (i in seq_along(files)) {
    r <- rast(files[i])
    if (!same.crs(ref, r) ||
        nrow(ref) != nrow(r) || ncol(ref) != ncol(r) ||
        !isTRUE(all.equal(as.vector(ext(ref)), as.vector(ext(r)), tolerance = 1e-8)) ||
        !isTRUE(all.equal(res(ref), res(r), tolerance = 1e-8))) {
      stop("Geometry mismatch in: ", files[i], call. = FALSE)
    }
  }
  cat("  Geometry consistent across all years.\n")
  
  #   Load and clean 
  clean_raster <- function(r) { r[!is.finite(r)] <- NA; r }
  stack_clean  <- app(rast(files), clean_raster)
  
  #   Outlier assessment  
  cat("\n----\n")
  cat("Outlier assessment:", prefix, "(raw)\n")
  cat("----\n")
  print(global(stack_clean,
               fun = quantile,
               probs = c(0.01, 0.05, 0.25, 0.50, 0.75, 0.95, 0.99),
               na.rm = TRUE))
  cat("\nNOTE: Extreme values are NOT removed automatically.\n")
  
  #   Transform selection on 2000-2025  
  hist_idx <- which(file_years %in% years_hist)
  if (length(hist_idx) == 0) {
    warning("No historical years (2000-2025) for ", prefix, " — skipping.")
    next
  }
  stack_hist <- stack_clean[[hist_idx]]
  select_best_transform <- function(stack_hist, variable_name, sample_size = 50000) {
    vals_all <- as.vector(values(stack_hist))
    vals_vec <- vals_all[!is.na(vals_all) & is.finite(vals_all)]
    if (length(vals_vec) == 0)
      return(list(transform = "raw", suffix = "_raw_standardized"))
    vals_sample <- if (length(vals_vec) > sample_size) sample(vals_vec, sample_size) else vals_vec
    skewness <- function(x) {
      m2 <- mean((x - mean(x))^2); m3 <- mean((x - mean(x))^3)
      if (m2 == 0) return(0); m3 / (m2^(3/2))
    }
    skew_raw  <- skewness(vals_sample)
    min_val   <- min(vals_sample, na.rm = TRUE)
    can_log   <- min_val >= 0
    can_sqrt  <- min_val >= 0
    transforms <- c("raw" = abs(skew_raw))
    if (can_log)  transforms <- c(transforms, "log1p" = abs(skewness(log1p(vals_sample))))
    if (can_sqrt) transforms <- c(transforms, "sqrt"  = abs(skewness(sqrt(vals_sample))))
    best_name   <- names(transforms)[which.min(transforms)]
    best_skew   <- transforms[best_name]
    raw_skew_abs<- abs(skew_raw)
    if (raw_skew_abs < 0.5)
      return(list(transform = "raw", suffix = "_raw_standardized"))
    if (best_name != "raw" && (raw_skew_abs - best_skew) < 0.2)
      return(list(transform = "raw", suffix = "_raw_standardized"))
    
    list(transform = best_name, suffix = paste0("_", best_name, "_standardized"))
  }
  
  tr               <- select_best_transform(stack_hist, prefix)
  chosen_transform <- tr$transform
  suffix           <- tr$suffix
  cat("  Chosen transform: ", chosen_transform, "\n", sep = "")
  
  #  Apply transform to ALL years 
  stack_transformed <- switch(chosen_transform,
                              raw   = stack_clean,
                              log1p = app(stack_clean, function(x) log1p(x)),
                              sqrt  = app(stack_clean, function(x) sqrt(x)))
  
  #  Mean / SD on 2000-2025 (transformed)  
  stack_hist_trans <- stack_transformed[[hist_idx]]
  hist_mean <- global(stack_hist_trans, "mean", na.rm = TRUE)[1, 1]
  hist_sd   <- global(stack_hist_trans, "sd",   na.rm = TRUE)[1, 1]
  if (is.na(hist_sd) || hist_sd == 0) {
    warning("Historical SD is zero/NA for ", prefix, " — skipping.")
    next
  }
  cat("  Historical mean (2000-2025, transformed): ", round(hist_mean, 4), "\n", sep = "")
  cat("  Historical SD   (2000-2025, transformed): ", round(hist_sd,   4), "\n", sep = "")
  
  #   Z-score all years 
  stack_standardized <- app(stack_transformed,
                            function(x) (x - hist_mean) / hist_sd)
  
  #  Verify on historical subset  
  stack_hist_std <- stack_standardized[[hist_idx]]
  cat("  Standardized historical mean: ",
      round(global(stack_hist_std, "mean", na.rm = TRUE)[1, 1], 4), "\n", sep = "")
  cat("  Standardized historical SD  : ",
      round(global(stack_hist_std, "sd",   na.rm = TRUE)[1, 1], 4), "\n", sep = "")
  
  #   Name the layers  
  names(stack_standardized) <- paste0(prefix, "_", file_years, suffix)
  
  #   Save into memory (accumulate across prefixes) 
  if (is.null(education_standardized)) {
    education_standardized <- stack_standardized
  } else {
    education_standardized <- c(education_standardized, stack_standardized)
  }
 
  #  SUMMARY STATISTICS PER YEAR 
  valid_cells <- which(!is.na(values(stack_standardized[[1]])))
    stats_list <- lapply(seq_along(file_years), function(i) {
    vals <- values(stack_standardized[[i]])[valid_cells]
    vals <- vals[!is.na(vals) & is.finite(vals)]
    mu   <- mean(vals); s <- sd(vals)
    skew_i <- if (length(vals) >= 3) {
      m2 <- mean((vals - mu)^2); m3 <- mean((vals - mu)^3)
      if (m2 > 0) m3 / (m2^(3/2)) else 0
    } else NA
    data.frame(year = file_years[i],
               mean = mu, sd = s,
               min = min(vals), max = max(vals),
               skewness = skew_i, n_valid = length(vals))
  })
  stats_df <- bind_rows(stats_list)
  
  # Append to the running summary
  if (is.null(education_summary)) {
    education_summary <- stats_df
  } else {
    education_summary <- bind_rows(education_summary, stats_df)
  }

  # 4. METADATA 
  hist_stats        <- stats_df %>% filter(year %in% years_hist)
  hist_mean_overall <- mean(hist_stats$mean, na.rm = TRUE)
  hist_sd_overall   <- mean(hist_stats$sd,   na.rm = TRUE)
  
  metadata <- list(
    variable = "Education (GBD)",
    description = "Standardised education covariate for Ethiopia, 2000-2030",
    source = "GBD (Global Burden of Disease) 5km resolution",
    standardisation_method = "Data-driven transformation selection + Z-score",
    transformation = chosen_transform,
    historical_period = list(
      years         = years_hist,
      mean          = hist_mean_overall,
      sd            = hist_sd_overall,
      mean_skewness = mean(hist_stats$skewness, na.rm = TRUE)),
    standardisation_formula = paste0(
      "Z = (",
      switch(chosen_transform,
             raw = "X", log1p = "log1p(X)", sqrt = "sqrt(X)"),
      " - mean_historical) / sd_historical"),
    data_leakage_prevention = "Mean and SD calculated exclusively from 2000-2025",
    file_naming       = paste0(prefix, "_YYYY", suffix, ".tif"),
    years_available   = file_years,
    summary_statistics = stats_df,
    generation_info   = list(
      timestamp = Sys.time(),
      r_version = R.version.string,
      packages  = c("terra", "tidyverse", "jsonlite")))
  
  if (is.null(education_metadata)) {
    education_metadata <- list(metadata)
    names(education_metadata) <- prefix
  } else {
    education_metadata[[prefix]] <- metadata
  }
}  # end of for (prefix in prefixes)

  
  ##----  2.  Wash  ----  

  
  #   folder with historical ETH_Wash_YYYY.tif 
  wash_dir <- file.path(cfg$gbd_root, "wash")
  if (!exists("all_standardized") || length(all_standardized) == 0)
    stop("`all_standardized` not found. Run the Zenodo covariate loader first.",
         call. = FALSE)
  if (!dir.exists(wash_dir))
    stop("`wash_dir` does not exist: ", wash_dir, call. = FALSE)
  
  # Constants 
  wash_prefix     <- "ETH_Wash_"
  wash_years_hist <- 2000:2017
  years_train     <- 2000:2014
  years_test      <- 2015:2017
  years_all       <- wash_years_hist
  n_bins          <- 30
  set.seed(20260829)
  
  #  Covariate map  for forecasing of WASH: short name -> key in all_standardized  
  covariate_defs <- list(
    ntl   = list(std_key = "ntl",                 is_static = FALSE),
    built = list(std_key = "built",               is_static = FALSE),
    smod  = list(std_key = "smod",                is_static = FALSE),
    educ  = list(std_key = "educ",                is_static = FALSE),
    elev  = list(std_key = "elevation",           is_static = TRUE),
    slope = list(std_key = "slope",               is_static = TRUE),
    chirps= list(std_key = "rainfall",            is_static = FALSE),
    tprec = list(std_key = "total_precipitation", is_static = FALSE),
    runoff= list(std_key = "runoff",              is_static = FALSE),
    sw1   = list(std_key = "soil_water_1",        is_static = FALSE),
    sw2   = list(std_key = "soil_water_2",        is_static = FALSE),
    sw3   = list(std_key = "soil_water_3",        is_static = FALSE),
    sw4   = list(std_key = "soil_water_4",        is_static = FALSE),
    spi   = list(std_key = "spi3",                is_static = FALSE)
  )
  
  missing_keys <- character(0)
  for (nm in names(covariate_defs))
    if (!covariate_defs[[nm]]$std_key %in% names(all_standardized))
      missing_keys <- c(missing_keys, covariate_defs[[nm]]$std_key)
  if (length(missing_keys))
    stop("Missing from `all_standardized`: ",
         paste(unique(missing_keys), collapse = ", "), call. = FALSE)

    #  HISTORICAL PANEL + VIF + CORRELATION SELECTION
  #  Load WASH target (accept any filename suffix) 
  find_year_file <- function(prefix, year, dir) {
    pat <- paste0("^ETH_", prefix, "_", year, "[^/]*\\.tif$")
    hits <- list.files(dir, pattern = pat, full.names = TRUE, ignore.case = TRUE)
    if (!length(hits)) return(NA_character_)
    sort(hits)[1]
  }
  wash_files <- vapply(wash_years_hist,
                       function(y) find_year_file("Wash", y, wash_dir),
                       character(1))
  missing_wash <- wash_years_hist[is.na(wash_files)]
  if (length(missing_wash))
    stop("Missing Wash rasters for years: ",
         paste(missing_wash, collapse = ", "),
         " in ", wash_dir, call. = FALSE)
  wash_stack   <- rast(wash_files)
  template     <- wash_stack[[1]]
  valid_cells  <- which(!is.na(values(template)))
  coords       <- xyFromCell(template, valid_cells)
  n_pix        <- length(valid_cells)
  wash_vals    <- values(wash_stack)[valid_cells, , drop = FALSE]
  
  #  Extract covariate values 2000-2017 
  get_cov_vals <- function(r, wanted) {
    yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
    idx <- match(wanted, yrs)
    if (any(is.na(idx)))
      stop("Covariate missing years: ", paste(wanted[is.na(idx)], collapse = ", "),
           call. = FALSE)
    values(r[[idx]])[seq_along(valid_cells), , drop = FALSE]
  }
  
  cov_vals      <- list()
  cov_is_static <- list()
  for (nm in names(covariate_defs)) {
    spec <- covariate_defs[[nm]]
    r    <- all_standardized[[spec$std_key]]
    if (spec$is_static) {
      cov_vals[[nm]]      <- values(r[[1]])[valid_cells]
      cov_is_static[[nm]] <- TRUE
    } else {
      cov_vals[[nm]]      <- get_cov_vals(r, wash_years_hist)
      cov_is_static[[nm]] <- FALSE
    }
  }
  
  #  Assemble panel 
  panel_list <- vector("list", length(wash_years_hist))
  for (i in seq_along(wash_years_hist)) {
    d <- data.frame(pixel_id = seq_len(n_pix),
                    x = coords[, 1], y = coords[, 2],
                    year = wash_years_hist[i],
                    wash = wash_vals[, i])
    for (nm in names(cov_vals))
      d[[nm]] <- if (cov_is_static[[nm]]) cov_vals[[nm]] else cov_vals[[nm]][, i]
    panel_list[[i]] <- d
  }
  panel <- bind_rows(panel_list) |> filter(!is.na(wash))
  for (nm in names(cov_vals)) panel <- panel[!is.na(panel[[nm]]), ]
  
  panel <- panel |>
    group_by(pixel_id) |> arrange(year, .by_group = TRUE) |>
    mutate(wash_lag = dplyr::lag(wash)) |> ungroup() |>
    filter(!is.na(wash_lag))
  panel$year_id <- panel$year - min(wash_years_hist) + 1L
  panel$time    <- panel$year - min(wash_years_hist)
  
  cat("Panel rows:", nrow(panel), "\n")
  
  # VIF selection (on training years only) 
  cat("\n--- VIF selection ---\n")
  all_cov_names <- names(covariate_defs)
  vif_data <- panel[panel$year %in% years_train, all_cov_names, drop = FALSE] |> na.omit()
  if (nrow(vif_data) > 10000) {
    set.seed(20260829)
    vif_data <- vif_data[sample.int(nrow(vif_data), 10000), , drop = FALSE]
  }
  
  remaining <- all_cov_names
  repeat {
    if (length(remaining) <= 2) break
    df_v <- vif_data[, remaining, drop = FALSE]; df_v$.dummy <- 1:nrow(df_v)
    v <- car::vif(lm(.dummy ~ ., data = df_v)); df_v$.dummy <- NULL
    if (max(v) <= 10) { vif_vals <- v; break }
    cat(sprintf("  Drop %-8s (VIF = %.2f)\n",
                names(v)[which.max(v)], max(v)))
    remaining <- setdiff(remaining, names(v)[which.max(v)])
  }
  if (!exists("vif_vals")) vif_vals <- v
  cat("  Surviving after VIF:", paste(remaining, collapse = ", "), "\n")
  
  #  Correlation pruning (|r| > 0.8) 
  cat("\n--- Correlation selection ---\n")
  cor_matrix <- cor(vif_data[, remaining, drop = FALSE],
                    use = "pairwise.complete.obs")
  high_pairs <- which(abs(cor_matrix) > 0.8 & abs(cor_matrix) < 1, arr.ind = TRUE)
  dropped_for_corr <- character(0)
  if (nrow(high_pairs) > 0) {
    high_pairs <- high_pairs[order(-abs(cor_matrix[high_pairs])), , drop = FALSE]
    for (i in seq_len(nrow(high_pairs))) {
      r1 <- rownames(cor_matrix)[high_pairs[i, 1]]
      r2 <- colnames(cor_matrix)[high_pairs[i, 2]]
      if (r1 == r2 || !r1 %in% remaining || !r2 %in% remaining) next
      v1 <- vif_vals[r1] %||% 1; v2 <- vif_vals[r2] %||% 1
      drop <- if (v1 >= v2) r1 else r2
      cat(sprintf("  Drop %-8s (r = %.2f with %s)\n", drop,
                  cor_matrix[r1, r2], setdiff(c(r1, r2), drop)))
      dropped_for_corr <- c(dropped_for_corr, drop)
      remaining <- setdiff(remaining, drop)
    }
  } else cat("  None above 0.8\n")
  
  selected_covs <- remaining
  cat(sprintf("\n[SELECTION] Final (%d): %s\n",
              length(selected_covs), paste(selected_covs, collapse = ", ")))
  
  vif_out <- list(vif_values = vif_vals, cor_matrix = cor_matrix,
                  dropped_for_corr = dropped_for_corr,
                  selected_covs = selected_covs)

  # TRAIN/TEST SPLIT, BINNING, MESH, CAR GRAPH, FORMULAS

  #  Split + bin 
  panel_train_inla <- panel[panel$year %in% years_train, ]
  panel_test_inla  <- panel[panel$year %in% years_test, ]
  
  for (v in selected_covs) {
    panel_train_inla[[paste0(v, "_bin")]] <-
      inla.group(panel_train_inla[[v]], n = n_bins, method = "quantile")
    bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
    panel_test_inla[[paste0(v, "_bin")]] <- vapply(
      panel_test_inla[[v]], function(x) bv[which.min(abs(bv - x))], numeric(1))
  }
  panel_train_inla$Intercept <- 1
  panel_test_inla$Intercept  <- 1
  panel_train_inla$response  <- panel_train_inla$wash
  panel_test_inla$response   <- panel_test_inla$wash
  cat("Train rows:", nrow(panel_train_inla),
      "| Test rows:", nrow(panel_test_inla), "\n")
  
  #  SPDE mesh 
  set.seed(123)
  coords_mesh <- as.matrix(unique(panel[, c("x", "y")]))
  if (nrow(coords_mesh) > 3000L)
    coords_mesh <- coords_mesh[sample.int(nrow(coords_mesh), 3000L), ]
  mesh <- fm_mesh_2d_inla(loc = coords_mesh,
                          max.edge = c(120000, 300000),
                          cutoff = 30000,
                          offset = c(200000, 400000))
  spde <- inla.spde2.pcmatern(mesh, alpha = 2,
                              prior.range = c(100000, 0.5),
                              prior.sigma = c(1, 0.01), constr = TRUE)
  spde_index <- inla.spde.make.index("spatial", n.spde = spde$n.spde)
  cat("Mesh nodes:", mesh$n, "\n")
  
  # CAR graph 
  set.seed(123)
  coords_car <- as.matrix(unique(panel[, c("x", "y")]))
  if (nrow(coords_car) > 3000L)
    coords_car <- coords_car[sample.int(nrow(coords_car), 3000L), ]
  nb <- spdep::dnearneigh(coords_car, d1 = 0, d2 = 50000)
  adj_matrix <- spdep::nb2mat(nb, style = "B", zero.policy = TRUE)
  graph <- Matrix::Matrix(adj_matrix, sparse = TRUE)
  
  car_coords_df <- as.data.frame(coords_car)
  colnames(car_coords_df) <- c("x", "y")
  car_coords_df$graph_index <- seq_len(nrow(car_coords_df))
  pixel_coords <- panel[, c("pixel_id", "x", "y")] |> distinct()
  pixel_to_car <- left_join(pixel_coords, car_coords_df, by = c("x", "y")) |>
    filter(!is.na(graph_index))
  cat("CAR graph nodes:", nrow(graph), "\n")
  
  #  Formulas 
  rw2_terms <- paste(
    paste0("f(", selected_covs, "_bin, model='rw2', scale.model=TRUE, constr=TRUE)"),
    collapse = " + ")
  n_year <- length(wash_years_hist)
  
  panel_train_inla <- left_join(panel_train_inla, pixel_to_car, by = "pixel_id")
  panel_test_inla  <- left_join(panel_test_inla,  pixel_to_car, by = "pixel_id")
  
  formula_M1 <- as.formula(paste(
    "response ~ -1 + Intercept + wash_lag +", rw2_terms,
    "+ f(spatial, model=spde)",
    "+ f(year_id, model='ar1', values = 1:", n_year, ")"))
  
  formula_M4 <- as.formula(paste(
    "response ~ -1 + Intercept + wash_lag +", rw2_terms,
    "+ f(graph_index, model='bym2', graph=graph, constr=TRUE, scale.model=TRUE)",
    "+ f(year_id, model='ar1', values = 1:", n_year, ")"))
  
  formula_M5 <- as.formula(paste(
    "response ~ -1 + Intercept + wash_lag +", rw2_terms,
    "+ f(year_id, model='ar1', values = 1:", n_year, ")"))
  
  formula_M5_simple <- as.formula(paste(
    "response ~ -1 + Intercept + wash_lag + time +",
    paste(selected_covs, collapse = " + ")))
  
  model_formulas <- list(M1 = formula_M1, M4 = formula_M4, M5 = formula_M5)

  #  FIT ALL 7 MODELS (M1, M4, M5, M3, M6, M7, M2)
  inla.setOption(num.threads = "1:1")
  inla.setOption(smtp       = "taucs")
  
  subsample_panel <- function(df, max_rows, seed = 20260829) {
    if (nrow(df) <= max_rows) return(df)
    set.seed(seed)
    df[sample.int(nrow(df), max_rows), ]
  }
  
  #  INLA helper 
  fit_inla_test <- function(formula, name, spatial_type = "none",
                            data_train, data_test,
                            max_train_rows = 40000,
                            max_test_rows  = 8000) {
    fit <- NULL; pred <- NULL
    
    train_small <- subsample_panel(data_train, max_train_rows)
    test_small  <- subsample_panel(data_test,  max_test_rows)
    
    if (spatial_type == "spde") {
      loc_tr <- as.matrix(train_small[, c("x","y")])
      loc_te <- as.matrix(test_small[,  c("x","y")])
      A_tr <- inla.spde.make.A(mesh, loc = loc_tr)
      A_te <- inla.spde.make.A(mesh, loc = loc_te)
      ec   <- c("Intercept", "wash_lag",
                paste0(selected_covs, "_bin"), "year_id")
      s_tr <- inla.stack(data = list(response = train_small$response),
                         A = list(1, A_tr),
                         effects = list(train_small[, ec],
                                        spatial = spde_index$spatial),
                         tag = "train")
      s_te <- inla.stack(data = list(response = rep(NA_real_, nrow(test_small))),
                         A = list(1, A_te),
                         effects = list(test_small[, ec],
                                        spatial = spde_index$spatial),
                         tag = "test")
      full <- inla.stack(s_tr, s_te)
      fit <- tryCatch(inla(formula, data = inla.stack.data(full),
                           family = "gaussian",
                           control.predictor = list(A = inla.stack.A(full), compute = TRUE),
                           control.compute = list(dic = TRUE, waic = TRUE),
                           control.inla = list(strategy = "simplified.laplace",
                                               int.strategy = "eb"),
                           verbose = FALSE),
                      error = function(e) NULL)
      if (!is.null(fit))
        pred <- fit$summary.fitted.values[inla.stack.index(full, "test")$data, ]
    } else {
      combined <- bind_rows(train_small,
                            test_small |> mutate(response = NA_real_))
      fit <- tryCatch(inla(formula, data = combined, family = "gaussian",
                           control.predictor = list(compute = TRUE),
                           control.compute = list(dic = TRUE, waic = TRUE),
                           control.inla = list(strategy = "simplified.laplace",
                                               int.strategy = "eb"),
                           verbose = FALSE),
                      error = function(e) NULL)
      if (!is.null(fit))
        pred <- fit$summary.fitted.values[(nrow(train_small)+1):nrow(combined), ]
    }
    
    if (is.null(fit) || is.null(pred)) {
      warning("INLA fit failed for model: ", name)
      return(list(name = name, fit_summary_fixed = NULL,
                  dic = NA_real_, waic = NA_real_,
                  test_truth = test_small$response,
                  test_pred_mean = rep(NA_real_, nrow(test_small)),
                  test_pred_sd = NA_real_,
                  test_pred_low = NA_real_, test_pred_high = NA_real_,
                  converged = FALSE))
    }
    list(name = name, fit_summary_fixed = fit$summary.fixed,
         dic = fit$dic$dic, waic = fit$waic$waic,
         test_truth = test_small$response,
         test_pred_mean = pred$mean, test_pred_sd = pred$sd,
         test_pred_low = pred$`0.025quant`,
         test_pred_high = pred$`0.975quant`,
         converged = TRUE)
  }
  
  #  M1, M4, M5 
  results <- list()
  results$M1 <- fit_inla_test(formula_M1, "M1", "spde",
                              panel_train_inla, panel_test_inla)
  results$M4 <- fit_inla_test(formula_M4, "M4", "car",
                              panel_train_inla, panel_test_inla)
  results$M5 <- fit_inla_test(formula_M5_simple, "M5", "none",
                              panel_train_inla, panel_test_inla)
  
  # ML feature columns 
  if (!("x" %in% colnames(panel_train_inla)))
    panel_train_inla$x <- coords[panel_train_inla$pixel_id, 1]
  if (!("y" %in% colnames(panel_train_inla)))
    panel_train_inla$y <- coords[panel_train_inla$pixel_id, 2]
  if (!("x" %in% colnames(panel_test_inla)))
    panel_test_inla$x <- coords[panel_test_inla$pixel_id, 1]
  if (!("y" %in% colnames(panel_test_inla)))
    panel_test_inla$y <- coords[panel_test_inla$pixel_id, 2]
  
  ml_feature_cols <- c(selected_covs, "x", "y", "wash_lag", "time")
  
  #   M3 LightGBM 
  tr_fit <- panel_train_inla[panel_train_inla$year <= 2013, ]
  tr_val <- panel_train_inla[panel_train_inla$year == 2014, ]
  lgb_fit <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data   = lgb.Dataset(as.matrix(tr_fit[, ml_feature_cols]), label = tr_fit$response),
    valids = list(val = lgb.Dataset(as.matrix(tr_val[, ml_feature_cols]),
                                    label = tr_val$response)),
    nrounds = 2000, early_stopping_rounds = 50, verbose = -1)
  results$M3 <- list(
    name = "M3", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = predict(lgb_fit, as.matrix(panel_test_inla[, ml_feature_cols])),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    best_iter = lgb_fit$best_iter)
  
  #   M6 Random Forest 
  rf_fit <- ranger::ranger(response ~ .,
                           data = panel_train_inla[, c(ml_feature_cols, "response")],
                           num.trees = 500, mtry = floor(sqrt(length(ml_feature_cols))),
                           min.node.size = 5, seed = 123)
  results$M6 <- list(
    name = "M6", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = predict(rf_fit,
                             data = panel_test_inla[, ml_feature_cols])$predictions,
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_)
  
  #  M7 Elastic Net 
  x_train <- as.matrix(panel_train_inla[, ml_feature_cols])
  y_train <- panel_train_inla$response
  x_test  <- as.matrix(panel_test_inla[, ml_feature_cols])
  enet_fit  <- cv.glmnet(x_train, y_train, alpha = 0.5, nfolds = 5)
  results$M7 <- list(
    name = "M7", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = as.numeric(predict(enet_fit, newx = x_test, s = "lambda.min")),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    lambda_min = enet_fit$lambda.min)
  
  #  M2 Stacking (M1 + M3 + M7) 
  val_fit_years <- 2000:2013
  val_year      <- 2014
  panel_valfit  <- panel_train_inla[panel_train_inla$year %in% val_fit_years, ]
  panel_val     <- panel_train_inla[panel_train_inla$year == val_year, ]
  
  val_fit_small <- subsample_panel(panel_valfit, 20000)
  val_small     <- subsample_panel(panel_val,     5000)
  
  A_valfit <- inla.spde.make.A(mesh, loc = as.matrix(val_fit_small[, c("x","y")]))
  A_val    <- inla.spde.make.A(mesh, loc = as.matrix(val_small[,  c("x","y")]))
  ec       <- c("Intercept", "wash_lag",
                paste0(selected_covs, "_bin"), "year_id")
  s_vf <- inla.stack(data = list(response = val_fit_small$response),
                     A = list(1, A_valfit),
                     effects = list(val_fit_small[, ec],
                                    spatial = spde_index$spatial),
                     tag = "fit")
  s_v  <- inla.stack(data = list(response = rep(NA_real_, nrow(val_small))),
                     A = list(1, A_val),
                     effects = list(val_small[, ec],
                                    spatial = spde_index$spatial),
                     tag = "val")
  full_v <- inla.stack(s_vf, s_v)
  fit_v  <- inla(formula_M1, data = inla.stack.data(full_v), family = "gaussian",
                 control.predictor = list(A = inla.stack.A(full_v), compute = TRUE),
                 control.inla = list(strategy = "simplified.laplace",
                                     int.strategy = "eb"),
                 verbose = FALSE)
  val_M1 <- fit_v$summary.fitted.values[inla.stack.index(full_v, "val")$data, "mean"]
  
  lgb_val <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data = lgb.Dataset(as.matrix(val_fit_small[, ml_feature_cols]),
                       label = val_fit_small$response),
    nrounds = results$M3$best_iter, verbose = -1)
  val_M3 <- predict(lgb_val, as.matrix(val_small[, ml_feature_cols]))
  
  enet_val <- cv.glmnet(as.matrix(val_fit_small[, ml_feature_cols]),
                        val_fit_small$response, alpha = 0.5, nfolds = 5)
  val_M7 <- as.numeric(predict(enet_val,
                               newx = as.matrix(val_small[, ml_feature_cols]),
                               s = "lambda.min"))
  
  P <- cbind(M1 = val_M1, M3 = val_M3, M7 = val_M7)
  y <- val_small$response
  qp <- solve.QP(crossprod(P) + diag(1e-8, ncol(P)),
                 crossprod(P, y),
                 cbind(rep(1, ncol(P)), diag(ncol(P))),
                 c(1, rep(0, ncol(P))), meq = 1)
  stack_weights <- setNames(qp$solution, colnames(P))
  cat("Stacking weights (M1, M3, M7):",
      paste(round(stack_weights, 3), collapse = ", "), "\n")
  
  results$M2 <- list(
    name = "M2", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = stack_weights["M1"] * results$M1$test_pred_mean +
      stack_weights["M3"] * results$M3$test_pred_mean +
      stack_weights["M7"] * results$M7$test_pred_mean,
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    stack_weights = stack_weights)

  #  COMPARISON TABLE + BEST MODEL
  score_model <- function(r) {
    err <- r$test_pred_mean - r$test_truth
    data.frame(model = r$name,
               test_RMSE = sqrt(mean(err^2, na.rm = TRUE)),
               test_MAE  = mean(abs(err),   na.rm = TRUE),
               coverage_95 = if (all(is.na(r$test_pred_low))) NA_real_ else
                 mean(r$test_truth >= r$test_pred_low &
                        r$test_truth <= r$test_pred_high, na.rm = TRUE),
               DIC  = r$dic, WAIC = r$waic,
               stringsAsFactors = FALSE)
  }
  comparison_table <- bind_rows(lapply(
    results[c("M1","M2","M3","M4","M5","M6","M7")], score_model)) |>
    arrange(test_RMSE)
  print(comparison_table)
  
  best_model_name <- comparison_table$model[1]
  cat("\n[BEST MODEL]", best_model_name, "\n")
  
  best_info <- list(
    best_model_name  = best_model_name,
    best_formula     = if (best_model_name %in% names(model_formulas))
      model_formulas[[best_model_name]] else NULL,
    selected_covs    = selected_covs,
    stack_weights    = if (best_model_name == "M2") results$M2$stack_weights else NULL,
    comparison_table = comparison_table)

    #  FINAL STATE
  cat("\n=== WASH STAGE 1 COMPLETE ===\n")
  cat("Objects in memory for the FORECAST stage:\n")
  cat("  panel                :", nrow(panel),            "rows\n")
  cat("  panel_train_inla     :", nrow(panel_train_inla), "rows\n")
  cat("  panel_test_inla      :", nrow(panel_test_inla),  "rows\n")
  cat("  results (M1..M7)     :", length(results),        "models\n")
  cat("  comparison_table     :", nrow(comparison_table), "rows\n")
  cat("  best_model_name      :", best_model_name,        "\n")
  cat("  selected_covs        :", paste(selected_covs, collapse = ", "), "\n")
  cat("  stack_weights        :",
      if (!is.null(stack_weights))
        paste(round(stack_weights, 3), collapse = ", ") else "n/a", "\n")
  cat("  mesh / spde / spde_index / graph / pixel_to_car : available\n")
  cat("  formula_M1, M4, M5_simple                       : available\n")
  cat("  lgb_fit, rf_fit, enet_fit                       : available\n")
  cat("  template, coords, valid_cells, n_pix            : available\n")
  cat("  covariate_defs, all_standardized                : available for forecast\n")
  cat("  ml_feature_cols                                 : available\n")

  #  FORECAST SETUP (reads from Stage 1 in memory)
  suppressPackageStartupMessages({
    library(terra); library(lightgbm); library(tidyverse)
    library(jsonlite); library(openxlsx)
  })
  
  required <- c("selected_covs", "panel", "valid_cells", "coords",
                "template", "best_model_name", "results",
                "covariate_defs", "all_standardized",
                "ml_feature_cols", "wash_prefix", "wash_years_hist")
  missing <- required[!vapply(required, exists, logical(1))]
  if (length(missing))
    stop("Missing from R session: ", paste(missing, collapse = ", "),
         "\nRun Chunks 1-6 (WASH Stage 1) first.", call. = FALSE)
  forecast_years <- 2018:2030
  n_pix          <- length(valid_cells)
  message("[setup] best_model_name: ", best_model_name)
  message("[setup] selected_covs : ", paste(selected_covs, collapse = ", "))

  #   BEST MODEL, TEMPLATE, INITIAL LAG
  #   Winning model 
  if (best_model_name == "M3") {
    if (!exists("lgb_fit"))
      stop("`lgb_fit` (M3 LightGBM) not found.", call. = FALSE)
    cat("Using M3 (LightGBM) as the winning model.\n")
  }
  
  #  Blank template 
  blank_rast <- rast(nrows = nrow(template), ncols = ncol(template),
                     ext = ext(template), crs = crs(template))
  
  #   Initial lag from 2017 (already in `panel`) 
  lag_2017 <- panel[panel$year == 2017, c("pixel_id", "wash")]
  lag_vals <- rep(NA_real_, n_pix)
  lag_vals[lag_2017$pixel_id] <- lag_2017$wash
  if (anyNA(lag_vals))
    lag_vals[is.na(lag_vals)] <- median(lag_vals, na.rm = TRUE)
  
  #  Coordinates of valid cells  
  valid_coords <- xyFromCell(blank_rast, valid_cells)
  x_valid <- valid_coords[, 1]
  y_valid <- valid_coords[, 2]
  
  cat("Valid pixels:", n_pix, "| Initial lag set from 2017.\n")
 
  #   COVARIATE HELPER + MEAN FORECAST LOOP (2018-2030)
    #  Covariate reader (from all_standardized, in memory) ------
  read_cov_year <- function(nm, yr) {
    spec   <- covariate_defs[[nm]]
    src_yr <- if (yr <= 2025) yr else 2025
    if (spec$is_static)
      return(values(all_standardized[[spec$std_key]][[1]])[valid_cells])
    r   <- all_standardized[[spec$std_key]]
    yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
    idx <- match(src_yr, yrs)
    if (is.na(idx)) idx <- which.min(abs(yrs - src_yr))
    values(r[[idx]])[valid_cells]
  }
  
  # Mean forecast loop 
  forecast_rasters_wash <- list()
  for (yr in forecast_years) {
    cat("\n--- Forecasting year:", yr, "---\n")
    cov_vals <- list()
    for (v in selected_covs) cov_vals[[v]] <- read_cov_year(v, yr)
    pred_df <- data.frame(x = x_valid, y = y_valid,
                          wash_lag = lag_vals,
                          time = yr - 2000,
                          stringsAsFactors = FALSE)
    for (v in selected_covs) pred_df[[v]] <- cov_vals[[v]]
    complete_idx <- complete.cases(pred_df[, ml_feature_cols])
    cat("  Complete cases:", sum(complete_idx), "of", n_pix, "\n")
    pred_vals <- rep(NA_real_, n_pix)
    if (any(complete_idx)) {
      X_pred <- as.matrix(pred_df[complete_idx, ml_feature_cols])
      pred_complete <- lgb_fit$predict(X_pred)
      pred_complete <- pmax(pred_complete, 0)
      pred_vals[complete_idx] <- pred_complete
    }
    r_mean <- blank_rast; values(r_mean) <- NA
    values(r_mean)[valid_cells] <- pred_vals
    names(r_mean) <- paste0("ETH_Wash_", yr, "_forecast")
    forecast_rasters_wash[[as.character(yr)]] <- r_mean
    
    lag_vals <- pred_vals
    cat("  Mean forecast range:",
        round(min(pred_vals, na.rm = TRUE), 4), "-",
        round(max(pred_vals, na.rm = TRUE), 4), "\n")
    
    rm(pred_df, cov_vals, r_mean, X_pred, pred_vals); gc()
  }
  
  cat("\nMean forecasts complete for", length(forecast_rasters_wash), "years.\n")

  #  LIGHTGBM QUANTILE MODELS + UNCERTAINTY FORECAST
  #  Train lower / upper quantile models on 2000-2014 
  train_years <- 2000:2014
  val_year    <- 2014
  
  train_df <- panel %>%
    filter(year %in% train_years) %>%
    select(pixel_id, year, all_of(ml_feature_cols), wash) %>%
    rename(response = wash) %>%
    na.omit()
  fit_df <- train_df[train_df$year != val_year, ]
  val_df <- train_df[train_df$year == val_year, ]
  X_fit <- as.matrix(fit_df[, ml_feature_cols]); y_fit <- fit_df$response
  X_val <- as.matrix(val_df[, ml_feature_cols]); y_val <- val_df$response
  # Lower (0.025)
  lgb_lower <- lgb.train(
    params = list(objective = "quantile", alpha = 0.025, metric = "quantile",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50,
                  seed = 123),
    data = lgb.Dataset(X_fit, label = y_fit),
    valids = list(val = lgb.Dataset(X_val, label = y_val)),
    nrounds = 2000, early_stopping_rounds = 50, verbose = -1)
  cat("Lower quantile model trained.\n")
  # Upper (0.975)
  lgb_upper <- lgb.train(
    params = list(objective = "quantile", alpha = 0.975, metric = "quantile",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50,
                  seed = 123),
    data = lgb.Dataset(X_fit, label = y_fit),
    valids = list(val = lgb.Dataset(X_val, label = y_val)),
    nrounds = 2000, early_stopping_rounds = 50, verbose = -1)
  cat("Upper quantile model trained.\n")
  #  Uncertainty forecast loop 
  uncertainty_rasters_wash <- list()
  # Restart lag from 2017 for this pass
  lag_vals_unc <- rep(NA_real_, n_pix)
  lag_vals_unc[lag_2017$pixel_id] <- lag_2017$wash
  if (anyNA(lag_vals_unc))
    lag_vals_unc[is.na(lag_vals_unc)] <- median(lag_vals_unc, na.rm = TRUE)
  
  for (yr in forecast_years) {
    cat("\n--- Uncertainty for", yr, "---\n")
    cov_vals <- list()
    for (v in selected_covs) cov_vals[[v]] <- read_cov_year(v, yr)
    pred_df <- data.frame(x = x_valid, y = y_valid,
                          wash_lag = lag_vals_unc,
                          time = yr - 2000,
                          stringsAsFactors = FALSE)
    for (v in selected_covs) pred_df[[v]] <- cov_vals[[v]]
    complete_idx <- complete.cases(pred_df[, ml_feature_cols])
    cat("  Complete cases:", sum(complete_idx), "of", n_pix, "\n")
    pred_mean  <- rep(NA_real_, n_pix)
    pred_lower <- rep(NA_real_, n_pix)
    pred_upper <- rep(NA_real_, n_pix)
    pred_sd    <- rep(NA_real_, n_pix)
    
    if (any(complete_idx)) {
      X_pred <- as.matrix(pred_df[complete_idx, ml_feature_cols])
      pred_mean[complete_idx]  <- lgb_fit$predict(X_pred)
      pred_lower[complete_idx] <- lgb_lower$predict(X_pred)
      pred_upper[complete_idx] <- lgb_upper$predict(X_pred)
      
      pred_mean[complete_idx]  <- pmax(pred_mean[complete_idx],  0)
      pred_lower[complete_idx] <- pmax(pred_lower[complete_idx], 0)
      pred_upper[complete_idx] <- pmax(pred_upper[complete_idx], 0)
      
      pred_sd[complete_idx] <-
        (pred_upper[complete_idx] - pred_lower[complete_idx]) /
        (2 * qnorm(0.975))
    }
    
    r_mean  <- blank_rast; values(r_mean)  <- NA; values(r_mean)[valid_cells]  <- pred_mean
    r_lower <- blank_rast; values(r_lower) <- NA; values(r_lower)[valid_cells] <- pred_lower
    r_upper <- blank_rast; values(r_upper) <- NA; values(r_upper)[valid_cells] <- pred_upper
    r_sd    <- blank_rast; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- pred_sd
    
    names(r_mean)  <- paste0("ETH_Wash_",       yr, "_forecast")
    names(r_lower) <- paste0("ETH_Wash_lower_", yr)
    names(r_upper) <- paste0("ETH_Wash_upper_", yr)
    names(r_sd)    <- paste0("ETH_Wash_sd_",    yr)
    
    uncertainty_rasters_wash[[as.character(yr)]] <- list(
      mean = r_mean, lower = r_lower, upper = r_upper, sd = r_sd)
    
    forecast_rasters_wash[[as.character(yr)]] <- r_mean
    
    lag_vals_unc <- pred_mean
    cat("  Mean range:", round(min(pred_mean, na.rm = TRUE), 4), "-",
        round(max(pred_mean, na.rm = TRUE), 4), "\n")
    rm(pred_df, cov_vals, r_mean, r_lower, r_upper, r_sd, X_pred); gc()
  }
  
  cat("\nForecasts with uncertainty complete.\n")

  #  WASH RASTER PROCESSING
  # Transform (if |skewness| > skew_threshold) + scale.
  # Inputs come from memory (forecast_rasters_wash / uncertainty_rasters_wash).
  # Output: wash_standardized[[year]] — standardised SpatRaster.
  # Nothing else. Nothing written to disk.
  
  suppressPackageStartupMessages({
    library(terra)
    library(moments)
  })
  
  # ---- Configuration 
  prefix         <- "WASH"
  scaling_method <- "standard"                  # or "minmax"
  scaling_suffix <- if (scaling_method == "standard") "standardized" else "minmax"
  skew_threshold <- 1.0
  years          <- 2000:2030
  
  # ---- Helper 
  scale_vector <- function(x, method, params) {
    if (method == "standard")    (x - params$mean) / params$sd
    else if (method == "minmax") (x - params$min) / (params$max - params$min)
    else stop("Unknown scaling method")
  }
  
  # ---- Main loop 
  wash_standardized <- list()
  for (yr in years) {
#  Get the raster for this year 
    r <- NULL
    if (exists("forecast_rasters_wash") &&
        !is.null(forecast_rasters_wash[[as.character(yr)]])) {
      r <- forecast_rasters_wash[[as.character(yr)]]
    } else if (exists("uncertainty_rasters_wash") &&
               !is.null(uncertainty_rasters_wash[[as.character(yr)]])) {
      r <- uncertainty_rasters_wash[[as.character(yr)]]$mean
    }
    if (is.null(r)) { warning("No raster for ", yr, " — skipping."); next }
    
    vals  <- values(r, mat = FALSE)
    valid <- !is.na(vals)
    if (sum(valid) == 0) { warning("No valid pixels in ", yr, " — skipping."); next }
    orig_vals <- vals[valid]
    #  Skewness + optional log1p 
    skew_val          <- skewness(orig_vals, na.rm = TRUE)
    transform_applied <- "none"
    if (abs(skew_val) > skew_threshold) {
      vals_trans        <- log1p(vals)
      transform_applied <- "log1p"
    } else {
      vals_trans <- vals
    }
    trans_vals <- vals_trans[valid]
    
    # Fit scaler and apply 
    if (scaling_method == "standard") {
      scale_params <- list(mean = mean(trans_vals, na.rm = TRUE),
                           sd   = sd(trans_vals,   na.rm = TRUE))
    } else {
      scale_params <- list(min = min(trans_vals, na.rm = TRUE),
                           max = max(trans_vals, na.rm = TRUE))
    }
    vals_scaled        <- vals_trans
    vals_scaled[valid] <- scale_vector(vals_trans[valid], scaling_method, scale_params)
    
    #  Store the standardised raster 
    r_out <- r
    values(r_out) <- vals_scaled
    names(r_out)  <- paste0("ETH_Wash_", yr,
                            if (transform_applied != "none") "_log1p" else "",
                            "_", scaling_suffix)
    wash_standardized[[as.character(yr)]] <- r_out
    
    rm(r, r_out, vals, vals_trans, vals_scaled, trans_vals, orig_vals); gc()
  }
  
  cat("\nCHUNK 12 complete. wash_standardized contains",
      length(wash_standardized), "layers.\n")

  
  ##----  3.  Water ----

  #  WATER SETUP
  water_dir <- file.path(cfg$gbd_root, "water")
  if (!exists("all_standardized") || length(all_standardized) == 0)
    stop("`all_standardized` not found.", call. = FALSE)
  if (!dir.exists(water_dir))
    stop("`water_dir` does not exist: ", water_dir, call. = FALSE)
  
  water_prefix     <- "ETH_water_"
  water_years_hist <- 2000:2017
  years_train      <- 2000:2014
  years_test       <- 2015:2017
  years_all        <- water_years_hist
  n_bins           <- 30
  set.seed(20260829)
  
  covariate_defs <- list(
    ntl   = list(std_key = "ntl",                     is_static = FALSE),
    built = list(std_key = "built",                   is_static = FALSE),
    smod  = list(std_key = "smod",                    is_static = FALSE),
    educ  = list(std_key = "educ",                    is_static = FALSE),
    wash  = list(std_key = "wash",                    is_static = FALSE),
    elev  = list(std_key = "elevation",               is_static = TRUE),
    slope = list(std_key = "slope",                   is_static = TRUE),
    chirps= list(std_key = "rainfall",                is_static = FALSE),
    tprec = list(std_key = "total_precipitation",     is_static = FALSE),
    runoff= list(std_key = "runoff",                  is_static = FALSE),
    sw1   = list(std_key = "soil_water_1",            is_static = FALSE),
    sw2   = list(std_key = "soil_water_2",            is_static = FALSE),
    sw3   = list(std_key = "soil_water_3",            is_static = FALSE),
    sw4   = list(std_key = "soil_water_4",            is_static = FALSE),
    spi   = list(std_key = "spi3",                    is_static = FALSE),
    evap  = list(std_key = "total_evaporation",       is_static = FALSE),
    pevap = list(std_key = "potential_evaporation",   is_static = FALSE),
    t2m   = list(std_key = "temperature_2m",          is_static = FALSE),
    ndvi  = list(std_key = "ndvi",                    is_static = FALSE),
    tcwv  = list(std_key = "total_column_water_vapour", is_static = FALSE)
  )
  
  missing_keys <- character(0)
  for (nm in names(covariate_defs))
    if (!covariate_defs[[nm]]$std_key %in% names(all_standardized))
      missing_keys <- c(missing_keys, covariate_defs[[nm]]$std_key)
  if (length(missing_keys))
    stop("Missing from `all_standardized`: ",
         paste(unique(missing_keys), collapse = ", "), call. = FALSE)
  find_year_file <- function(prefix, year, dir) {
    pat <- paste0("^ETH_", prefix, "_", year, "[^/]*\\.tif$")
    hits <- list.files(dir, pattern = pat, full.names = TRUE, ignore.case = TRUE)
    if (!length(hits)) return(NA_character_)
    sort(hits)[1]
  }
  
  water_files <- vapply(water_years_hist,
                        function(y) find_year_file("water", y, water_dir),
                        character(1))
  missing_water <- water_years_hist[is.na(water_files)]
  if (length(missing_water))
    stop("Missing Water rasters for years: ",
         paste(missing_water, collapse = ", "),
         " in ", water_dir, call. = FALSE)
  
  water_stack <- rast(water_files)
  template    <- water_stack[[1]]
  valid_cells <- which(!is.na(values(template)))
  coords      <- xyFromCell(template, valid_cells)
  n_pix       <- length(valid_cells)
  water_vals  <- values(water_stack)[valid_cells, , drop = FALSE]
  
  get_cov_vals <- function(r, wanted) {
    yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
    idx <- match(wanted, yrs)
    if (any(is.na(idx)))
      stop("Missing years: ",
           paste(wanted[is.na(idx)], collapse = ", "), call. = FALSE)
    values(r[[idx]])[seq_along(valid_cells), , drop = FALSE]
  }
  
  cov_vals <- list(); cov_is_static <- list()
  for (nm in names(covariate_defs)) {
    spec <- covariate_defs[[nm]]
    r    <- all_standardized[[spec$std_key]]
    if (spec$is_static) {
      cov_vals[[nm]]      <- values(r[[1]])[valid_cells]
      cov_is_static[[nm]] <- TRUE
    } else {
      cov_vals[[nm]]      <- get_cov_vals(r, water_years_hist)
      cov_is_static[[nm]] <- FALSE
    }
  }

  #  HISTORICAL PANEL + VIF + CORRELATION SELECTION
  #  Load the water target 
  water_files <- file.path(water_dir, paste0(water_prefix, water_years_hist, ".tif"))
  if (!all(file.exists(water_files)))
    stop("Missing historical Water rasters in ", water_dir, call. = FALSE)
  
  water_stack <- rast(water_files)
  template    <- water_stack[[1]]
  valid_cells <- which(!is.na(values(template)))
  coords      <- xyFromCell(template, valid_cells)
  n_pix       <- length(valid_cells)
  water_vals  <- values(water_stack)[valid_cells, , drop = FALSE]
  
  # Covariate values 2000-2017 
  get_cov_vals <- function(r, wanted) {
    yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
    idx <- match(wanted, yrs)
    if (any(is.na(idx)))
      stop("Missing years: ", paste(wanted[is.na(idx)], collapse = ", "), call. = FALSE)
    values(r[[idx]])[valid_cells, , drop = FALSE]
  }
  
  cov_vals <- list(); cov_is_static <- list()
  for (nm in names(covariate_defs)) {
    spec <- covariate_defs[[nm]]
    r    <- all_standardized[[spec$std_key]]
    if (spec$is_static) {
      cov_vals[[nm]]      <- values(r[[1]])[valid_cells]
      cov_is_static[[nm]] <- TRUE
    } else {
      cov_vals[[nm]]      <- get_cov_vals(r, water_years_hist)
      cov_is_static[[nm]] <- FALSE
    }
  }
  
  #  Assemble panel 
  panel_list <- vector("list", length(water_years_hist))
  for (i in seq_along(water_years_hist)) {
    d <- data.frame(pixel_id = seq_len(n_pix),
                    x = coords[, 1], y = coords[, 2],
                    year = water_years_hist[i],
                    water = water_vals[, i])
    for (nm in names(cov_vals))
      d[[nm]] <- if (cov_is_static[[nm]]) cov_vals[[nm]] else cov_vals[[nm]][, i]
    panel_list[[i]] <- d
  }
  panel <- bind_rows(panel_list) |> filter(!is.na(water))
  for (nm in names(cov_vals)) panel <- panel[!is.na(panel[[nm]]), ]
  
  panel <- panel |>
    group_by(pixel_id) |> arrange(year, .by_group = TRUE) |>
    mutate(water_lag = dplyr::lag(water)) |> ungroup() |>
    filter(!is.na(water_lag))
  panel$year_id <- panel$year - min(water_years_hist) + 1L
  panel$time    <- panel$year - min(water_years_hist)
  
  cat("Panel rows:", nrow(panel), "\n")
  
  # VIF selection 
  cat("\n--- VIF selection ---\n")
  all_cov_names <- names(covariate_defs)
  vif_data <- panel[panel$year %in% years_train, all_cov_names, drop = FALSE] |> na.omit()
  if (nrow(vif_data) > 10000) {
    set.seed(20260829)
    vif_data <- vif_data[sample.int(nrow(vif_data), 10000), , drop = FALSE]
  }
  
  remaining <- all_cov_names
  repeat {
    if (length(remaining) <= 2) break
    df_v <- vif_data[, remaining, drop = FALSE]; df_v$.dummy <- 1:nrow(df_v)
    v <- car::vif(lm(.dummy ~ ., data = df_v)); df_v$.dummy <- NULL
    if (max(v) <= 10) { vif_vals <- v; break }
    cat(sprintf("  Drop %-8s (VIF = %.2f)\n", names(v)[which.max(v)], max(v)))
    remaining <- setdiff(remaining, names(v)[which.max(v)])
  }
  if (!exists("vif_vals")) vif_vals <- v
  cat("  Surviving after VIF:", paste(remaining, collapse = ", "), "\n")
  
  # Correlation pruning 
  cat("\n--- Correlation selection ---\n")
  cor_matrix <- cor(vif_data[, remaining, drop = FALSE],
                    use = "pairwise.complete.obs")
  high_pairs <- which(abs(cor_matrix) > 0.8 & abs(cor_matrix) < 1, arr.ind = TRUE)
  dropped_for_corr <- character(0)
  if (nrow(high_pairs) > 0) {
    high_pairs <- high_pairs[order(-abs(cor_matrix[high_pairs])), , drop = FALSE]
    for (i in seq_len(nrow(high_pairs))) {
      r1 <- rownames(cor_matrix)[high_pairs[i, 1]]
      r2 <- colnames(cor_matrix)[high_pairs[i, 2]]
      if (r1 == r2 || !r1 %in% remaining || !r2 %in% remaining) next
      v1 <- vif_vals[r1] %||% 1; v2 <- vif_vals[r2] %||% 1
      drop <- if (v1 >= v2) r1 else r2
      cat(sprintf("  Drop %-8s (r = %.2f with %s)\n", drop,
                  cor_matrix[r1, r2], setdiff(c(r1, r2), drop)))
      dropped_for_corr <- c(dropped_for_corr, drop)
      remaining <- setdiff(remaining, drop)
    }
  } else cat("  None above 0.8\n")
  
  selected_covs <- remaining
  cat(sprintf("\n[SELECTION] Final (%d): %s\n",
              length(selected_covs), paste(selected_covs, collapse = ", ")))
  
  vif_out <- list(vif_values = vif_vals, cor_matrix = cor_matrix,
                  dropped_for_corr = dropped_for_corr,
                  selected_covs = selected_covs)

  #  SPLIT, BINNING, MESH, CAR GRAPH, FORMULAS
  panel_train_inla <- panel[panel$year %in% years_train, ]
  panel_test_inla  <- panel[panel$year %in% years_test, ]
  
  for (v in selected_covs) {
    panel_train_inla[[paste0(v, "_bin")]] <-
      inla.group(panel_train_inla[[v]], n = n_bins, method = "quantile")
    bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
    panel_test_inla[[paste0(v, "_bin")]] <- vapply(
      panel_test_inla[[v]], function(x) bv[which.min(abs(bv - x))], numeric(1))
  }
  panel_train_inla$Intercept <- 1
  panel_test_inla$Intercept  <- 1
  panel_train_inla$response  <- panel_train_inla$water
  panel_test_inla$response   <- panel_test_inla$water
  cat("Train rows:", nrow(panel_train_inla),
      "| Test rows:", nrow(panel_test_inla), "\n")
  
  #  SPDE mesh 
  set.seed(123)
  coords_mesh <- as.matrix(unique(panel[, c("x", "y")]))
  if (nrow(coords_mesh) > 3000L)
    coords_mesh <- coords_mesh[sample.int(nrow(coords_mesh), 3000L), ]
  mesh <- fm_mesh_2d_inla(loc = coords_mesh,
                          max.edge = c(120000, 300000),
                          cutoff = 30000, offset = c(200000, 400000))
  spde <- inla.spde2.pcmatern(mesh, alpha = 2,
                              prior.range = c(100000, 0.5),
                              prior.sigma = c(1, 0.01), constr = TRUE)
  spde_index <- inla.spde.make.index("spatial", n.spde = spde$n.spde)
  cat("Mesh nodes:", mesh$n, "\n")
  
  #  CAR graph 
  set.seed(123)
  coords_car <- as.matrix(unique(panel[, c("x", "y")]))
  if (nrow(coords_car) > 3000L)
    coords_car <- coords_car[sample.int(nrow(coords_car), 3000L), ]
  nb         <- spdep::dnearneigh(coords_car, d1 = 0, d2 = 50000)
  adj_matrix <- spdep::nb2mat(nb, style = "B", zero.policy = TRUE)
  graph      <- Matrix::Matrix(adj_matrix, sparse = TRUE)
  
  car_coords_df <- as.data.frame(coords_car)
  colnames(car_coords_df) <- c("x", "y")
  car_coords_df$graph_index <- seq_len(nrow(car_coords_df))
  pixel_coords <- panel[, c("pixel_id", "x", "y")] |> distinct()
  pixel_to_car <- left_join(pixel_coords, car_coords_df, by = c("x", "y")) |>
    filter(!is.na(graph_index))
  cat("CAR graph nodes:", nrow(graph), "\n")
  
  #  Formulas 
  rw2_terms <- paste(
    paste0("f(", selected_covs, "_bin, model='rw2', scale.model=TRUE, constr=TRUE)"),
    collapse = " + ")
  n_year <- length(water_years_hist)
  
  panel_train_inla <- left_join(panel_train_inla, pixel_to_car, by = "pixel_id")
  panel_test_inla  <- left_join(panel_test_inla,  pixel_to_car, by = "pixel_id")
  
  formula_M1 <- as.formula(paste(
    "response ~ -1 + Intercept + water_lag +", rw2_terms,
    "+ f(spatial, model=spde) + f(year_id, model='ar1', values = 1:", n_year, ")"))
  
  formula_M2 <- as.formula(paste(
    "response ~ -1 + Intercept + water_lag +", rw2_terms,
    "+ f(spatial, model=spde, group=year_id, control.group=list(model='ar1'))",
    "+ f(year_id, model='ar1', values = 1:", n_year, ")"))
  
  formula_M8 <- as.formula(paste(
    "response ~ -1 + Intercept + water_lag +", rw2_terms,
    "+ f(year_id, model='ar1', values = 1:", n_year, ")"))
  
  formula_M8_simple <- as.formula(paste(
    "response ~ -1 + Intercept + water_lag + time +",
    paste(selected_covs, collapse = " + ")))
  
  model_formulas <- list(M1 = formula_M1, M2 = formula_M2, M8 = formula_M8)

  #  FIT ALL 9 MODELS (M1, M2, M3, M4, M5, M6, M7, M7lin, M8)
  # INLA helper 
  fit_inla_test <- function(formula, name, spatial_type = "none",
                            data_train, data_test) {
    fit <- NULL; pred <- NULL
    if (spatial_type == "spde") {
      A_tr <- inla.spde.make.A(mesh, loc = coords[data_train$pixel_id, , drop = FALSE])
      A_te <- inla.spde.make.A(mesh, loc = coords[data_test$pixel_id,  , drop = FALSE])
      ec   <- c("Intercept", "water_lag",
                paste0(selected_covs, "_bin"), "year_id")
      s_tr <- inla.stack(data = list(response = data_train$response),
                         A = list(1, A_tr),
                         effects = list(data_train[, ec], spatial = spde_index$spatial),
                         tag = "train")
      s_te <- inla.stack(data = list(response = rep(NA_real_, nrow(data_test))),
                         A = list(1, A_te),
                         effects = list(data_test[, ec], spatial = spde_index$spatial),
                         tag = "test")
      full <- inla.stack(s_tr, s_te)
      fit <- tryCatch(inla(formula, data = inla.stack.data(full), family = "gaussian",
                           control.predictor = list(A = inla.stack.A(full), compute = TRUE),
                           control.compute = list(dic = TRUE, waic = TRUE),
                           control.inla = list(strategy = "gaussian",
                                               int.strategy = "eb"),
                           verbose = FALSE),
                      error = function(e) NULL)
      if (!is.null(fit))
        pred <- fit$summary.fitted.values[inla.stack.index(full, "test")$data, ]
    } else {
      combined <- bind_rows(data_train, data_test |> mutate(response = NA_real_))
      fit <- tryCatch(inla(formula, data = combined, family = "gaussian",
                           control.predictor = list(compute = TRUE),
                           control.compute = list(dic = TRUE, waic = TRUE),
                           control.inla = list(strategy = "gaussian",
                                               int.strategy = "eb"),
                           verbose = FALSE),
                      error = function(e) NULL)
      if (!is.null(fit))
        pred <- fit$summary.fitted.values[(nrow(data_train)+1):nrow(combined), ]
    }
    if (is.null(fit) || is.null(pred)) {
      warning("INLA fit failed for model: ", name)
      return(list(name = name, fit_summary_fixed = NULL,
                  dic = NA_real_, waic = NA_real_,
                  test_truth = data_test$response,
                  test_pred_mean = rep(NA_real_, nrow(data_test)),
                  test_pred_sd = NA_real_,
                  test_pred_low = NA_real_, test_pred_high = NA_real_,
                  converged = FALSE))
    }
    list(name = name, fit_summary_fixed = fit$summary.fixed,
         dic = fit$dic$dic, waic = fit$waic$waic,
         test_truth = data_test$response,
         test_pred_mean = pred$mean, test_pred_sd = pred$sd,
         test_pred_low = pred$`0.025quant`,
         test_pred_high = pred$`0.975quant`,
         converged = TRUE)
  }
  
  results <- list()
  results$M1 <- fit_inla_test(formula_M1, "M1", "spde",
                              panel_train_inla, panel_test_inla)
  results$M2 <- fit_inla_test(formula_M2, "M2", "spde",
                              panel_train_inla, panel_test_inla)
  results$M8 <- fit_inla_test(formula_M8_simple, "M8", "none",
                              panel_train_inla, panel_test_inla)
  
  #  ML feature columns  
  if (!("x" %in% colnames(panel_train_inla)))
    panel_train_inla$x <- coords[panel_train_inla$pixel_id, 1]
  if (!("y" %in% colnames(panel_train_inla)))
    panel_train_inla$y <- coords[panel_train_inla$pixel_id, 2]
  if (!("x" %in% colnames(panel_test_inla)))
    panel_test_inla$x <- coords[panel_test_inla$pixel_id, 1]
  if (!("y" %in% colnames(panel_test_inla)))
    panel_test_inla$y <- coords[panel_test_inla$pixel_id, 2]
  
  ml_feature_cols <- c(selected_covs, "x", "y", "water_lag", "time")
  
  #   M3 LightGBM  
  tr_fit <- panel_train_inla[panel_train_inla$year <= 2013, ]
  tr_val <- panel_train_inla[panel_train_inla$year == 2014, ]
  lgb_fit <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data   = lgb.Dataset(as.matrix(tr_fit[, ml_feature_cols]), label = tr_fit$response),
    valids = list(val = lgb.Dataset(as.matrix(tr_val[, ml_feature_cols]),
                                    label = tr_val$response)),
    nrounds = 2000, early_stopping_rounds = 50, verbose = -1)
  results$M3 <- list(
    name = "M3", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = predict(lgb_fit, as.matrix(panel_test_inla[, ml_feature_cols])),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    best_iter = lgb_fit$best_iter)
  
  #   M5 GAMM  
  set.seed(123)
  train_sample <- panel_train_inla |> group_by(year) |> sample_frac(0.1) |> ungroup()
  gam_formula <- as.formula(paste(
    "response ~ s(x,y,bs='tp',k=50) + s(time,bs='cr',k=10)",
    "+ ti(x,y,time,d=c(2,1),bs=c('tp','cr'),k=c(20,5)) +",
    paste(selected_covs, collapse = " + ")))
  gam_fit <- tryCatch(gam(gam_formula, data = train_sample, method = "REML"),
                      error = function(e) NULL)
  results$M5 <- list(
    name = "M5", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = if (!is.null(gam_fit))
      predict(gam_fit, newdata = panel_test_inla, type = "response")
    else rep(NA_real_, nrow(panel_test_inla)),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_)
  
  #   M6 ST-Kriging (placeholder)  
  results$M6 <- list(
    name = "M6", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = rep(NA_real_, nrow(panel_test_inla)),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_)
  
  #   M7 BART 
  set.seed(123)
  train_sample <- panel_train_inla |> sample_frac(0.1) |> ungroup()
  bart_features <- c(selected_covs, "x", "y", "water_lag", "time")
  bart_fit <- tryCatch(
    dbarts::bart(x.train = as.matrix(train_sample[, bart_features]),
                 y.train = train_sample$response,
                 x.test  = as.matrix(panel_test_inla[, bart_features]),
                 ntree = 50, ndpost = 100, nskip = 50, verbose = FALSE),
    error = function(e) NULL)
  results$M7 <- list(
    name = "M7", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = if (!is.null(bart_fit)) colMeans(bart_fit$yhat.test)
    else rep(NA_real_, nrow(panel_test_inla)),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_)
  
   #   M7lin Elastic Net 
  x_train <- as.matrix(panel_train_inla[, ml_feature_cols])
  y_train <- panel_train_inla$response
  x_test  <- as.matrix(panel_test_inla[, ml_feature_cols])
  enet_fit  <- cv.glmnet(x_train, y_train, alpha = 0.5, nfolds = 5)
  results$M7lin <- list(
    name = "M7lin", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = as.numeric(predict(enet_fit, newx = x_test, s = "lambda.min")),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    lambda_min = enet_fit$lambda.min)
  
  #   M4 Stacking (M1 + M3 + M7lin)  
  val_fit_years <- 2000:2013; val_year <- 2014
  panel_valfit <- panel_train_inla[panel_train_inla$year %in% val_fit_years, ]
  panel_val    <- panel_train_inla[panel_train_inla$year == val_year, ]
  
  # M1 on validation split
  A_valfit <- inla.spde.make.A(mesh, loc = as.matrix(panel_valfit[, c("x","y")]))
  A_val    <- inla.spde.make.A(mesh, loc = as.matrix(panel_val[, c("x","y")]))
  ec       <- c("Intercept", "water_lag", paste0(selected_covs, "_bin"), "year_id")
  s_vf <- inla.stack(data = list(response = panel_valfit$response),
                     A = list(1, A_valfit),
                     effects = list(panel_valfit[, ec], spatial = spde_index$spatial),
                     tag = "fit")
  s_v  <- inla.stack(data = list(response = rep(NA_real_, nrow(panel_val))),
                     A = list(1, A_val),
                     effects = list(panel_val[, ec], spatial = spde_index$spatial),
                     tag = "val")
  full_v <- inla.stack(s_vf, s_v)
  fit_v <- inla(formula_M1, data = inla.stack.data(full_v), family = "gaussian",
                control.predictor = list(A = inla.stack.A(full_v), compute = TRUE),
                control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                verbose = FALSE)
  val_M1 <- fit_v$summary.fitted.values[inla.stack.index(full_v, "val")$data, "mean"]
  
  # M3 on validation split
  lgb_val <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data = lgb.Dataset(as.matrix(panel_valfit[, ml_feature_cols]),
                       label = panel_valfit$response),
    nrounds = results$M3$best_iter, verbose = -1)
  val_M3 <- predict(lgb_val, as.matrix(panel_val[, ml_feature_cols]))
  
  # M7lin on validation split
  enet_val <- cv.glmnet(as.matrix(panel_valfit[, ml_feature_cols]),
                        panel_valfit$response, alpha = 0.5, nfolds = 5)
  val_M7lin <- as.numeric(predict(enet_val,
                                  newx = as.matrix(panel_val[, ml_feature_cols]),
                                  s = "lambda.min"))
  # QP weights
  P <- cbind(M1 = val_M1, M3 = val_M3, M7lin = val_M7lin)
  y <- panel_val$response
  qp <- solve.QP(crossprod(P) + diag(1e-8, ncol(P)), crossprod(P, y),
                 cbind(rep(1, ncol(P)), diag(ncol(P))),
                 c(1, rep(0, ncol(P))), meq = 1)
  stack_weights <- setNames(qp$solution, colnames(P))
  cat("Stacking weights (M1, M3, M7lin):",
      paste(round(stack_weights, 3), collapse = ", "), "\n")
  
  results$M4 <- list(
    name = "M4", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = stack_weights["M1"] * results$M1$test_pred_mean +
      stack_weights["M3"] * results$M3$test_pred_mean +
      stack_weights["M7lin"] * results$M7lin$test_pred_mean,
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    stack_weights = stack_weights)
 
  #  COMPARISON TABLE + BEST MODEL
  score_model <- function(r) {
    err <- r$test_pred_mean - r$test_truth
    data.frame(model = r$name,
               test_RMSE = sqrt(mean(err^2, na.rm = TRUE)),
               test_MAE  = mean(abs(err),   na.rm = TRUE),
               coverage_95 = if (all(is.na(r$test_pred_low))) NA_real_ else
                 mean(r$test_truth >= r$test_pred_low &
                        r$test_truth <= r$test_pred_high, na.rm = TRUE),
               DIC  = r$dic, WAIC = r$waic,
               stringsAsFactors = FALSE)
  }
  
  model_list <- c("M1","M2","M3","M4","M5","M6","M7","M7lin","M8")
  comparison_table <- bind_rows(lapply(results[model_list], score_model)) |>
    arrange(test_RMSE)
  print(comparison_table)
  
  best_model_name <- comparison_table$model[1]
  cat("\n[BEST MODEL]", best_model_name, "\n")
  
  best_info <- list(
    best_model_name  = best_model_name,
    best_formula     = if (best_model_name %in% names(model_formulas))
      model_formulas[[best_model_name]] else NULL,
    selected_covs    = selected_covs,
    stack_weights    = if (best_model_name == "M4") results$M4$stack_weights else NULL,
    comparison_table = comparison_table)

  #   WATER FORECAST 2018-2030 (dampened trend, capped 99.99)
  # Same approach as the original file: pixel-wise linear regression on
  # 2000-2017, dampened slope from 2018 to 2030, capped at 99.99.
  # Result is stored in forecast_rasters_water in memory.
  
  forecast_years_water <- 2018:2030
  vals_mat <- values(water_stack)[valid_cells, , drop = FALSE]
  years_centered <- water_years_hist - mean(water_years_hist)
  X <- cbind(1, years_centered)
  coef_mat  <- solve(t(X) %*% X) %*% t(X) %*% t(vals_mat)
  intercept <- coef_mat[1, ]; slope <- coef_mat[2, ]
  
  if (anyNA(intercept)) intercept[is.na(intercept)] <- median(intercept, na.rm = TRUE)
  if (anyNA(slope))     slope[is.na(slope)]         <- median(slope,     na.rm = TRUE)
  
  damp_start <- 2018; damp_end <- 2030; final_damp <- 0.5; upper_cap <- 99.99
  
  forecast_rasters_water <- list()
  for (yr in forecast_years_water) {
    yr_c <- yr - mean(water_years_hist)
    damp <- 1 - (1 - final_damp) * (yr - damp_start) / (damp_end - damp_start)
    pred_vals <- intercept + slope * damp * yr_c
    pred_vals <- pmax(pmin(pred_vals, upper_cap), 0)
    
    r <- water_stack[[1]]
    values(r) <- NA_real_
    values(r)[valid_cells] <- pred_vals
    names(r) <- paste0("ETH_water_", yr, "_forecast")
    forecast_rasters_water[[as.character(yr)]] <- r
  }
  cat("\nForecast rasters for", length(forecast_rasters_water),
      "years created.\n")

    #   WATER STANDARDISATION (transform if skewed + scale)
   
  # Same rule as the original:
  #   - per-raster skewness check with moments::skewness
  #   - log1p if |skewness| > 1.0
  #   - z-score (or min-max) using the raster's own mean/sd (or min/max)
  # Output: water_standardized[[year]] — SpatRaster in memory.
  
  scaling_method <- "standard"
  scaling_suffix <- if (scaling_method == "standard") "standardized" else "minmax"
  skew_threshold <- 1.0
  years          <- 2000:2030
  
  scale_vector <- function(x, method, params) {
    if (method == "standard")    (x - params$mean) / params$sd
    else if (method == "minmax") (x - params$min) / (params$max - params$min)
    else stop("Unknown scaling method")
  }
  water_standardized <- list()
  
  for (yr in years) {
    
    # Get the raster for this year  
    r <- NULL
    if (yr %in% water_years_hist) {
      r <- water_stack[[match(yr, water_years_hist)]]
    } else if (exists("forecast_rasters_water") &&
               !is.null(forecast_rasters_water[[as.character(yr)]])) {
      r <- forecast_rasters_water[[as.character(yr)]]
    }
    if (is.null(r)) { warning("No raster for ", yr, " — skipping."); next }
    
    vals  <- values(r, mat = FALSE)
    valid <- !is.na(vals)
    if (!any(valid)) { warning("No valid pixels in ", yr, " — skipping."); next }
    orig_vals <- vals[valid]
    
    #  Skewness + optional log1p  
    skew_val          <- skewness(orig_vals, na.rm = TRUE)
    transform_applied <- "none"
    if (abs(skew_val) > skew_threshold) {
      vals_trans        <- log1p(vals)
      transform_applied <- "log1p"
    } else {
      vals_trans <- vals
    }
    trans_vals <- vals_trans[valid]
    
    #   Fit scaler  
    if (scaling_method == "standard") {
      scale_params <- list(mean = mean(trans_vals, na.rm = TRUE),
                           sd   = sd(trans_vals,   na.rm = TRUE))
    } else {
      scale_params <- list(min = min(trans_vals, na.rm = TRUE),
                           max = max(trans_vals, na.rm = TRUE))
    }
    vals_scaled        <- vals_trans
    vals_scaled[valid] <- scale_vector(vals_trans[valid],
                                       scaling_method, scale_params)
    
    #   Store 
    r_out <- r
    values(r_out) <- vals_scaled
    names(r_out)  <- paste0("ETH_water_", yr,
                            if (transform_applied != "none") "_log1p" else "",
                            "_", scaling_suffix)
    water_standardized[[as.character(yr)]] <- r_out
    
    rm(r, r_out, vals, vals_trans, vals_scaled, trans_vals, orig_vals); gc()
  }
  
  cat("\nStandardised rasters for", length(water_standardized), "years.\n")
 
  #   SUMMARY (in memory)

  # Per-year summary of the standardised rasters
  water_summary <- bind_rows(lapply(names(water_standardized), function(yr) {
    r   <- water_standardized[[yr]]
    v   <- values(r)[valid_cells]
    v   <- v[is.finite(v)]
    if (!length(v)) return(NULL)
    data.frame(year = as.integer(yr),
               mean = mean(v), sd = sd(v),
               min = min(v), max = max(v),
               n_valid = length(v))
  }))
  
  cat("\nPer-year standardised summary:\n")
  print(water_summary, row.names = FALSE)
  
  # Metadata (in-memory list — no file written)
  water_metadata <- list(
    variable             = "Improved Water",
    description          = "Standardised water covariate for Ethiopia, 2000-2030",
    source               = "GBD 5km resolution",
    historical_years     = water_years_hist,
    forecast_years       = forecast_years_water,
    training_years       = years_train,
    test_years           = years_test,
    selected_covariates  = selected_covs,
    vif_values           = vif_vals,
    dropped_by_correlation = dropped_for_corr,
    best_model           = best_model_name,
    comparison_table     = comparison_table,
    stack_weights        = if (best_model_name == "M4") as.list(stack_weights) else NULL,
    standardisation      = list(method = scaling_method,
                                transform = ifelse(any(water_summary$year > 2017),
                                                   "per-year skewness",
                                                   "per-year skewness"),
                                skew_threshold = skew_threshold),
    summary              = water_summary)
 
  # CHUNK 9 — FINAL STATE
   cat("\n=== WATER PIPELINE COMPLETE ===\n")
  cat("Objects in memory:\n")
  cat("  panel                  :", nrow(panel),             "rows\n")
  cat("  panel_train_inla       :", nrow(panel_train_inla),  "rows\n")
  cat("  panel_test_inla        :", nrow(panel_test_inla),   "rows\n")
  cat("  results (M1..M8)       :", length(results),         "models\n")
  cat("  comparison_table       :", nrow(comparison_table),  "rows\n")
  cat("  best_model_name        :", best_model_name,         "\n")
  cat("  selected_covs          :", paste(selected_covs, collapse = ", "), "\n")
  cat("  stack_weights          :",
      if (!is.null(stack_weights)) paste(round(stack_weights, 3), collapse = ", ")
      else "n/a", "\n")
  cat("  mesh / spde / spde_index / graph / pixel_to_car : available\n")
  cat("  lgb_fit, gam_fit, bart_fit, enet_fit           : available\n")
  cat("  forecast_rasters_water :", length(forecast_rasters_water), "SpatRasters\n")
  cat("  water_standardized     :", length(water_standardized),  "SpatRasters\n")
  cat("  water_summary          :", nrow(water_summary),     "rows\n")
  cat("  water_metadata         : 1 named list\n")

  
  ##---  4.  HIV  ----

  # HIV SETUP
  # Fixes:
  #   1. Placeholder path (no personal filesystem path).
  #   2. find_year_file matches ETH_HIV_YYYY[_suffix].tif (any suffix).
  #   3. get_cov_vals uses seq_along(valid_cells) to avoid
  #      "subscript out of bounds" when covariate grids differ from target.
  hiv_dir <- file.path(cfg$gbd_root, "hiv")
  
  if (!exists("all_standardized") || length(all_standardized) == 0)
    stop("`all_standardized` not found.", call. = FALSE)
  if (!dir.exists(hiv_dir))
    stop("`hiv_dir` does not exist: ", hiv_dir, call. = FALSE)
  
  hiv_prefix     <- "ETH_HIV_"
  hiv_years_hist <- 2000:2018
  years_train    <- 2000:2014
  years_test     <- 2015:2018
  years_all      <- hiv_years_hist
  n_bins         <- 30
  set.seed(20260829)
  
  covariate_defs <- list(
    educ  = list(std_key = "educ",  is_static = FALSE),
    ntl   = list(std_key = "ntl",   is_static = FALSE),
    built = list(std_key = "built", is_static = FALSE),
    smod  = list(std_key = "smod",  is_static = FALSE)
  )
  
  missing_keys <- character(0)
  for (nm in names(covariate_defs))
    if (!covariate_defs[[nm]]$std_key %in% names(all_standardized))
      missing_keys <- c(missing_keys, covariate_defs[[nm]]$std_key)
  if (length(missing_keys))
    stop("Missing from `all_standardized`: ",
         paste(unique(missing_keys), collapse = ", "), call. = FALSE)
  
  #  Find target rasters (any filename suffix)  
  find_year_file <- function(prefix, year, dir) {
    pat <- paste0("^ETH_", prefix, "_", year, "[^/]*\\.tif$")
    hits <- list.files(dir, pattern = pat, full.names = TRUE, ignore.case = TRUE)
    if (!length(hits)) return(NA_character_)
    sort(hits)[1]
  }
  
  hiv_files <- vapply(hiv_years_hist,
                      function(y) find_year_file("HIV", y, hiv_dir),
                      character(1))
  missing_hiv <- hiv_years_hist[is.na(hiv_files)]
  if (length(missing_hiv))
    stop("Missing HIV rasters for years: ",
         paste(missing_hiv, collapse = ", "),
         " in ", hiv_dir, call. = FALSE)
  
  hiv_stack   <- rast(hiv_files)
  template    <- hiv_stack[[1]]
  valid_cells <- which(!is.na(values(template)))
  coords      <- xyFromCell(template, valid_cells)
  n_pix       <- length(valid_cells)
  hiv_vals    <- values(hiv_stack)[valid_cells, , drop = FALSE]
  
  #   Extract covariates at target cells  
  get_cov_vals <- function(r, wanted) {
    yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
    idx <- match(wanted, yrs)
    if (any(is.na(idx)))
      stop("Missing years: ",
           paste(wanted[is.na(idx)], collapse = ", "), call. = FALSE)
    values(r[[idx]])[seq_along(valid_cells), , drop = FALSE]
  }
  
  cov_vals <- list()
  for (nm in names(covariate_defs)) {
    spec <- covariate_defs[[nm]]
    r    <- all_standardized[[spec$std_key]]
    cov_vals[[nm]] <- get_cov_vals(r, hiv_years_hist)
  }
 
  #  HISTORICAL PANEL + VIF + CORRELATION SELECTION
  
  #    Panel  
  panel_list <- vector("list", length(hiv_years_hist))
  for (i in seq_along(hiv_years_hist)) {
    d <- data.frame(pixel_id = seq_len(n_pix),
                    x = coords[, 1], y = coords[, 2],
                    year = hiv_years_hist[i],
                    hiv  = hiv_vals[, i])
    for (nm in names(cov_vals)) d[[nm]] <- cov_vals[[nm]][, i]
    panel_list[[i]] <- d
  }
  panel <- bind_rows(panel_list) |> filter(!is.na(hiv))
  for (nm in names(cov_vals)) panel <- panel[!is.na(panel[[nm]]), ]
  
  panel <- panel |>
    group_by(pixel_id) |> arrange(year, .by_group = TRUE) |>
    mutate(hiv_lag = dplyr::lag(hiv)) |> ungroup() |>
    filter(!is.na(hiv_lag))
  panel$year_id <- panel$year - min(hiv_years_hist) + 1L
  panel$time    <- panel$year - min(hiv_years_hist)
  cat("Panel rows:", nrow(panel), "\n")
  
  #   VIF (single year 2010)
  cat("\n--- VIF selection ---\n")
  all_cov_names <- names(covariate_defs)
  vif_data <- panel[panel$year == 2010, all_cov_names, drop = FALSE] |> na.omit()
  if (nrow(vif_data) > 10000)
    vif_data <- vif_data[sample.int(nrow(vif_data), 10000), , drop = FALSE]
  
  vif_model <- lm(scale(vif_data[[1]]) ~ ., data = vif_data)
  vif_vals  <- car::vif(vif_model)
  selected_covs <- names(vif_vals)[vif_vals <= 10]
  
  #  Correlation pruning  
  cat("\n--- Correlation selection ---\n")
  cor_matrix <- cor(vif_data, use = "pairwise.complete.obs")
  high_pairs <- which(abs(cor_matrix) > 0.8 & abs(cor_matrix) < 1, arr.ind = TRUE)
  dropped_for_corr <- character(0)
  if (nrow(high_pairs)) {
    for (i in seq_len(nrow(high_pairs))) {
      r1 <- rownames(cor_matrix)[high_pairs[i, 1]]
      r2 <- colnames(cor_matrix)[high_pairs[i, 2]]
      if (r1 < r2 && r1 %in% selected_covs && r2 %in% selected_covs) {
        drop <- if (vif_vals[r1] >= vif_vals[r2]) r1 else r2
        dropped_for_corr <- union(dropped_for_corr, drop)
      }
    }
    selected_covs <- setdiff(selected_covs, dropped_for_corr)
  }
  cat(sprintf("\n[SELECTION] Final (%d): %s\n",
              length(selected_covs), paste(selected_covs, collapse = ", ")))
 
  #  SPLIT, BINNING, MESH, CAR GRAPH, FORMULAS
   
  panel_train_inla <- panel[panel$year %in% years_train, ]
  panel_test_inla  <- panel[panel$year %in% years_test, ]
  
  for (v in selected_covs) {
    panel_train_inla[[paste0(v, "_bin")]] <-
      inla.group(panel_train_inla[[v]], n = n_bins, method = "quantile")
    bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
    panel_test_inla[[paste0(v, "_bin")]] <- vapply(
      panel_test_inla[[v]], function(x) bv[which.min(abs(bv - x))], numeric(1))
  }
  panel_train_inla$Intercept <- 1
  panel_test_inla$Intercept  <- 1
  panel_train_inla$response  <- panel_train_inla$hiv
  panel_test_inla$response   <- panel_test_inla$hiv
  cat("Train rows:", nrow(panel_train_inla),
      "| Test rows:", nrow(panel_test_inla), "\n")
  
  #   SPDE mesh  
  set.seed(123)
  coords_mesh <- as.matrix(unique(panel[, c("x", "y")]))
  if (nrow(coords_mesh) > 3000L)
    coords_mesh <- coords_mesh[sample.int(nrow(coords_mesh), 3000L), ]
  mesh <- fm_mesh_2d_inla(loc = coords_mesh,
                          max.edge = c(120000, 300000),
                          cutoff = 30000, offset = c(200000, 400000))
  spde <- inla.spde2.pcmatern(mesh, alpha = 2,
                              prior.range = c(100000, 0.5),
                              prior.sigma = c(1, 0.01), constr = TRUE)
  spde_index <- inla.spde.make.index("spatial", n.spde = spde$n.spde)
  cat("Mesh nodes:", mesh$n, "\n")
  
  #   CAR graph  
  set.seed(123)
  coords_car <- as.matrix(unique(panel[, c("x", "y")]))
  if (nrow(coords_car) > 3000L)
    coords_car <- coords_car[sample.int(nrow(coords_car), 3000L), ]
  nb         <- spdep::dnearneigh(coords_car, d1 = 0, d2 = 50000)
  adj_matrix <- spdep::nb2mat(nb, style = "B", zero.policy = TRUE)
  graph      <- Matrix::Matrix(adj_matrix, sparse = TRUE)
  
  car_coords_df <- as.data.frame(coords_car)
  colnames(car_coords_df) <- c("x", "y")
  car_coords_df$graph_index <- seq_len(nrow(car_coords_df))
  pixel_coords <- panel[, c("pixel_id", "x", "y")] |> distinct()
  pixel_to_car <- left_join(pixel_coords, car_coords_df, by = c("x", "y")) |>
    filter(!is.na(graph_index))
  cat("CAR graph nodes:", nrow(graph), "\n")
  
  #   Formulas  
  rw2_terms <- paste(
    paste0("f(", selected_covs, "_bin, model='rw2', scale.model=TRUE, constr=TRUE)"),
    collapse = " + ")
  n_year <- length(hiv_years_hist)
  
  panel_train_inla <- left_join(panel_train_inla, pixel_to_car, by = "pixel_id")
  panel_test_inla  <- left_join(panel_test_inla,  pixel_to_car, by = "pixel_id")
  
  formula_M1 <- as.formula(paste(
    "response ~ -1 + Intercept + hiv_lag +", rw2_terms,
    "+ f(spatial, model=spde) + f(year_id, model='ar1', values = 1:", n_year, ")"))
  
  formula_M4 <- as.formula(paste(
    "response ~ -1 + Intercept + hiv_lag +", rw2_terms,
    "+ f(graph_index, model='bym2', graph=graph, constr=TRUE, scale.model=TRUE)",
    "+ f(year_id, model='ar1', values = 1:", n_year, ")"))
  
  formula_M5 <- as.formula(paste(
    "response ~ -1 + Intercept + hiv_lag +", rw2_terms,
    "+ f(year_id, model='ar1', values = 1:", n_year, ")"))
  
  formula_M5_simple <- as.formula(paste(
    "response ~ -1 + Intercept + hiv_lag + time +",
    paste(selected_covs, collapse = " + ")))
  
  model_formulas <- list(M1 = formula_M1, M4 = formula_M4, M5 = formula_M5)
 
  #  FIT ALL 10 MODELS (M1..M10)
   
  #   INLA helper  
  fit_inla_test <- function(formula, name, spatial_type = "none",
                            data_train, data_test) {
    fit <- NULL; pred <- NULL
    if (spatial_type == "spde") {
      A_tr <- inla.spde.make.A(mesh, loc = coords[data_train$pixel_id, , drop = FALSE])
      A_te <- inla.spde.make.A(mesh, loc = coords[data_test$pixel_id,  , drop = FALSE])
      ec   <- c("Intercept", "hiv_lag", paste0(selected_covs, "_bin"), "year_id")
      s_tr <- inla.stack(data = list(response = data_train$response), A = list(1, A_tr),
                         effects = list(data_train[, ec], spatial = spde_index$spatial),
                         tag = "train")
      s_te <- inla.stack(data = list(response = rep(NA_real_, nrow(data_test))),
                         A = list(1, A_te),
                         effects = list(data_test[, ec], spatial = spde_index$spatial),
                         tag = "test")
      full <- inla.stack(s_tr, s_te)
      fit <- tryCatch(inla(formula, data = inla.stack.data(full), family = "gaussian",
                           control.predictor = list(A = inla.stack.A(full), compute = TRUE),
                           control.compute = list(dic = TRUE, waic = TRUE),
                           control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                           verbose = FALSE), error = function(e) NULL)
      if (!is.null(fit))
        pred <- fit$summary.fitted.values[inla.stack.index(full, "test")$data, ]
    } else {
      combined <- bind_rows(data_train, data_test |> mutate(response = NA_real_))
      fit <- tryCatch(inla(formula, data = combined, family = "gaussian",
                           control.predictor = list(compute = TRUE),
                           control.compute = list(dic = TRUE, waic = TRUE),
                           control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                           verbose = FALSE), error = function(e) NULL)
      if (!is.null(fit))
        pred <- fit$summary.fitted.values[(nrow(data_train)+1):nrow(combined), ]
    }
    if (is.null(fit) || is.null(pred)) {
      warning("INLA fit failed for model: ", name)
      return(list(name = name, fit_summary_fixed = NULL,
                  dic = NA_real_, waic = NA_real_,
                  test_truth = data_test$response,
                  test_pred_mean = rep(NA_real_, nrow(data_test)),
                  test_pred_sd = NA_real_,
                  test_pred_low = NA_real_, test_pred_high = NA_real_,
                  converged = FALSE))
    }
    list(name = name, fit_summary_fixed = fit$summary.fixed,
         dic = fit$dic$dic, waic = fit$waic$waic,
         test_truth = data_test$response,
         test_pred_mean = pred$mean, test_pred_sd = pred$sd,
         test_pred_low = pred$`0.025quant`,
         test_pred_high = pred$`0.975quant`,
         converged = TRUE)
  }
  
  results <- list()
  results$M1 <- fit_inla_test(formula_M1, "M1", "spde", panel_train_inla, panel_test_inla)
  results$M4 <- fit_inla_test(formula_M4, "M4", "car",  panel_train_inla, panel_test_inla)
  results$M5 <- fit_inla_test(formula_M5_simple, "M5", "none",
                              panel_train_inla, panel_test_inla)
  
  #   Coordinates for ML models  
  if (!("x" %in% colnames(panel_train_inla)))
    panel_train_inla$x <- coords[panel_train_inla$pixel_id, 1]
  if (!("y" %in% colnames(panel_train_inla)))
    panel_train_inla$y <- coords[panel_train_inla$pixel_id, 2]
  if (!("x" %in% colnames(panel_test_inla)))
    panel_test_inla$x <- coords[panel_test_inla$pixel_id, 1]
  if (!("y" %in% colnames(panel_test_inla)))
    panel_test_inla$y <- coords[panel_test_inla$pixel_id, 2]
  
  ml_feature_cols <- c(selected_covs, "x", "y", "hiv_lag", "time")
  
  #   M3 LightGBM  
  tr_fit <- panel_train_inla[panel_train_inla$year <= 2013, ]
  tr_val <- panel_train_inla[panel_train_inla$year == 2014, ]
  lgb_fit <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data   = lgb.Dataset(as.matrix(tr_fit[, ml_feature_cols]), label = tr_fit$response),
    valids = list(val = lgb.Dataset(as.matrix(tr_val[, ml_feature_cols]),
                                    label = tr_val$response)),
    nrounds = 2000, early_stopping_rounds = 50, verbose = -1)
  results$M3 <- list(
    name = "M3", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = predict(lgb_fit, as.matrix(panel_test_inla[, ml_feature_cols])),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    best_iter = lgb_fit$best_iter)
  
  #   M6 Random Forest  
  rf_fit <- ranger::ranger(response ~ .,
                           data = panel_train_inla[, c(ml_feature_cols, "response")],
                           num.trees = 500, mtry = floor(sqrt(length(ml_feature_cols))),
                           min.node.size = 5, seed = 123)
  results$M6 <- list(
    name = "M6", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = predict(rf_fit,
                             data = panel_test_inla[, ml_feature_cols])$predictions,
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_)
  
  #   M7 Elastic Net 
  enet_fit <- cv.glmnet(as.matrix(panel_train_inla[, ml_feature_cols]),
                        panel_train_inla$response, alpha = 0.5, nfolds = 5)
  results$M7 <- list(
    name = "M7", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = as.numeric(predict(enet_fit,
                                        newx = as.matrix(panel_test_inla[, ml_feature_cols]),
                                        s = "lambda.min")),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    lambda_min = enet_fit$lambda.min)
  
  #   M8 XGBoost  
  xgb_fit <- xgb.train(
    params = list(objective = "reg:squarederror", eta = 0.05, max_depth = 6,
                  subsample = 0.8, colsample_bytree = 0.8),
    data   = xgb.DMatrix(as.matrix(panel_train_inla[, ml_feature_cols]),
                         label = panel_train_inla$response),
    nrounds = 1000, verbose = 0)
  results$M8 <- list(
    name = "M8", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = predict(xgb_fit,
                             as.matrix(panel_test_inla[, ml_feature_cols])),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    best_iter = xgb_fit$best_iteration)
  
  #   M9 GAMM  
  train_gam <- panel[panel$year %in% years_train, ]
  test_gam  <- panel[panel$year %in% years_test, ]
  gam_formula <- as.formula(paste(
    "hiv ~ s(year, bs='tp') + te(x, y, year, d=c(2,1), bs=c('tp','tp')) +",
    paste(selected_covs, collapse = " + "), "+ hiv_lag"))
  gam_fit <- tryCatch(bam(gam_formula, data = train_gam, discrete = TRUE, nthreads = 4),
                      error = function(e) NULL)
  results$M9 <- list(
    name = "M9", dic = NA_real_, waic = NA_real_,
    test_truth = test_gam$hiv,
    test_pred_mean = if (!is.null(gam_fit)) predict(gam_fit, newdata = test_gam)
    else rep(NA_real_, nrow(test_gam)),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    converged = !is.null(gam_fit))
  
  #   M10 BART  
  train_bart <- panel[panel$year %in% years_train, c(ml_feature_cols, "hiv")]
  test_bart  <- panel[panel$year %in% years_test, ml_feature_cols]
  bart_fit <- tryCatch(
    bart(x.train = as.matrix(train_bart[, ml_feature_cols]),
         y.train = train_bart$hiv,
         x.test  = as.matrix(test_bart),
         keeptrees = FALSE, nthread = 4, nchains = 2,
         nburn = 500, nsim = 1000),
    error = function(e) NULL)
  results$M10 <- list(
    name = "M10", dic = NA_real_, waic = NA_real_,
    test_truth = test_bart$hiv,
    test_pred_mean = if (!is.null(bart_fit)) bart_fit$yhat.test.mean
    else rep(NA_real_, nrow(test_bart)),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    converged = !is.null(bart_fit))
  
  #   M2 Stacking (M1, M3, M7, M8)  
  val_fit_years <- 2000:2013; val_year <- 2014
  panel_valfit <- panel_train_inla[panel_train_inla$year %in% val_fit_years, ]
  panel_val    <- panel_train_inla[panel_train_inla$year == val_year, ]
  
  # M1 on validation
  A_vf <- inla.spde.make.A(mesh, loc = as.matrix(panel_valfit[, c("x","y")]))
  A_v  <- inla.spde.make.A(mesh, loc = as.matrix(panel_val[,  c("x","y")]))
  ec   <- c("Intercept", "hiv_lag", paste0(selected_covs, "_bin"), "year_id")
  s_vf <- inla.stack(data = list(response = panel_valfit$response), A = list(1, A_vf),
                     effects = list(panel_valfit[, ec], spatial = spde_index$spatial),
                     tag = "fit")
  s_v  <- inla.stack(data = list(response = rep(NA_real_, nrow(panel_val))),
                     A = list(1, A_v),
                     effects = list(panel_val[, ec], spatial = spde_index$spatial),
                     tag = "val")
  full_v <- inla.stack(s_vf, s_v)
  fit_v <- inla(formula_M1, data = inla.stack.data(full_v), family = "gaussian",
                control.predictor = list(A = inla.stack.A(full_v), compute = TRUE),
                control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                verbose = FALSE)
  val_M1 <- fit_v$summary.fitted.values[inla.stack.index(full_v, "val")$data, "mean"]
  
  # M3 validation
  lgb_val <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data   = lgb.Dataset(as.matrix(panel_valfit[, ml_feature_cols]),
                         label = panel_valfit$response),
    nrounds = results$M3$best_iter, verbose = -1)
  val_M3 <- predict(lgb_val, as.matrix(panel_val[, ml_feature_cols]))
  
  # M7 validation
  enet_val <- cv.glmnet(as.matrix(panel_valfit[, ml_feature_cols]),
                        panel_valfit$response, alpha = 0.5, nfolds = 5)
  val_M7 <- as.numeric(predict(enet_val,
                               newx = as.matrix(panel_val[, ml_feature_cols]),
                               s = "lambda.min"))
  
  # M8 validation
  xgb_val <- xgb.train(
    params = list(objective = "reg:squarederror", eta = 0.05, max_depth = 6),
    data   = xgb.DMatrix(as.matrix(panel_valfit[, ml_feature_cols]),
                         label = panel_valfit$response),
    nrounds = results$M8$best_iter, verbose = 0)
  val_M8 <- predict(xgb_val, as.matrix(panel_val[, ml_feature_cols]))
  
  # QP weights
  P <- cbind(M1 = val_M1, M3 = val_M3, M7 = val_M7, M8 = val_M8)
  y <- panel_val$response
  qp <- solve.QP(crossprod(P) + diag(1e-8, ncol(P)), crossprod(P, y),
                 cbind(rep(1, ncol(P)), diag(ncol(P))),
                 c(1, rep(0, ncol(P))), meq = 1)
  stack_weights <- setNames(qp$solution, colnames(P))
  cat("Stacking weights (M1, M3, M7, M8):",
      paste(round(stack_weights, 3), collapse = ", "), "\n")
  
  results$M2 <- list(
    name = "M2", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = stack_weights["M1"] * results$M1$test_pred_mean +
      stack_weights["M3"] * results$M3$test_pred_mean +
      stack_weights["M7"] * results$M7$test_pred_mean +
      stack_weights["M8"] * results$M8$test_pred_mean,
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    stack_weights = stack_weights)
 
  #   COMPARISON TABLE + BEST MODEL
 score_model <- function(r) {
    err <- r$test_pred_mean - r$test_truth
    data.frame(model = r$name,
               test_RMSE = sqrt(mean(err^2, na.rm = TRUE)),
               test_MAE  = mean(abs(err),   na.rm = TRUE),
               DIC  = r$dic, WAIC = r$waic,
               stringsAsFactors = FALSE)
  }
  
  all_models <- c("M1","M2","M3","M4","M5","M6","M7","M8","M9","M10")
  comparison_table <- bind_rows(lapply(results[all_models], score_model)) |>
    arrange(test_RMSE)
  print(comparison_table)
  
  best_model_name <- comparison_table$model[1]
  cat("\n[BEST MODEL]", best_model_name, "\n")
  
  best_info <- list(
    best_model_name  = best_model_name,
    best_formula     = if (best_model_name %in% names(model_formulas))
      model_formulas[[best_model_name]] else NULL,
    selected_covs    = selected_covs,
    stack_weights    = if (best_model_name == "M2") results$M2$stack_weights else NULL,
    comparison_table = comparison_table)
 #   HIV FORECAST 2019-2030 (M5 + sigma_hat)
  # Same logic as the original forecast block:
  #   - M5 is a non-spatial INLA fit with linear covariates + AR(1).
  #   - Its coefficients drive a linear prediction for each forecast year.
  #   - sigma_hat is the sd of (test_pred_mean - test_truth).
  #   - Mean = linear prediction; SD = sigma_hat; lower/upper = ±1.96*sigma_hat.
  #   - Predictions clipped to >= 0 (same as the original).
  # Results stored in forecast_rasters_hiv and uncertainty_rasters_hiv.
  
  forecast_years_hiv <- 2019:2030
   # M5 coefficients
  coef_m5 <- results$M5$fit_summary_fixed
  beta <- setNames(coef_m5$mean, rownames(coef_m5))
   # sigma_hat from test residuals
  residuals <- results$M5$test_pred_mean - results$M5$test_truth
  sigma_hat <- sd(residuals, na.rm = TRUE)
  cat("M5 coefficients:\n"); print(beta)
  cat("sigma_hat =", round(sigma_hat, 4), "\n")
 # Helper: covariate for a given year (from all_standardized) 
  read_cov_year <- function(nm, yr) {
    spec   <- covariate_defs[[nm]]
    src_yr <- if (yr <= 2025) yr else 2025
    r   <- all_standardized[[spec$std_key]]
    yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
    idx <- match(src_yr, yrs)
    if (is.na(idx)) idx <- which.min(abs(yrs - src_yr))
    values(r[[idx]])[valid_cells]
  }
  
  # Initial lag = observed 2018 HIV (from panel)
  lag_2018 <- panel[panel$year == 2018, c("pixel_id", "hiv")]
  current_lag <- rep(NA_real_, n_pix)
  current_lag[lag_2018$pixel_id] <- lag_2018$hiv
  if (anyNA(current_lag))
    current_lag[is.na(current_lag)] <- median(current_lag, na.rm = TRUE)
   #  Forecast loop 
  forecast_rasters_hiv   <- list()
  uncertainty_rasters_hiv <- list()
  
  for (yr in forecast_years_hiv) {
    cat("\nForecasting HIV", yr, "\n")
    # Covariate values for this year
    educ_y  <- read_cov_year("educ",  yr)
    ntl_y   <- read_cov_year("ntl",   yr)
    built_y <- read_cov_year("built", yr)
    smod_y  <- read_cov_year("smod",  yr)
    time_y  <- rep(yr - 2000, n_pix)
    interc  <- rep(1, n_pix)
   # Linear predictor
    pred_vals <- beta["(Intercept)"] * interc +
      beta["hiv_lag"]     * current_lag +
      beta["time"]        * time_y +
      beta["educ"]        * educ_y +
      beta["ntl"]         * ntl_y +
      beta["built"]       * built_y +
      beta["smod"]        * smod_y
  # Clip to >= 0 (same as the original clamp_to_zero = TRUE)
    pred_vals <- pmax(pred_vals, 0)
  # Mean raster
    r_mean <- template; values(r_mean) <- NA
    values(r_mean)[valid_cells] <- pred_vals
    names(r_mean) <- paste0("ETH_HIV_", yr)
    forecast_rasters_hiv[[as.character(yr)]] <- r_mean
   # Uncertainty rasters (SD, lower, upper)
    r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
    r_lower <- r_mean
    values(r_lower) <- values(r_mean) - 1.96 * sigma_hat
    r_upper <- r_mean
    values(r_upper) <- values(r_mean) + 1.96 * sigma_hat
    r_lower <- clamp(r_lower, lower = 0, values = TRUE)
    names(r_sd)    <- paste0("HIV_sd_",    yr)
    names(r_lower) <- paste0("HIV_lower_", yr)
    names(r_upper) <- paste0("HIV_upper_", yr)
    
    uncertainty_rasters_hiv[[as.character(yr)]] <- list(
      sd = r_sd, lower = r_lower, upper = r_upper)
   # Feed prediction forward
    current_lag <- pred_vals
  }
   cat("\nForecasts complete for", length(forecast_years_hiv), "years.\n")
   #  HIV STANDARDISATION (transform if skewed + scale + cap)
 # Same rule as the original:
  #   - per-raster skewness check via moments::skewness
  #   - log1p if |skewness| > 1.0
  #   - z-score (or min-max) using the raster's own mean/sd (or min/max)
  #   - clip to [-5, +5] when cap_flag = TRUE
  # Output: hiv_standardized[[year]] — SpatRaster in memory.
  scaling_method <- "standard"
  scaling_suffix <- if (scaling_method == "standard") "standardized" else "minmax"
  skew_threshold <- 1.0
  cap_lower      <- -5
  cap_upper      <-  5
  cap_flag       <- TRUE
  years          <- 2000:2030
  
  scale_vector <- function(x, method, params) {
    if (method == "standard")    (x - params$mean) / params$sd
    else if (method == "minmax") (x - params$min) / (params$max - params$min)
    else stop("Unknown scaling method")
  }
  cap_vector <- function(x, lower, upper) {
    x[x < lower] <- lower; x[x > upper] <- upper; x
  }
  
  hiv_standardized <- list()
  
  for (yr in years) {
     #   Get the raster  
    r <- NULL
    if (yr %in% hiv_years_hist) {
      r <- hiv_stack[[match(yr, hiv_years_hist)]]
    } else if (exists("forecast_rasters_hiv") &&
               !is.null(forecast_rasters_hiv[[as.character(yr)]])) {
      r <- forecast_rasters_hiv[[as.character(yr)]]
    }
    if (is.null(r)) { warning("No raster for ", yr, " — skipping."); next }
    
    vals  <- values(r, mat = FALSE)
    valid <- !is.na(vals)
    if (!any(valid)) { warning("No valid pixels in ", yr, " — skipping."); next }
    orig_vals <- vals[valid]
     #   Skewness + transform  
    skew_val          <- skewness(orig_vals, na.rm = TRUE)
    transform_applied <- "none"
    if (abs(skew_val) > skew_threshold) {
      vals_trans        <- log1p(vals)
      transform_applied <- "log1p"
    } else {
      vals_trans <- vals
    }
    trans_vals <- vals_trans[valid]
    #   Fit scaler  
    if (scaling_method == "standard") {
      scale_params <- list(mean = mean(trans_vals, na.rm = TRUE),
                           sd   = sd(trans_vals,   na.rm = TRUE))
    } else {
      scale_params <- list(min = min(trans_vals, na.rm = TRUE),
                           max = max(trans_vals, na.rm = TRUE))
    }
    vals_scaled        <- vals_trans
    vals_scaled[valid] <- scale_vector(vals_trans[valid], scaling_method, scale_params)
  #  Cap  
    vals_capped        <- vals_scaled
    cap_applied        <- cap_flag
    if (cap_flag) {
      vals_capped[valid] <- cap_vector(vals_scaled[valid], cap_lower, cap_upper)
    }
  #   Store  
    r_out <- r
    values(r_out) <- vals_capped
    names(r_out)  <- paste0("ETH_HIV_", yr,
                            if (transform_applied != "none") "_log1p" else "",
                            "_", scaling_suffix,
                            if (cap_applied) "_capped" else "")
    hiv_standardized[[as.character(yr)]] <- r_out
    
    rm(r, r_out, vals, vals_trans, vals_scaled, vals_capped,
       trans_vals, orig_vals); gc()
  }  
  cat("\nStandardised rasters for", length(hiv_standardized), "years.\n")
 
  #   SUMMARY (in memory)
  hiv_summary <- bind_rows(lapply(names(hiv_standardized), function(yr) {
    r <- hiv_standardized[[yr]]
    v <- values(r)[valid_cells]
    v <- v[is.finite(v)]
    if (!length(v)) return(NULL)
    data.frame(year = as.integer(yr),
               mean = mean(v), sd = sd(v),
               min = min(v), max = max(v),
               n_valid = length(v))
  }))
  
  cat("\nPer-year standardised summary:\n")
  print(hiv_summary, row.names = FALSE)
 # Forecast summary (from the original loop)
  hiv_forecast_summary <- bind_rows(lapply(names(forecast_rasters_hiv), function(yr) {
    r <- forecast_rasters_hiv[[yr]]
    v <- values(r)[valid_cells]
    v <- v[is.finite(v)]
    if (!length(v)) return(NULL)
    data.frame(year = as.integer(yr),
               mean = mean(v), sd = sd(v),
               min = min(v), max = max(v))
  }))
  cat("\nForecast summary (mean / SD / min / max):\n")
  print(hiv_forecast_summary, row.names = FALSE)
 # Metadata (in-memory list — no file written)
  hiv_metadata <- list(
    variable             = "HIV",
    description          = "Standardised HIV covariate for Ethiopia, 2000-2030",
    source               = "GBD 5km resolution",
    historical_years     = hiv_years_hist,
    forecast_years       = forecast_years_hiv,
    training_years       = years_train,
    test_years           = years_test,
    selected_covariates  = selected_covs,
    vif_values           = vif_vals,
    dropped_by_correlation = dropped_for_corr,
    best_model           = best_model_name,
    comparison_table     = comparison_table,
    sigma_hat            = sigma_hat,
    clamp_to_zero        = TRUE,
    standardisation      = list(method    = scaling_method,
                                transform = "per-year skewness",
                                skew_threshold = skew_threshold,
                                cap_applied = cap_flag,
                                cap_lower = cap_lower,
                                cap_upper = cap_upper),
    summary              = hiv_summary,
    forecast_summary     = hiv_forecast_summary)
  #    FINAL STATE
  cat("\n=== HIV PIPELINE COMPLETE ===\n")
  cat("Objects in memory:\n")
  cat("  panel                  :", nrow(panel),            "rows\n")
  cat("  panel_train_inla       :", nrow(panel_train_inla), "rows\n")
  cat("  panel_test_inla        :", nrow(panel_test_inla),  "rows\n")
  cat("  results (M1..M10)      :", length(results),        "models\n")
  cat("  comparison_table       :", nrow(comparison_table), "rows\n")
  cat("  best_model_name        :", best_model_name,        "\n")
  cat("  selected_covs          :", paste(selected_covs, collapse = ", "), "\n")
  cat("  stack_weights          :",
      if (!is.null(stack_weights)) paste(round(stack_weights, 3), collapse = ", ")
      else "n/a", "\n")
  cat("  sigma_hat              :", round(sigma_hat, 4), "\n")
  cat("  mesh / spde / spde_index / graph / pixel_to_car : available\n")
  cat("  lgb_fit, rf_fit, enet_fit, xgb_fit, gam_fit, bart_fit : available\n")
  cat("  forecast_rasters_hiv   :", length(forecast_rasters_hiv),   "SpatRasters\n")
  cat("  uncertainty_rasters_hiv:", length(uncertainty_rasters_hiv),"entries (sd/lower/upper)\n")
  cat("  hiv_standardized       :", length(hiv_standardized),      "SpatRasters\n")
  cat("  hiv_summary            :", nrow(hiv_summary),             "rows\n")
  cat("  hiv_forecast_summary   :", nrow(hiv_forecast_summary),    "rows\n")
  cat("  hiv_metadata           : 1 named list\n")
 
  
  #----  5. Diarrhea ----
 
  #  DIARRHEA SETUP
  # Loads target rasters and covariates at target cells.
 diarrhea_dir <- file.path(cfg$gbd_root, "diarrhea")
  
  if (!exists("all_standardized") || length(all_standardized) == 0)
    stop("`all_standardized` not found.", call. = FALSE)
  if (!dir.exists(diarrhea_dir))
    stop("`diarrhea_dir` does not exist: ", diarrhea_dir, call. = FALSE)
  
  diarrhea_prefix <- "ETH_diarrhea_"
  
  find_year_file <- function(prefix, year, dir) {
    pat <- paste0("^ETH_", prefix, "_", year, "[^/]*\\.tif$")
    hits <- list.files(dir, pattern = pat, full.names = TRUE, ignore.case = TRUE)
    if (!length(hits)) return(NA_character_)
    sort(hits)[1]
  }
  
  all_files <- list.files(diarrhea_dir, pattern = "diarrhea",
                          full.names = FALSE, ignore.case = TRUE)
  avail_years <- sort(unique(as.numeric(
    sub(".*_(\\d{4})[^/]*\\.tif$", "\\1", all_files)
  )))
  avail_years <- avail_years[!is.na(avail_years) & avail_years <= 2019]
  if (!length(avail_years))
    stop("No historical diarrhea files found (<= 2019).", call. = FALSE)
  
  diarrhea_years_hist <- avail_years
  years_train         <- intersect(diarrhea_years_hist, 2000:2014)
  years_test          <- intersect(diarrhea_years_hist, 2015:2019)
  years_all           <- diarrhea_years_hist
  forecast_years      <- 2020:2030
  min_year            <- min(diarrhea_years_hist)
  
  n_bins <- 30
  set.seed(20260829)
  
  cat("Historical years:", paste(diarrhea_years_hist, collapse = ", "), "\n")
  cat("Forecast years :", paste(forecast_years, collapse = ", "), "\n")
   covariate_defs <- list(
    water  = list(std_key = "water",               is_static = FALSE),
    wash   = list(std_key = "wash",                is_static = FALSE),
    educ   = list(std_key = "educ",                is_static = FALSE),
    ntl    = list(std_key = "ntl",                 is_static = FALSE),
    built  = list(std_key = "built",               is_static = FALSE),
    chirps = list(std_key = "rainfall",            is_static = FALSE),
    precip = list(std_key = "total_precipitation", is_static = FALSE),
    spi3   = list(std_key = "spi3",                is_static = FALSE),
    t2m    = list(std_key = "temperature_2m",      is_static = FALSE),
    swl1   = list(std_key = "soil_water_1",        is_static = FALSE),
    swl2   = list(std_key = "soil_water_2",        is_static = FALSE)
  )
  
  missing_keys <- character(0)
  for (nm in names(covariate_defs))
    if (!covariate_defs[[nm]]$std_key %in% names(all_standardized))
      missing_keys <- c(missing_keys, covariate_defs[[nm]]$std_key)
  if (length(missing_keys))
    stop("Missing from `all_standardized`: ",
         paste(unique(missing_keys), collapse = ", "), call. = FALSE)
   #   Load the diarrhea target at target cells  
  diarrhea_files <- vapply(diarrhea_years_hist,
                           function(y) find_year_file("diarrhea", y, diarrhea_dir),
                           character(1))
  missing_diarrhea <- diarrhea_years_hist[is.na(diarrhea_files)]
  if (length(missing_diarrhea))
    stop("Missing Diarrhea rasters for years: ",
         paste(missing_diarrhea, collapse = ", "),
         " in ", diarrhea_dir, call. = FALSE)
  
  diarrhea_stack <- rast(diarrhea_files)
  template       <- diarrhea_stack[[1]]
  valid_cells    <- which(!is.na(values(template)))
  coords         <- xyFromCell(template, valid_cells)
  n_pix          <- length(valid_cells)
  diarrhea_vals  <- values(diarrhea_stack)[valid_cells, , drop = FALSE]
  #   Extract covariates at target cells  
  get_cov_vals <- function(r, wanted) {
    yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
    idx <- match(wanted, yrs)
    if (any(is.na(idx)))
      stop("Missing years: ",
           paste(wanted[is.na(idx)], collapse = ", "), call. = FALSE)
    values(r[[idx]])[seq_along(valid_cells), , drop = FALSE]
  }
  
  cov_vals <- list()
  for (nm in names(covariate_defs))
    cov_vals[[nm]] <- get_cov_vals(all_standardized[[covariate_defs[[nm]]$std_key]],
                                   diarrhea_years_hist)
 #   DIARRHEA HISTORICAL PANEL + VIF + CORRELATION
  # Uses diarrhea_stack / diarrhea_vals / cov_vals  
  # No re-loading of the target.
  #  Panel  
  panel_list <- vector("list", length(diarrhea_years_hist))
  for (i in seq_along(diarrhea_years_hist)) {
    d <- data.frame(pixel_id = seq_len(n_pix),
                    x = coords[, 1], y = coords[, 2],
                    year = diarrhea_years_hist[i],
                    diarrhea = diarrhea_vals[, i])
    for (nm in names(cov_vals)) d[[nm]] <- cov_vals[[nm]][, i]
    panel_list[[i]] <- d
  }
  panel <- bind_rows(panel_list) |> filter(!is.na(diarrhea))
  for (nm in names(cov_vals)) panel <- panel[!is.na(panel[[nm]]), ]
  
  panel <- panel |>
    group_by(pixel_id) |> arrange(year, .by_group = TRUE) |>
    mutate(diarrhea_lag = dplyr::lag(diarrhea)) |> ungroup() |>
    filter(!is.na(diarrhea_lag))
  panel$year_id <- match(panel$year, sort(unique(panel$year)))
  panel$time    <- panel$year - min(diarrhea_years_hist)
  cat("Panel rows:", nrow(panel), "\n")
 #   VIF (single year 2010) 
  cat("\n--- VIF selection ---\n")
  all_cov_names <- names(covariate_defs)
  vif_data <- panel[panel$year == 2010, all_cov_names, drop = FALSE] |> na.omit()
  if (nrow(vif_data) > 10000)
    vif_data <- vif_data[sample.int(nrow(vif_data), 10000), , drop = FALSE]
  
  vif_model <- lm(scale(vif_data[[1]]) ~ ., data = vif_data)
  vif_vals  <- car::vif(vif_model)
  selected_covs <- names(vif_vals)[vif_vals <= 10]
  #  Correlation pruning  
  cat("\n--- Correlation selection ---\n")
  cor_matrix <- cor(vif_data, use = "pairwise.complete.obs")
  high_pairs <- which(abs(cor_matrix) > 0.8 & abs(cor_matrix) < 1, arr.ind = TRUE)
  dropped_for_corr <- character(0)
  if (nrow(high_pairs)) {
    for (i in seq_len(nrow(high_pairs))) {
      r1 <- rownames(cor_matrix)[high_pairs[i, 1]]
      r2 <- colnames(cor_matrix)[high_pairs[i, 2]]
      if (r1 < r2 && r1 %in% selected_covs && r2 %in% selected_covs) {
        drop <- if (vif_vals[r1] >= vif_vals[r2]) r1 else r2
        dropped_for_corr <- union(dropped_for_corr, drop)
      }
    }
    selected_covs <- setdiff(selected_covs, dropped_for_corr)
  }
  cat(sprintf("\n[SELECTION] Final (%d): %s\n",
              length(selected_covs), paste(selected_covs, collapse = ", ")))
  #  SPLIT, BINNING, MESH, CAR GRAPH, FORMULAS
 panel_train_inla <- panel[panel$year %in% years_train, ]
  panel_test_inla  <- panel[panel$year %in% years_test, ]
  
  for (v in selected_covs) {
    panel_train_inla[[paste0(v, "_bin")]] <-
      inla.group(panel_train_inla[[v]], n = n_bins, method = "quantile")
    bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
    panel_test_inla[[paste0(v, "_bin")]] <- vapply(
      panel_test_inla[[v]], function(x) bv[which.min(abs(bv - x))], numeric(1))
  }
  panel_train_inla$Intercept <- 1
  panel_test_inla$Intercept  <- 1
  panel_train_inla$response  <- panel_train_inla$diarrhea
  panel_test_inla$response   <- panel_test_inla$diarrhea
  cat("Train rows:", nrow(panel_train_inla),
      "| Test rows:", nrow(panel_test_inla), "\n")
 #  SPDE mesh  
  set.seed(123)
  coords_mesh <- as.matrix(unique(panel[, c("x", "y")]))
  if (nrow(coords_mesh) > 3000L)
    coords_mesh <- coords_mesh[sample.int(nrow(coords_mesh), 3000L), ]
  mesh <- fm_mesh_2d_inla(loc = coords_mesh,
                          max.edge = c(120000, 300000),
                          cutoff = 30000, offset = c(200000, 400000))
  spde <- inla.spde2.pcmatern(mesh, alpha = 2,
                              prior.range = c(100000, 0.5),
                              prior.sigma = c(1, 0.01), constr = TRUE)
  spde_index <- inla.spde.make.index("spatial", n.spde = spde$n.spde)
  cat("Mesh nodes:", mesh$n, "\n")
 #   CAR graph  
  set.seed(123)
  coords_car <- as.matrix(unique(panel[, c("x", "y")]))
  if (nrow(coords_car) > 3000L)
    coords_car <- coords_car[sample.int(nrow(coords_car), 3000L), ]
  nb         <- spdep::dnearneigh(coords_car, d1 = 0, d2 = 50000)
  adj_matrix <- spdep::nb2mat(nb, style = "B", zero.policy = TRUE)
  graph      <- Matrix::Matrix(adj_matrix, sparse = TRUE)
  
  car_coords_df <- as.data.frame(coords_car)
  colnames(car_coords_df) <- c("x", "y")
  car_coords_df$graph_index <- seq_len(nrow(car_coords_df))
  pixel_coords <- panel[, c("pixel_id", "x", "y")] |> distinct()
  pixel_to_car <- left_join(pixel_coords, car_coords_df, by = c("x", "y")) |>
    filter(!is.na(graph_index))
  cat("CAR graph nodes:", nrow(graph), "\n")
 #   Formulas  
  rw2_terms <- paste(
    paste0("f(", selected_covs, "_bin, model='rw2', scale.model=TRUE, constr=TRUE)"),
    collapse = " + ")
  n_year <- length(diarrhea_years_hist)
  
  panel_train_inla <- left_join(panel_train_inla, pixel_to_car, by = "pixel_id")
  panel_test_inla  <- left_join(panel_test_inla,  pixel_to_car, by = "pixel_id")
  
  formula_M1 <- as.formula(paste(
    "response ~ -1 + Intercept + diarrhea_lag +", rw2_terms,
    "+ f(spatial, model=spde) + f(year_id, model='ar1', values = 1:", n_year, ")"))
  
  formula_M4 <- as.formula(paste(
    "response ~ -1 + Intercept + diarrhea_lag +", rw2_terms,
    "+ f(graph_index, model='bym2', graph=graph, constr=TRUE, scale.model=TRUE)",
    "+ f(year_id, model='ar1', values = 1:", n_year, ")"))
  
  formula_M5_simple <- as.formula(paste(
    "response ~ -1 + Intercept + diarrhea_lag + time +",
    paste(selected_covs, collapse = " + ")))
  
  model_formulas <- list(M1 = formula_M1, M4 = formula_M4, M5 = formula_M5_simple)
 
  #   FIT ALL 8 MODELS (M1..M8)
  #  INLA helper  
  fit_inla_test <- function(formula, name, spatial_type = "none",
                            data_train, data_test) {
    fit <- NULL; pred <- NULL
    if (spatial_type == "spde") {
      A_tr <- inla.spde.make.A(mesh, loc = coords[data_train$pixel_id, , drop = FALSE])
      A_te <- inla.spde.make.A(mesh, loc = coords[data_test$pixel_id,  , drop = FALSE])
      ec   <- c("Intercept", "diarrhea_lag",
                paste0(selected_covs, "_bin"), "year_id")
      s_tr <- inla.stack(data = list(response = data_train$response), A = list(1, A_tr),
                         effects = list(data_train[, ec], spatial = spde_index$spatial),
                         tag = "train")
      s_te <- inla.stack(data = list(response = rep(NA_real_, nrow(data_test))),
                         A = list(1, A_te),
                         effects = list(data_test[, ec], spatial = spde_index$spatial),
                         tag = "test")
      full <- inla.stack(s_tr, s_te)
      fit <- tryCatch(inla(formula, data = inla.stack.data(full), family = "gaussian",
                           control.predictor = list(A = inla.stack.A(full), compute = TRUE),
                           control.compute = list(dic = TRUE, waic = TRUE),
                           control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                           verbose = FALSE), error = function(e) NULL)
      if (!is.null(fit))
        pred <- fit$summary.fitted.values[inla.stack.index(full, "test")$data, ]
    } else {
      combined <- bind_rows(data_train, data_test |> mutate(response = NA_real_))
      fit <- tryCatch(inla(formula, data = combined, family = "gaussian",
                           control.predictor = list(compute = TRUE),
                           control.compute = list(dic = TRUE, waic = TRUE),
                           control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                           verbose = FALSE), error = function(e) NULL)
      if (!is.null(fit))
        pred <- fit$summary.fitted.values[(nrow(data_train)+1):nrow(combined), ]
    }
    if (is.null(fit) || is.null(pred)) {
      warning("INLA fit failed for model: ", name)
      return(list(name = name, fit_summary_fixed = NULL,
                  dic = NA_real_, waic = NA_real_,
                  test_truth = data_test$response,
                  test_pred_mean = rep(NA_real_, nrow(data_test)),
                  test_pred_sd = NA_real_,
                  test_pred_low = NA_real_, test_pred_high = NA_real_,
                  converged = FALSE))
    }
    list(name = name, fit_summary_fixed = fit$summary.fixed,
         dic = fit$dic$dic, waic = fit$waic$waic,
         test_truth = data_test$response,
         test_pred_mean = pred$mean, test_pred_sd = pred$sd,
         test_pred_low = pred$`0.025quant`,
         test_pred_high = pred$`0.975quant`,
         converged = TRUE)
  }
  
  results <- list()
  results$M1 <- fit_inla_test(formula_M1, "M1", "spde", panel_train_inla, panel_test_inla)
  results$M4 <- fit_inla_test(formula_M4, "M4", "car",  panel_train_inla, panel_test_inla)
  results$M5 <- fit_inla_test(formula_M5_simple, "M5", "none",
                              panel_train_inla, panel_test_inla)
  #  Coordinates for ML models  
  if (!("x" %in% colnames(panel_train_inla)))
    panel_train_inla$x <- coords[panel_train_inla$pixel_id, 1]
  if (!("y" %in% colnames(panel_train_inla)))
    panel_train_inla$y <- coords[panel_train_inla$pixel_id, 2]
  if (!("x" %in% colnames(panel_test_inla)))
    panel_test_inla$x <- coords[panel_test_inla$pixel_id, 1]
  if (!("y" %in% colnames(panel_test_inla)))
    panel_test_inla$y <- coords[panel_test_inla$pixel_id, 2]
  
  ml_feature_cols <- c(selected_covs, "x", "y", "diarrhea_lag", "time")
  #   M3 LightGBM  
  tr_fit <- panel_train_inla[panel_train_inla$year <= 2013, ]
  tr_val <- panel_train_inla[panel_train_inla$year == 2014, ]
  lgb_fit <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data   = lgb.Dataset(as.matrix(tr_fit[, ml_feature_cols]), label = tr_fit$response),
    valids = list(val = lgb.Dataset(as.matrix(tr_val[, ml_feature_cols]),
                                    label = tr_val$response)),
    nrounds = 2000, early_stopping_rounds = 50, verbose = -1)
  results$M3 <- list(
    name = "M3", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = predict(lgb_fit, as.matrix(panel_test_inla[, ml_feature_cols])),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    best_iter = lgb_fit$best_iter)
 #  M6 Random Forest  
  rf_fit <- ranger::ranger(response ~ .,
                           data = panel_train_inla[, c(ml_feature_cols, "response")],
                           num.trees = 500, mtry = floor(sqrt(length(ml_feature_cols))),
                           min.node.size = 5, seed = 123)
  results$M6 <- list(
    name = "M6", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = predict(rf_fit,
                             data = panel_test_inla[, ml_feature_cols])$predictions,
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_)
 #  M7 Elastic Net  
  enet_fit <- cv.glmnet(as.matrix(panel_train_inla[, ml_feature_cols]),
                        panel_train_inla$response, alpha = 0.5, nfolds = 5)
  results$M7 <- list(
    name = "M7", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = as.numeric(predict(enet_fit,
                                        newx = as.matrix(panel_test_inla[, ml_feature_cols]),
                                        s = "lambda.min")),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    lambda_min = enet_fit$lambda.min)
  #   M8 GAMM  
  train_gam <- panel[panel$year %in% years_train, ]
  test_gam  <- panel[panel$year %in% years_test, ]
  gam_formula <- as.formula(paste(
    "diarrhea ~ s(year, bs='tp') + te(x, y, year, d=c(2,1), bs=c('tp','tp')) +",
    paste(selected_covs, collapse = " + "), "+ diarrhea_lag"))
  gam_fit <- tryCatch(bam(gam_formula, data = train_gam, discrete = TRUE, nthreads = 4),
                      error = function(e) NULL)
  results$M8 <- list(
    name = "M8", dic = NA_real_, waic = NA_real_,
    test_truth = test_gam$diarrhea,
    test_pred_mean = if (!is.null(gam_fit)) predict(gam_fit, newdata = test_gam)
    else rep(NA_real_, nrow(test_gam)),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    converged = !is.null(gam_fit))
  #   M2 Stacking (M1, M3, M7, M8)  
  val_fit_years <- 2000:2013; val_year <- 2014
  panel_valfit <- panel_train_inla[panel_train_inla$year %in% val_fit_years, ]
  panel_val    <- panel_train_inla[panel_train_inla$year == val_year, ]
 # M1 on validation
  A_vf <- inla.spde.make.A(mesh, loc = as.matrix(panel_valfit[, c("x","y")]))
  A_v  <- inla.spde.make.A(mesh, loc = as.matrix(panel_val[,  c("x","y")]))
  ec   <- c("Intercept", "diarrhea_lag",
            paste0(selected_covs, "_bin"), "year_id")
  s_vf <- inla.stack(data = list(response = panel_valfit$response), A = list(1, A_vf),
                     effects = list(panel_valfit[, ec], spatial = spde_index$spatial),
                     tag = "fit")
  s_v  <- inla.stack(data = list(response = rep(NA_real_, nrow(panel_val))),
                     A = list(1, A_v),
                     effects = list(panel_val[, ec], spatial = spde_index$spatial),
                     tag = "val")
  full_v <- inla.stack(s_vf, s_v)
  fit_v <- inla(formula_M1, data = inla.stack.data(full_v), family = "gaussian",
                control.predictor = list(A = inla.stack.A(full_v), compute = TRUE),
                control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                verbose = FALSE)
  val_M1 <- fit_v$summary.fitted.values[inla.stack.index(full_v, "val")$data, "mean"]
 # M3 validation
  lgb_val <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data = lgb.Dataset(as.matrix(panel_valfit[, ml_feature_cols]),
                       label = panel_valfit$response),
    nrounds = results$M3$best_iter, verbose = -1)
  val_M3 <- predict(lgb_val, as.matrix(panel_val[, ml_feature_cols]))
 # M7 validation
  enet_val <- cv.glmnet(as.matrix(panel_valfit[, ml_feature_cols]),
                        panel_valfit$response, alpha = 0.5, nfolds = 5)
  val_M7 <- as.numeric(predict(enet_val,
                               newx = as.matrix(panel_val[, ml_feature_cols]),
                               s = "lambda.min"))
  # M8 validation
  train_gam_v <- panel[panel$year %in% val_fit_years, ]
  test_gam_v  <- panel_val
  gam_fit_v <- tryCatch(bam(gam_formula, data = train_gam_v, discrete = TRUE, nthreads = 4),
                        error = function(e) NULL)
  val_M8 <- (if (!is.null(gam_fit_v)) predict(gam_fit_v, newdata = test_gam_v)
  else rep(NA_real_, nrow(test_gam_v)))
  # QP weights
  P <- cbind(M1 = val_M1, M3 = val_M3, M7 = val_M7, M8 = val_M8)
  y <- panel_val$response
  qp <- solve.QP(crossprod(P) + diag(1e-8, ncol(P)), crossprod(P, y),
                 cbind(rep(1, ncol(P)), diag(ncol(P))),
                 c(1, rep(0, ncol(P))), meq = 1)
  stack_weights <- setNames(qp$solution, colnames(P))
  cat("Stacking weights (M1, M3, M7, M8):",
      paste(round(stack_weights, 3), collapse = ", "), "\n")
  
  results$M2 <- list(
    name = "M2", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = stack_weights["M1"] * results$M1$test_pred_mean +
      stack_weights["M3"] * results$M3$test_pred_mean +
      stack_weights["M7"] * results$M7$test_pred_mean +
      stack_weights["M8"] * results$M8$test_pred_mean,
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    stack_weights = stack_weights)
 #   COMPARISON TABLE + BEST MODEL
  score_model <- function(r) {
    err <- r$test_pred_mean - r$test_truth
    data.frame(model = r$name,
               test_RMSE = sqrt(mean(err^2, na.rm = TRUE)),
               test_MAE  = mean(abs(err),   na.rm = TRUE),
               DIC  = r$dic, WAIC = r$waic,
               stringsAsFactors = FALSE)
  }
  
  all_models <- c("M1","M2","M3","M4","M5","M6","M7","M8")
  comparison_table <- bind_rows(lapply(results[all_models], score_model)) |>
    arrange(test_RMSE)
  print(comparison_table)
  
  best_model_name <- comparison_table$model[1]
  cat("\n[BEST MODEL]", best_model_name, "\n")
  
  best_info <- list(
    best_model_name  = best_model_name,
    best_formula     = if (best_model_name %in% names(model_formulas))
      model_formulas[[best_model_name]] else NULL,
    selected_covs    = selected_covs,
    stack_weights    = if (best_model_name == "M2") results$M2$stack_weights else NULL,
    comparison_table = comparison_table)
  #   DIARRHEA FORECAST 2020-2030 (M3 recursive + sigma_hat)
  # Same logic as the original forecast block:
  #   - Uses M3 (LightGBM) with features: selected covariates + x, y,
  #     diarrhea_lag, time.
  #   - Initial lag = observed 2019 diarrhea.
  #   - Recursive: each year's prediction becomes the next year's lag.
  #   - sigma_hat = sd(test_pred_mean - test_truth) from M3.
  #   - Lower/upper = mean ± 1.96·sigma_hat, clipped to >= 0.
  # Results stored in forecast_rasters_diarrhea and uncertainty_rasters_diarrhea.
  feature_cols <- c(selected_covs, "x", "y", "diarrhea_lag", "time")
  # sigma_hat from M3 test residuals
  sigma_hat <- sd(results$M3$test_pred_mean - results$M3$test_truth, na.rm = TRUE)
  cat("sigma_hat from M3 test residuals =", round(sigma_hat, 6), "\n")
 # Helper: covariate value for a year from all_standardized (2026-2030 → 2025)
  read_cov_year <- function(nm, yr) {
    spec   <- covariate_defs[[nm]]
    src_yr <- if (yr <= 2025) yr else 2025
    r   <- all_standardized[[spec$std_key]]
    yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
    idx <- match(src_yr, yrs)
    if (is.na(idx)) idx <- which.min(abs(yrs - src_yr))
    values(r[[idx]])[valid_cells]
  }
   # Initial lag = observed 2019 diarrhea (from panel)
  lag_2019 <- panel[panel$year == 2019, c("pixel_id", "diarrhea")]
  current_lag <- rep(NA_real_, n_pix)
  current_lag[lag_2019$pixel_id] <- lag_2019$diarrhea
  if (anyNA(current_lag))
    current_lag[is.na(current_lag)] <- median(current_lag, na.rm = TRUE)
  #   Recursive forecast loop 
  forecast_rasters_diarrhea   <- list()
  uncertainty_rasters_diarrhea <- list()
  
  for (yr in forecast_years) {
    cat("\nForecasting Diarrhea", yr, "\n")
  # Build feature matrix
    feat_mat <- cbind(
      x             = coords[, 1],
      y             = coords[, 2],
      diarrhea_lag  = current_lag,
      time          = yr - min_year)
    for (v in selected_covs) feat_mat <- cbind(feat_mat, setNames(read_cov_year(v, yr), v))
    feat_mat <- feat_mat[, feature_cols, drop = FALSE]
 # Predict
    pred_vals <- predict(lgb_fit, as.matrix(feat_mat))
    pred_vals <- pmax(pred_vals, 0)
 # Mean raster
    r_mean <- template; values(r_mean) <- NA
    values(r_mean)[valid_cells] <- pred_vals
    names(r_mean) <- paste0("ETH_diarrhea_", yr)
    forecast_rasters_diarrhea[[as.character(yr)]] <- r_mean
 # Uncertainty rasters
    r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
    r_lower <- r_mean
    values(r_lower) <- values(r_mean) - 1.96 * sigma_hat
    r_upper <- r_mean
    values(r_upper) <- values(r_mean) + 1.96 * sigma_hat
    r_lower <- clamp(r_lower, lower = 0, values = TRUE)
    r_upper <- clamp(r_upper, lower = 0, values = TRUE)
    names(r_sd)    <- paste0("ETH_diarrhea_sd_",    yr)
    names(r_lower) <- paste0("ETH_diarrhea_lower_", yr)
    names(r_upper) <- paste0("ETH_diarrhea_upper_", yr)
    
    uncertainty_rasters_diarrhea[[as.character(yr)]] <- list(
      sd = r_sd, lower = r_lower, upper = r_upper)
   current_lag <- pred_vals
  }
 cat("\nForecasts complete for", length(forecast_years), "years.\n")
 
  #   DIARRHEA STANDARDISATION (transform + scale + cap)
 # Same rule as the original:
  #   - per-raster skewness check via moments::skewness
  #   - log1p if |skewness| > 1.0
  #   - z-score (or min-max) using the raster's own mean/sd (or min/max)
  #   - clip to [-5, +5] when cap_flag = TRUE
  # Output: diarrhea_standardized[[year]] — SpatRaster in memory.
  
  scaling_method <- "standard"
  scaling_suffix <- if (scaling_method == "standard") "standardized" else "minmax"
  skew_threshold <- 1.0
  cap_lower      <- -5
  cap_upper      <-  5
  cap_flag       <- TRUE
  years          <- 2000:2030
  
  scale_vector <- function(x, method, params) {
    if (method == "standard")    (x - params$mean) / params$sd
    else if (method == "minmax") (x - params$min) / (params$max - params$min)
    else stop("Unknown scaling method")
  }
  cap_vector <- function(x, lower, upper) {
    x[x < lower] <- lower; x[x > upper] <- upper; x
  }
  
  diarrhea_standardized <- list()
  
  for (yr in years) {
  #   Get the raster  
    r <- NULL
    if (yr %in% diarrhea_years_hist) {
      r <- diarrhea_stack[[match(yr, diarrhea_years_hist)]]
    } else if (exists("forecast_rasters_diarrhea") &&
               !is.null(forecast_rasters_diarrhea[[as.character(yr)]])) {
      r <- forecast_rasters_diarrhea[[as.character(yr)]]
    }
    if (is.null(r)) { warning("No raster for ", yr, " — skipping."); next }
    
    vals  <- values(r, mat = FALSE)
    valid <- !is.na(vals)
    if (!any(valid)) { warning("No valid pixels in ", yr, " — skipping."); next }
    orig_vals <- vals[valid]
 #   Skewness + transform  
    skew_val          <- skewness(orig_vals, na.rm = TRUE)
    transform_applied <- "none"
    if (abs(skew_val) > skew_threshold) {
      vals_trans        <- log1p(vals)
      transform_applied <- "log1p"
    } else {
      vals_trans <- vals
    }
    trans_vals <- vals_trans[valid]
 #  Fit scaler  
    if (scaling_method == "standard") {
      scale_params <- list(mean = mean(trans_vals, na.rm = TRUE),
                           sd   = sd(trans_vals,   na.rm = TRUE))
    } else {
      scale_params <- list(min = min(trans_vals, na.rm = TRUE),
                           max = max(trans_vals, na.rm = TRUE))
    }
    vals_scaled        <- vals_trans
    vals_scaled[valid] <- scale_vector(vals_trans[valid], scaling_method, scale_params)
   #   Cap  
    vals_capped        <- vals_scaled
    cap_applied        <- cap_flag
    if (cap_flag) {
      vals_capped[valid] <- cap_vector(vals_scaled[valid], cap_lower, cap_upper)
    }
 #  Store  
    r_out <- r
    values(r_out) <- vals_capped
    names(r_out)  <- paste0("ETH_diarrhea_", yr,
                            if (transform_applied != "none") "_log1p" else "",
                            "_", scaling_suffix,
                            if (cap_applied) "_capped" else "")
    diarrhea_standardized[[as.character(yr)]] <- r_out
   rm(r, r_out, vals, vals_trans, vals_scaled, vals_capped,
       trans_vals, orig_vals); gc()
  }
  cat("\nStandardised rasters for", length(diarrhea_standardized), "years.\n")
  #  SUMMARY (in memory)
  diarrhea_summary <- bind_rows(lapply(names(diarrhea_standardized), function(yr) {
    r <- diarrhea_standardized[[yr]]
    v <- values(r)[valid_cells]
    v <- v[is.finite(v)]
    if (!length(v)) return(NULL)
    data.frame(year = as.integer(yr),
               mean = mean(v), sd = sd(v),
               min = min(v), max = max(v),
               n_valid = length(v))
  }))
  
  cat("\nPer-year standardised summary:\n")
  print(diarrhea_summary, row.names = FALSE)
  
  diarrhea_forecast_summary <- bind_rows(lapply(names(forecast_rasters_diarrhea), function(yr) {
    r <- forecast_rasters_diarrhea[[yr]]
    v <- values(r)[valid_cells]
    v <- v[is.finite(v)]
    if (!length(v)) return(NULL)
    data.frame(year = as.integer(yr),
               mean = mean(v), sd = sd(v),
               min = min(v), max = max(v))
  }))
  cat("\nForecast summary (mean / SD / min / max):\n")
  print(diarrhea_forecast_summary, row.names = FALSE)
  
  diarrhea_metadata <- list(
    variable             = "Diarrhea (diarrhea)",
    description          = "Standardised diarrhea covariate for Ethiopia, 2000-2030",
    source               = "GBD 5km resolution",
    historical_years     = diarrhea_years_hist,
    forecast_years       = forecast_years,
    training_years       = years_train,
    test_years           = years_test,
    selected_covariates  = selected_covs,
    vif_values           = vif_vals,
    dropped_by_correlation = dropped_for_corr,
    best_model           = best_model_name,
    comparison_table     = comparison_table,
    sigma_hat            = sigma_hat,
    standardisation      = list(method    = scaling_method,
                                transform = "per-year skewness",
                                skew_threshold = skew_threshold,
                                cap_applied = cap_flag,
                                cap_lower = cap_lower,
                                cap_upper = cap_upper),
    summary              = diarrhea_summary,
    forecast_summary     = diarrhea_forecast_summary)
  #   FINAL STATE
  cat("\n=== DIARRHEA PIPELINE COMPLETE ===\n")
  cat("Objects in memory:\n")
  cat("  panel                  :", nrow(panel),            "rows\n")
  cat("  panel_train_inla       :", nrow(panel_train_inla), "rows\n")
  cat("  panel_test_inla        :", nrow(panel_test_inla),  "rows\n")
  cat("  results (M1..M8)       :", length(results),        "models\n")
  cat("  comparison_table       :", nrow(comparison_table), "rows\n")
  cat("  best_model_name        :", best_model_name,        "\n")
  cat("  selected_covs          :", paste(selected_covs, collapse = ", "), "\n")
  cat("  stack_weights          :",
      if (!is.null(stack_weights)) paste(round(stack_weights, 3), collapse = ", ")
      else "n/a", "\n")
  cat("  sigma_hat              :", round(sigma_hat, 6), "\n")
  cat("  mesh / spde / spde_index / graph / pixel_to_car : available\n")
  cat("  lgb_fit, rf_fit, enet_fit, gam_fit : available\n")
  cat("  forecast_rasters_diarrhea    :", length(forecast_rasters_diarrhea),    "SpatRasters\n")
  cat("  uncertainty_rasters_diarrhea :", length(uncertainty_rasters_diarrhea), "entries (sd/lower/upper)\n")
  cat("  diarrhea_standardized        :", length(diarrhea_standardized),        "SpatRasters\n")
  cat("  diarrhea_summary             :", nrow(diarrhea_summary),               "rows\n")
  cat("  diarrhea_forecast_summary    :", nrow(diarrhea_forecast_summary),      "rows\n")
  cat("  diarrhea_metadata            : 1 named list\n")
 
  
  ##----  6. Any anemea  ----
 
  #   ALL Anaemia SETUP
  Anaemia_dir <- file.path(cfg$gbd_root, "Anaemia")
 if (!exists("all_standardized") || length(all_standardized) == 0)
    stop("`all_standardized` not found.", call. = FALSE)
  if (!dir.exists(Anaemia_dir))
    stop("`Anaemia_dir` does not exist: ", Anaemia_dir, call. = FALSE)
  
  Anaemia_prefix     <- "ETH_All_Anaemia_"
  Anaemia_years_hist <- 2000:2019
  years_train       <- 2000:2014
  years_test        <- 2015:2019
  years_all         <- Anaemia_years_hist
  forecast_years    <- 2020:2030
  min_year          <- min(Anaemia_years_hist)
  n_bins            <- 30
  set.seed(20260829)
  
  covariate_defs <- list(
    educ  = list(std_key = "educ",                is_static = FALSE),
    water = list(std_key = "water",               is_static = FALSE),
    wash  = list(std_key = "wash",                is_static = FALSE),
    chirps= list(std_key = "rainfall",            is_static = FALSE),
    spi3  = list(std_key = "spi3",                is_static = FALSE),
    t2m   = list(std_key = "temperature_2m",      is_static = FALSE),
    ndvi  = list(std_key = "ndvi",                is_static = FALSE),
    pm25  = list(std_key = "pm25",                is_static = FALSE),
    ntl   = list(std_key = "ntl",                 is_static = FALSE),
    built = list(std_key = "built",               is_static = FALSE),
    smod  = list(std_key = "smod",                is_static = FALSE),
    sw1   = list(std_key = "soil_water_1",        is_static = FALSE),
    dust  = list(std_key = "dust",                is_static = FALSE),
    elev  = list(std_key = "elevation",           is_static = TRUE)
  )
  
  missing_keys <- character(0)
  for (nm in names(covariate_defs))
    if (!covariate_defs[[nm]]$std_key %in% names(all_standardized))
      missing_keys <- c(missing_keys, covariate_defs[[nm]]$std_key)
  if (length(missing_keys))
    stop("Missing from `all_standardized`: ",
         paste(unique(missing_keys), collapse = ", "), call. = FALSE)
  
  find_year_file <- function(prefix, year, dir) {
    pat <- paste0("^ETH_", prefix, "_", year, "[^/]*\\.tif$")
    hits <- list.files(dir, pattern = pat, full.names = TRUE, ignore.case = TRUE)
    if (!length(hits)) return(NA_character_)
    sort(hits)[1]
  }
  
  Anaemia_files <- vapply(Anaemia_years_hist,
                          function(y) find_year_file("All_Anaemia", y, Anaemia_dir),
                          character(1))
  missing_Anaemia <- Anaemia_years_hist[is.na(Anaemia_files)]
  if (length(missing_Anaemia))
    stop("Missing Anaemia rasters for years: ",
         paste(missing_Anaemia, collapse = ", "),
         " in ", Anaemia_dir, call. = FALSE)
  
  Anaemia_stack  <- rast(Anaemia_files)
  template      <- Anaemia_stack[[1]]
  valid_cells   <- which(!is.na(values(template)))
  coords        <- xyFromCell(template, valid_cells)
  n_pix         <- length(valid_cells)
  Anaemia_vals   <- values(Anaemia_stack)[valid_cells, , drop = FALSE]
  
  get_cov_vals <- function(r, wanted) {
    yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
    idx <- match(wanted, yrs)
    if (any(is.na(idx)))
      stop("Missing years: ",
           paste(wanted[is.na(idx)], collapse = ", "), call. = FALSE)
    values(r[[idx]])[seq_along(valid_cells), , drop = FALSE]
  }
  
  cov_vals <- list(); cov_is_static <- list()
  for (nm in names(covariate_defs)) {
    spec <- covariate_defs[[nm]]
    r    <- all_standardized[[spec$std_key]]
    if (spec$is_static) {
      cov_vals[[nm]]      <- values(r[[1]])[valid_cells]
      cov_is_static[[nm]] <- TRUE
    } else {
      cov_vals[[nm]]      <- get_cov_vals(r, Anaemia_years_hist)
      cov_is_static[[nm]] <- FALSE
    }
  }
 #  Anaemia HISTORICAL PANEL + VIF + CORRELATION
  #   Panel  
  panel_list <- vector("list", length(Anaemia_years_hist))
  for (i in seq_along(Anaemia_years_hist)) {
    d <- data.frame(pixel_id = seq_len(n_pix),
                    x = coords[, 1], y = coords[, 2],
                    year = Anaemia_years_hist[i],
                    Anaemia = Anaemia_vals[, i])
    for (nm in names(cov_vals))
      d[[nm]] <- if (cov_is_static[[nm]]) cov_vals[[nm]] else cov_vals[[nm]][, i]
    panel_list[[i]] <- d
  }
  panel <- bind_rows(panel_list) |> filter(!is.na(Anaemia))
  for (nm in names(cov_vals)) panel <- panel[!is.na(panel[[nm]]), ]
  
  panel <- panel |>
    group_by(pixel_id) |> arrange(year, .by_group = TRUE) |>
    mutate(Anaemia_lag = dplyr::lag(Anaemia)) |> ungroup() |>
    filter(!is.na(Anaemia_lag))
  panel$year_id <- match(panel$year, sort(unique(panel$year)))
  panel$time    <- panel$year - min(Anaemia_years_hist)
  cat("Panel rows:", nrow(panel), "\n")
 #   VIF (single year 2010) 
  cat("\n--- VIF selection ---\n")
  all_cov_names <- names(covariate_defs)
  vif_data <- panel[panel$year == 2010, all_cov_names, drop = FALSE] |> na.omit()
  if (nrow(vif_data) > 10000)
    vif_data <- vif_data[sample.int(nrow(vif_data), 10000), , drop = FALSE]
  vif_model <- lm(scale(vif_data[[1]]) ~ ., data = vif_data)
  vif_vals  <- car::vif(vif_model)
  selected_covs <- names(vif_vals)[vif_vals <= 10]
 #  2.5 Correlation pruning  
  cat("\n--- Correlation selection ---\n")
  cor_matrix <- cor(vif_data, use = "pairwise.complete.obs")
  high_pairs <- which(abs(cor_matrix) > 0.8 & abs(cor_matrix) < 1, arr.ind = TRUE)
  dropped_for_corr <- character(0)
  if (nrow(high_pairs)) {
    for (i in seq_len(nrow(high_pairs))) {
      r1 <- rownames(cor_matrix)[high_pairs[i, 1]]
      r2 <- colnames(cor_matrix)[high_pairs[i, 2]]
      if (r1 < r2 && r1 %in% selected_covs && r2 %in% selected_covs) {
        drop <- if (vif_vals[r1] >= vif_vals[r2]) r1 else r2
        dropped_for_corr <- union(dropped_for_corr, drop)
      }
    }
    selected_covs <- setdiff(selected_covs, dropped_for_corr)
  }
  cat(sprintf("\n[SELECTION] Final (%d): %s\n",
              length(selected_covs), paste(selected_covs, collapse = ", ")))
 #   SPLIT, BINNING, MESH, CAR GRAPH, FORMULAS
  panel_train_inla <- panel[panel$year %in% years_train, ]
  panel_test_inla  <- panel[panel$year %in% years_test, ]
  
  for (v in selected_covs) {
    panel_train_inla[[paste0(v, "_bin")]] <-
      inla.group(panel_train_inla[[v]], n = n_bins, method = "quantile")
    bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
    panel_test_inla[[paste0(v, "_bin")]] <- vapply(
      panel_test_inla[[v]], function(x) bv[which.min(abs(bv - x))], numeric(1))
  }
  panel_train_inla$Intercept <- 1
  panel_test_inla$Intercept  <- 1
  panel_train_inla$response  <- panel_train_inla$Anaemia
  panel_test_inla$response   <- panel_test_inla$Anaemia
  cat("Train rows:", nrow(panel_train_inla),
      "| Test rows:", nrow(panel_test_inla), "\n")
 #   SPDE mesh  
  set.seed(123)
  coords_mesh <- as.matrix(unique(panel[, c("x", "y")]))
  if (nrow(coords_mesh) > 3000L)
    coords_mesh <- coords_mesh[sample.int(nrow(coords_mesh), 3000L), ]
  mesh <- fm_mesh_2d_inla(loc = coords_mesh,
                          max.edge = c(120000, 300000),
                          cutoff = 30000, offset = c(200000, 400000))
  spde <- inla.spde2.pcmatern(mesh, alpha = 2,
                              prior.range = c(100000, 0.5),
                              prior.sigma = c(1, 0.01), constr = TRUE)
  spde_index <- inla.spde.make.index("spatial", n.spde = spde$n.spde)
  cat("Mesh nodes:", mesh$n, "\n")
  #   CAR graph  
  set.seed(123)
  coords_car <- as.matrix(unique(panel[, c("x", "y")]))
  if (nrow(coords_car) > 3000L)
    coords_car <- coords_car[sample.int(nrow(coords_car), 3000L), ]
  nb         <- spdep::dnearneigh(coords_car, d1 = 0, d2 = 50000)
  adj_matrix <- spdep::nb2mat(nb, style = "B", zero.policy = TRUE)
  graph      <- Matrix::Matrix(adj_matrix, sparse = TRUE)
  
  car_coords_df <- as.data.frame(coords_car)
  colnames(car_coords_df) <- c("x", "y")
  car_coords_df$graph_index <- seq_len(nrow(car_coords_df))
  pixel_coords <- panel[, c("pixel_id", "x", "y")] |> distinct()
  pixel_to_car <- left_join(pixel_coords, car_coords_df, by = c("x", "y")) |>
    filter(!is.na(graph_index))
  cat("CAR graph nodes:", nrow(graph), "\n")
   #  Formulas  
  rw2_terms <- paste(
    paste0("f(", selected_covs, "_bin, model='rw2', scale.model=TRUE, constr=TRUE)"),
    collapse = " + ")
  n_year <- length(Anaemia_years_hist)
  
  panel_train_inla <- left_join(panel_train_inla, pixel_to_car, by = "pixel_id")
  panel_test_inla  <- left_join(panel_test_inla,  pixel_to_car, by = "pixel_id")
  
  formula_M1 <- as.formula(paste(
    "response ~ -1 + Intercept + Anaemia_lag +", rw2_terms,
    "+ f(spatial, model=spde) + f(year_id, model='ar1', values = 1:", n_year, ")"))
  
  formula_M4 <- as.formula(paste(
    "response ~ -1 + Intercept + Anaemia_lag +", rw2_terms,
    "+ f(graph_index, model='bym2', graph=graph, constr=TRUE, scale.model=TRUE)",
    "+ f(year_id, model='ar1', values = 1:", n_year, ")"))
  
  formula_M5_simple <- as.formula(paste(
    "response ~ -1 + Intercept + Anaemia_lag + time +",
    paste(selected_covs, collapse = " + ")))
  
  model_formulas <- list(M1 = formula_M1, M4 = formula_M4, M5 = formula_M5_simple)
  #  FIT ALL 8 MODELS (M1..M8)
  #  INLA helper  
  fit_inla_test <- function(formula, name, spatial_type = "none",
                            data_train, data_test) {
    fit <- NULL; pred <- NULL
    if (spatial_type == "spde") {
      A_tr <- inla.spde.make.A(mesh, loc = coords[data_train$pixel_id, , drop = FALSE])
      A_te <- inla.spde.make.A(mesh, loc = coords[data_test$pixel_id,  , drop = FALSE])
      ec   <- c("Intercept", "Anaemia_lag",
                paste0(selected_covs, "_bin"), "year_id")
      s_tr <- inla.stack(data = list(response = data_train$response), A = list(1, A_tr),
                         effects = list(data_train[, ec], spatial = spde_index$spatial),
                         tag = "train")
      s_te <- inla.stack(data = list(response = rep(NA_real_, nrow(data_test))),
                         A = list(1, A_te),
                         effects = list(data_test[, ec], spatial = spde_index$spatial),
                         tag = "test")
      full <- inla.stack(s_tr, s_te)
      fit <- tryCatch(inla(formula, data = inla.stack.data(full), family = "gaussian",
                           control.predictor = list(A = inla.stack.A(full), compute = TRUE),
                           control.compute = list(dic = TRUE, waic = TRUE),
                           control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                           verbose = FALSE), error = function(e) NULL)
      if (!is.null(fit))
        pred <- fit$summary.fitted.values[inla.stack.index(full, "test")$data, ]
    } else {
      combined <- bind_rows(data_train, data_test |> mutate(response = NA_real_))
      fit <- tryCatch(inla(formula, data = combined, family = "gaussian",
                           control.predictor = list(compute = TRUE),
                           control.compute = list(dic = TRUE, waic = TRUE),
                           control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                           verbose = FALSE), error = function(e) NULL)
      if (!is.null(fit))
        pred <- fit$summary.fitted.values[(nrow(data_train)+1):nrow(combined), ]
    }
    if (is.null(fit) || is.null(pred)) {
      warning("INLA fit failed for model: ", name)
      return(list(name = name, fit_summary_fixed = NULL,
                  dic = NA_real_, waic = NA_real_,
                  test_truth = data_test$response,
                  test_pred_mean = rep(NA_real_, nrow(data_test)),
                  test_pred_sd = NA_real_,
                  test_pred_low = NA_real_, test_pred_high = NA_real_,
                  converged = FALSE))
    }
    list(name = name, fit_summary_fixed = fit$summary.fixed,
         dic = fit$dic$dic, waic = fit$waic$waic,
         test_truth = data_test$response,
         test_pred_mean = pred$mean, test_pred_sd = pred$sd,
         test_pred_low = pred$`0.025quant`,
         test_pred_high = pred$`0.975quant`,
         converged = TRUE)
  }
  
  results <- list()
  results$M1 <- fit_inla_test(formula_M1, "M1", "spde", panel_train_inla, panel_test_inla)
  results$M4 <- fit_inla_test(formula_M4, "M4", "car",  panel_train_inla, panel_test_inla)
  results$M5 <- fit_inla_test(formula_M5_simple, "M5", "none",
                              panel_train_inla, panel_test_inla)
  #  Coordinates for ML models  
  if (!("x" %in% colnames(panel_train_inla)))
    panel_train_inla$x <- coords[panel_train_inla$pixel_id, 1]
  if (!("y" %in% colnames(panel_train_inla)))
    panel_train_inla$y <- coords[panel_train_inla$pixel_id, 2]
  if (!("x" %in% colnames(panel_test_inla)))
    panel_test_inla$x <- coords[panel_test_inla$pixel_id, 1]
  if (!("y" %in% colnames(panel_test_inla)))
    panel_test_inla$y <- coords[panel_test_inla$pixel_id, 2]
  
  ml_feature_cols <- c(selected_covs, "x", "y", "Anaemia_lag", "time")
  #   M3 LightGBM  
  tr_fit <- panel_train_inla[panel_train_inla$year <= 2013, ]
  tr_val <- panel_train_inla[panel_train_inla$year == 2014, ]
  lgb_fit <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data   = lgb.Dataset(as.matrix(tr_fit[, ml_feature_cols]), label = tr_fit$response),
    valids = list(val = lgb.Dataset(as.matrix(tr_val[, ml_feature_cols]),
                                    label = tr_val$response)),
    nrounds = 2000, early_stopping_rounds = 50, verbose = -1)
  results$M3 <- list(
    name = "M3", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = predict(lgb_fit, as.matrix(panel_test_inla[, ml_feature_cols])),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    best_iter = lgb_fit$best_iter)
 #   M6 Random Forest  
  rf_fit <- ranger::ranger(response ~ .,
                           data = panel_train_inla[, c(ml_feature_cols, "response")],
                           num.trees = 500, mtry = floor(sqrt(length(ml_feature_cols))),
                           min.node.size = 5, seed = 123)
  results$M6 <- list(
    name = "M6", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = predict(rf_fit,
                             data = panel_test_inla[, ml_feature_cols])$predictions,
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_)
 #   M7 Elastic Net  
  enet_fit <- cv.glmnet(as.matrix(panel_train_inla[, ml_feature_cols]),
                        panel_train_inla$response, alpha = 0.5, nfolds = 5)
  results$M7 <- list(
    name = "M7", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = as.numeric(predict(enet_fit,
                                        newx = as.matrix(panel_test_inla[, ml_feature_cols]),
                                        s = "lambda.min")),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    lambda_min = enet_fit$lambda.min)
  #  M8 GAMM  
  train_gam <- panel[panel$year %in% years_train, ]
  test_gam  <- panel[panel$year %in% years_test, ]
  gam_formula <- as.formula(paste(
    "Anaemia ~ s(year, bs='tp') + te(x, y, year, d=c(2,1), bs=c('tp','tp')) +",
    paste(selected_covs, collapse = " + "), "+ Anaemia_lag"))
  gam_fit <- tryCatch(bam(gam_formula, data = train_gam, discrete = TRUE, nthreads = 4),
                      error = function(e) NULL)
  results$M8 <- list(
    name = "M8", dic = NA_real_, waic = NA_real_,
    test_truth = test_gam$Anaemia,
    test_pred_mean = if (!is.null(gam_fit)) predict(gam_fit, newdata = test_gam)
    else rep(NA_real_, nrow(test_gam)),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    converged = !is.null(gam_fit))
  #  M2 Stacking (M1, M3, M7, M8)  
  val_fit_years <- 2000:2013; val_year <- 2014
  panel_valfit <- panel_train_inla[panel_train_inla$year %in% val_fit_years, ]
  panel_val    <- panel_train_inla[panel_train_inla$year == val_year, ]
   # M1 validation
  A_vf <- inla.spde.make.A(mesh, loc = as.matrix(panel_valfit[, c("x","y")]))
  A_v  <- inla.spde.make.A(mesh, loc = as.matrix(panel_val[,  c("x","y")]))
  ec   <- c("Intercept", "Anaemia_lag",
            paste0(selected_covs, "_bin"), "year_id")
  s_vf <- inla.stack(data = list(response = panel_valfit$response), A = list(1, A_vf),
                     effects = list(panel_valfit[, ec], spatial = spde_index$spatial),
                     tag = "fit")
  s_v  <- inla.stack(data = list(response = rep(NA_real_, nrow(panel_val))),
                     A = list(1, A_v),
                     effects = list(panel_val[, ec], spatial = spde_index$spatial),
                     tag = "val")
  full_v <- inla.stack(s_vf, s_v)
  fit_v <- inla(formula_M1, data = inla.stack.data(full_v), family = "gaussian",
                control.predictor = list(A = inla.stack.A(full_v), compute = TRUE),
                control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                verbose = FALSE)
  val_M1 <- fit_v$summary.fitted.values[inla.stack.index(full_v, "val")$data, "mean"]
  # M3 validation
  lgb_val <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data = lgb.Dataset(as.matrix(panel_valfit[, ml_feature_cols]),
                       label = panel_valfit$response),
    nrounds = results$M3$best_iter, verbose = -1)
  val_M3 <- predict(lgb_val, as.matrix(panel_val[, ml_feature_cols]))
  # M7 validation
  enet_val <- cv.glmnet(as.matrix(panel_valfit[, ml_feature_cols]),
                        panel_valfit$response, alpha = 0.5, nfolds = 5)
  val_M7 <- as.numeric(predict(enet_val,
                               newx = as.matrix(panel_val[, ml_feature_cols]),
                               s = "lambda.min"))
  # M8 validation
  train_gam_v <- panel[panel$year %in% val_fit_years, ]
  test_gam_v  <- panel_val
  gam_fit_v <- tryCatch(bam(gam_formula, data = train_gam_v, discrete = TRUE, nthreads = 4),
                        error = function(e) NULL)
  val_M8 <- (if (!is.null(gam_fit_v)) predict(gam_fit_v, newdata = test_gam_v)
  else rep(NA_real_, nrow(test_gam_v)))
   # QP weights
  P <- cbind(M1 = val_M1, M3 = val_M3, M7 = val_M7, M8 = val_M8)
  y <- panel_val$response
  qp <- solve.QP(crossprod(P) + diag(1e-8, ncol(P)), crossprod(P, y),
                 cbind(rep(1, ncol(P)), diag(ncol(P))),
                 c(1, rep(0, ncol(P))), meq = 1)
  stack_weights <- setNames(qp$solution, colnames(P))
  cat("Stacking weights (M1, M3, M7, M8):",
      paste(round(stack_weights, 3), collapse = ", "), "\n")
  
  results$M2 <- list(
    name = "M2", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = stack_weights["M1"] * results$M1$test_pred_mean +
      stack_weights["M3"] * results$M3$test_pred_mean +
      stack_weights["M7"] * results$M7$test_pred_mean +
      stack_weights["M8"] * results$M8$test_pred_mean,
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    stack_weights = stack_weights)
  #   COMPARISON TABLE + BEST MODEL
  score_model <- function(r) {
    err <- r$test_pred_mean - r$test_truth
    data.frame(model = r$name,
               test_RMSE = sqrt(mean(err^2, na.rm = TRUE)),
               test_MAE  = mean(abs(err),   na.rm = TRUE),
               DIC  = r$dic, WAIC = r$waic,
               stringsAsFactors = FALSE)
  }
  
  all_models <- c("M1","M2","M3","M4","M5","M6","M7","M8")
  comparison_table <- bind_rows(lapply(results[all_models], score_model)) |>
    arrange(test_RMSE)
  print(comparison_table)
  
  best_model_name <- comparison_table$model[1]
  cat("\n[BEST MODEL]", best_model_name, "\n")
  
  best_info <- list(
    best_model_name  = best_model_name,
    best_formula     = if (best_model_name %in% names(model_formulas))
      model_formulas[[best_model_name]] else NULL,
    selected_covs    = selected_covs,
    stack_weights    = if (best_model_name == "M2") results$M2$stack_weights else NULL,
    comparison_table = comparison_table)
  #  ALL Anaemia FORECAST 2020-2030 (M2 stacking)
  # Same logic as the original forecast block:
  #   - M1 (INLA SPDE) refit on 2000-2019, year effects extrapolated with
  #     AR(1) φ from the fit, spatial effects projected on the mesh.
  #   - M3 (LightGBM) reused from Chunk 4.
  #   - M7 (Elastic Net) refit on 2000-2019.
  #   - M2 = weighted sum using stack_weights, with M8 weight forced to 0.
  #   - Recursive: each year's prediction becomes the next year's Anaemia_lag.
  #   - sigma_hat from M2 test residuals.
  # Results stored in forecast_rasters_Anaemia and uncertainty_rasters_Anaemia.
   feature_cols <- c(selected_covs, "x", "y", "Anaemia_lag", "time")
 #   sigma_hat from M2 test residuals  
  sigma_hat <- sd(results$M2$test_pred_mean - results$M2$test_truth, na.rm = TRUE)
  cat("sigma_hat from M2 test residuals =", round(sigma_hat, 6), "\n")
  #   Refit M1 on 2000-2019 (needed for AR(1) year-effect extrapolation)
  cat("\nRefitting M1 on full historical for year-effect extrapolation...\n")
  panel_full <- panel[panel$year %in% Anaemia_years_hist, ]
  for (v in selected_covs) {
    bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
    panel_full[[paste0(v, "_bin")]] <- vapply(panel_full[[v]],
                                              function(x) bv[which.min(abs(bv - x))], numeric(1))
  }
  panel_full$Intercept <- 1
  panel_full$response  <- panel_full$Anaemia
  panel_full$year_id   <- panel_full$year - min_year + 1
  
  rw2_terms_full <- paste(
    paste0("f(", selected_covs, "_bin, model='rw2', scale.model=TRUE, constr=TRUE)"),
    collapse = " + ")
  formula_M1_full <- as.formula(paste(
    "response ~ -1 + Intercept + Anaemia_lag +", rw2_terms_full,
    "+ f(spatial, model=spde) + f(year_id, model='ar1', values = 1:", n_year, ")"))
  
  A_full <- inla.spde.make.A(mesh, loc = as.matrix(panel_full[, c("x", "y")]))
  ec_full <- c("Intercept", "Anaemia_lag", paste0(selected_covs, "_bin"), "year_id")
  s_full <- inla.stack(
    data = list(response = panel_full$response),
    A    = list(1, A_full),
    effects = list(panel_full[, ec_full], spatial = spde_index$spatial),
    tag  = "full")
  fit_M1_full <- inla(formula_M1_full, data = inla.stack.data(s_full),
                      family = "gaussian",
                      control.predictor = list(A = inla.stack.A(s_full), compute = TRUE),
                      control.compute   = list(dic = FALSE, waic = FALSE),
                      control.inla      = list(strategy = "gaussian",
                                               int.strategy = "eb"),
                      verbose = FALSE)
  # Extract M1 components
  beta_M1 <- setNames(fit_M1_full$summary.fixed$mean,
                      rownames(fit_M1_full$summary.fixed))
  spatial_M1  <- fit_M1_full$summary.random$spatial$mean
  year_M1     <- fit_M1_full$summary.random$year_id$mean
  rw2_M1      <- setNames(lapply(selected_covs, function(v)
    fit_M1_full$summary.random[[paste0(v, "_bin")]]$mean),
    selected_covs)
 # AR(1) phi from hyperparameters
  hyper   <- fit_M1_full$summary.hyperpar
  rho_row <- grep("rho", rownames(hyper), ignore.case = TRUE)
  phi     <- if (length(rho_row)) hyper[rho_row[1], "mean"] else 0.9
  if (is.na(phi) || !length(phi)) phi <- 0.9
  # Extrapolate year effects
  last_yr_effect <- tail(year_M1, 1)
  year_effects_future <- numeric(length(forecast_years))
  for (i in seq_along(forecast_years)) {
    last_yr_effect <- phi * last_yr_effect
    year_effects_future[i] <- last_yr_effect
  }
  # Pixel spatial effect
  A_pred_all <- inla.spde.make.A(mesh, loc = coords)
  pixel_spatial_M1 <- as.vector(A_pred_all %*% spatial_M1)
  
  # RW2 lookup tables (bin value -> effect)
  rw2_lookup <- setNames(lapply(selected_covs, function(v) {
    bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
    setNames(rw2_M1[[v]][seq_along(bv)], bv)
  }), selected_covs)
   #  Refit M7 on 2000-2019  
  cat("Refitting M7 (Elastic Net) on full historical...\n")
  panel_full_ml <- panel[panel$year %in% Anaemia_years_hist, ]
  if (!("x" %in% colnames(panel_full_ml))) {
    panel_full_ml$x <- coords[panel_full_ml$pixel_id, 1]
    panel_full_ml$y <- coords[panel_full_ml$pixel_id, 2]
  }
  enet_full <- cv.glmnet(as.matrix(panel_full_ml[, ml_feature_cols]),
                         panel_full_ml$Anaemia, alpha = 0.5, nfolds = 5)
  #   Initial lag = observed 2019 Anaemia  
  lag_2019 <- panel[panel$year == 2019, c("pixel_id", "Anaemia")]
  current_lag <- rep(NA_real_, n_pix)
  current_lag[lag_2019$pixel_id] <- lag_2019$Anaemia
  if (anyNA(current_lag))
    current_lag[is.na(current_lag)] <- median(current_lag, na.rm = TRUE)
 #   Covariate reader (2026-2030 -> 2025)  
  read_cov_year <- function(nm, yr) {
    spec   <- covariate_defs[[nm]]
    src_yr <- if (yr <= 2025) yr else 2025
    if (spec$is_static)
      return(values(all_standardized[[spec$std_key]][[1]])[valid_cells])
    r   <- all_standardized[[spec$std_key]]
    yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
    idx <- match(src_yr, yrs)
    if (is.na(idx)) idx <- which.min(abs(yrs - src_yr))
    values(r[[idx]])[valid_cells]
  }
  # Bin helper (same discretisation as training)
  assign_bin <- function(x, breaks) {
    sapply(x, function(val) breaks[which.min(abs(breaks - val))])
  }
   #  Recursive forecast loop  
  forecast_rasters_Anaemia    <- list()
  uncertainty_rasters_Anaemia <- list()
  for (i in seq_along(forecast_years)) {
    yr <- forecast_years[i]
    cat("\nForecasting All Anaemia", yr, "\n")
  # Covariates
    cov_year <- list()
    for (v in selected_covs) cov_year[[v]] <- read_cov_year(v, yr)
  # Feature matrix for ML
    feat_mat <- cbind(
      x            = coords[, 1],
      y            = coords[, 2],
      Anaemia_lag   = current_lag,
      time         = yr - min_year)
    for (v in selected_covs) feat_mat <- cbind(feat_mat, setNames(cov_year[[v]], v))
    feat_mat <- feat_mat[, feature_cols, drop = FALSE]
 # M3 prediction
    pred_M3 <- predict(lgb_fit, as.matrix(feat_mat))
   # M7 prediction
    pred_M7 <- as.numeric(predict(enet_full,
                                  newx = as.matrix(feat_mat),
                                  s = "lambda.min"))
  # M1 prediction
    rw2_sum <- rep(0, n_pix)
    for (v in selected_covs) {
      bv   <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
      bins <- assign_bin(cov_year[[v]], bv)
      eff  <- as.numeric(rw2_lookup[[v]][as.character(bins)])
      eff[is.na(eff)] <- 0
      rw2_sum <- rw2_sum + eff
    }
    pred_M1 <- beta_M1["Intercept"] +
      beta_M1["Anaemia_lag"] * current_lag +
      rw2_sum +
      pixel_spatial_M1 +
      year_effects_future[i]
   # M2 ensemble
    pred_ensemble <- stack_weights["M1"] * pred_M1 +
      stack_weights["M3"] * pred_M3 +
      stack_weights["M7"] * pred_M7 +
      stack_weights["M8"] * 0
   # Mean raster
    r_mean <- template; values(r_mean) <- NA
    values(r_mean)[valid_cells] <- pred_ensemble
    names(r_mean) <- paste0("ETH_All_Anaemia_", yr)
    forecast_rasters_Anaemia[[as.character(yr)]] <- r_mean
   # Uncertainty rasters
    r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
    r_lower <- r_mean
    values(r_lower) <- values(r_mean) - 1.96 * sigma_hat
    r_upper <- r_mean
    values(r_upper) <- values(r_mean) + 1.96 * sigma_hat
    r_lower <- clamp(r_lower, lower = 0, values = TRUE)
    r_upper <- clamp(r_upper, lower = 0, values = TRUE)
    names(r_sd)    <- paste0("ETH_Anaemia_sd_",    yr)
    names(r_lower) <- paste0("ETH_Anaemia_lower_", yr)
    names(r_upper) <- paste0("ETH_Anaemia_upper_", yr)
    
    uncertainty_rasters_Anaemia[[as.character(yr)]] <- list(
      sd = r_sd, lower = r_lower, upper = r_upper)
    
    current_lag <- pred_ensemble
    
    rm(feat_mat, cov_year, r_mean, r_sd, r_lower, r_upper,
       pred_M1, pred_M3, pred_M7, pred_ensemble); gc()
  }
  
  cat("\nForecasts complete for", length(forecast_years), "years.\n")
  #   ALL Anaemia STANDARDISATION (transform + scale + cap)
 scaling_method <- "standard"
  scaling_suffix <- if (scaling_method == "standard") "standardized" else "minmax"
  skew_threshold <- 1.0
  cap_lower      <- -5
  cap_upper      <-  5
  cap_flag       <- TRUE
  years          <- 2000:2030
  
  scale_vector <- function(x, method, params) {
    if (method == "standard")    (x - params$mean) / params$sd
    else if (method == "minmax") (x - params$min) / (params$max - params$min)
    else stop("Unknown scaling method")
  }
  cap_vector <- function(x, lower, upper) {
    x[x < lower] <- lower; x[x > upper] <- upper; x
  }
 Anaemia_standardized <- list()
 for (yr in years) {
    
    #  Get the raster  
    r <- NULL
    if (yr %in% Anaemia_years_hist) {
      r <- Anaemia_stack[[match(yr, Anaemia_years_hist)]]
    } else if (exists("forecast_rasters_Anaemia") &&
               !is.null(forecast_rasters_Anaemia[[as.character(yr)]])) {
      r <- forecast_rasters_Anaemia[[as.character(yr)]]
    }
    if (is.null(r)) { warning("No raster for ", yr, " — skipping."); next }
    
    vals  <- values(r, mat = FALSE)
    valid <- !is.na(vals)
    if (!any(valid)) { warning("No valid pixels in ", yr, " — skipping."); next }
    orig_vals <- vals[valid]
 #  Skewness + transform 
    skew_val          <- skewness(orig_vals, na.rm = TRUE)
    transform_applied <- "none"
    if (abs(skew_val) > skew_threshold) {
      vals_trans        <- log1p(vals)
      transform_applied <- "log1p"
    } else {
      vals_trans <- vals
    }
    trans_vals <- vals_trans[valid]
 #   Fit scaler  
    if (scaling_method == "standard") {
      scale_params <- list(mean = mean(trans_vals, na.rm = TRUE),
                           sd   = sd(trans_vals,   na.rm = TRUE))
    } else {
      scale_params <- list(min = min(trans_vals, na.rm = TRUE),
                           max = max(trans_vals, na.rm = TRUE))
    }
    vals_scaled        <- vals_trans
    vals_scaled[valid] <- scale_vector(vals_trans[valid], scaling_method, scale_params)
  #   Cap  
    vals_capped        <- vals_scaled
    cap_applied        <- cap_flag
    if (cap_flag) {
      vals_capped[valid] <- cap_vector(vals_scaled[valid], cap_lower, cap_upper)
    }
 #  Store  
    r_out <- r
    values(r_out) <- vals_capped
    names(r_out)  <- paste0("ETH_All_Anaemia_", yr,
                            if (transform_applied != "none") "_log1p" else "",
                            "_", scaling_suffix,
                            if (cap_applied) "_capped" else "")
    Anaemia_standardized[[as.character(yr)]] <- r_out
   rm(r, r_out, vals, vals_trans, vals_scaled, vals_capped,
       trans_vals, orig_vals); gc()
  }
   cat("\nStandardised rasters for", length(Anaemia_standardized), "years.\n")
  #  SUMMARY (in memory)
Anaemia_summary <- bind_rows(lapply(names(Anaemia_standardized), function(yr) {
    r <- Anaemia_standardized[[yr]]
    v <- values(r)[valid_cells]
    v <- v[is.finite(v)]
    if (!length(v)) return(NULL)
    data.frame(year = as.integer(yr),
               mean = mean(v), sd = sd(v),
               min = min(v), max = max(v),
               n_valid = length(v))
  }))
   cat("\nPer-year standardised summary:\n")
  print(Anaemia_summary, row.names = FALSE)
   Anaemia_forecast_summary <- bind_rows(lapply(names(forecast_rasters_Anaemia), function(yr) {
    r <- forecast_rasters_Anaemia[[yr]]
    v <- values(r)[valid_cells]
    v <- v[is.finite(v)]
    if (!length(v)) return(NULL)
    data.frame(year = as.integer(yr),
               mean = mean(v), sd = sd(v),
               min = min(v), max = max(v))
  }))
  cat("\nForecast summary (mean / SD / min / max):\n")
  print(Anaemia_forecast_summary, row.names = FALSE)
  
  Anaemia_metadata <- list(
    variable             = "All Anaemia",
    description          = "Standardised All Anaemia covariate for Ethiopia, 2000-2030",
    source               = "GBD 5km resolution",
    historical_years     = Anaemia_years_hist,
    forecast_years       = forecast_years,
    training_years       = years_train,
    test_years           = years_test,
    selected_covariates  = selected_covs,
    vif_values           = vif_vals,
    dropped_by_correlation = dropped_for_corr,
    best_model           = best_model_name,
    comparison_table     = comparison_table,
    stack_weights        = as.list(stack_weights),
    sigma_hat            = sigma_hat,
    standardisation      = list(method    = scaling_method,
                                transform = "per-year skewness",
                                skew_threshold = skew_threshold,
                                cap_applied = cap_flag,
                                cap_lower = cap_lower,
                                cap_upper = cap_upper),
    summary              = Anaemia_summary,
    forecast_summary     = Anaemia_forecast_summary)
   #  FINAL STATE
  cat("\n=== ALL Anaemia PIPELINE COMPLETE ===\n")
  cat("Objects in memory:\n")
  cat("  panel                  :", nrow(panel),            "rows\n")
  cat("  panel_train_inla       :", nrow(panel_train_inla), "rows\n")
  cat("  panel_test_inla        :", nrow(panel_test_inla),  "rows\n")
  cat("  results (M1..M8)       :", length(results),        "models\n")
  cat("  comparison_table       :", nrow(comparison_table), "rows\n")
  cat("  best_model_name        :", best_model_name,        "\n")
  cat("  selected_covs          :", paste(selected_covs, collapse = ", "), "\n")
  cat("  stack_weights          :",
      paste(names(stack_weights), round(stack_weights, 3), collapse = ", "), "\n")
  cat("  sigma_hat              :", round(sigma_hat, 6), "\n")
  cat("  mesh / spde / spde_index / graph / pixel_to_car : available\n")
  cat("  lgb_fit, rf_fit, enet_fit, enet_full, gam_fit   : available\n")
  cat("  fit_M1_full            : M1 refit for forecast\n")
  cat("  forecast_rasters_Anaemia    :", length(forecast_rasters_Anaemia),   "SpatRasters\n")
  cat("  uncertainty_rasters_Anaemia :", length(uncertainty_rasters_Anaemia),"entries\n")
  cat("  Anaemia_standardized        :", length(Anaemia_standardized),      "SpatRasters\n")
  cat("  Anaemia_summary             :", nrow(Anaemia_summary),             "rows\n")
  cat("  Anaemia_forecast_summary    :", nrow(Anaemia_forecast_summary),    "rows\n")
  cat("  Anaemia_metadata            : 1 named list\n")
 
  
  #----   7.  Stunting  ----
  #  STUNTING SETUP
  # Fixes:
  #   1. Portable path via data_root.
  #   2. find_year_file matches ETH_stunting_YYYY[_suffix].tif.
  #   3. get_cov_vals uses seq_along(valid_cells).
  #   4. `severe_Anaemia` key removed (not in all_standardized).
  #   5. `malaria` -> `pfpr`.
  stunting_dir <- file.path(cfg$gbd_root, "stunting")
  
  if (!exists("all_standardized") || length(all_standardized) == 0)
    stop("`all_standardized` not found.", call. = FALSE)
  if (!dir.exists(stunting_dir))
    stop("`stunting_dir` does not exist: ", stunting_dir, call. = FALSE)
  stunting_prefix <- "ETH_stunting_"
  find_year_file <- function(prefix, year, dir) {
    pat <- paste0("^ETH_", prefix, "_", year, "[^/]*\\.tif$")
    hits <- list.files(dir, pattern = pat, full.names = TRUE, ignore.case = TRUE)
    if (!length(hits)) return(NA_character_)
    sort(hits)[1]
  }
  avail_years <- sort(unique(
    as.numeric(sub(".*_(\\d{4})[^/]*\\.tif$", "\\1",
                   list.files(stunting_dir, pattern = "stunting",
                              ignore.case = TRUE)))
  ))
  avail_years <- avail_years[!is.na(avail_years) & avail_years <= 2019]
  if (!length(avail_years))
    stop("No historical stunting files found (<= 2019).", call. = FALSE)
  stunting_years_hist <- avail_years
  years_train         <- intersect(stunting_years_hist, 2000:2014)
  years_test          <- intersect(stunting_years_hist, 2015:2019)
  years_all           <- stunting_years_hist
  forecast_years      <- 2020:2030
  min_year            <- min(stunting_years_hist)
  n_bins              <- 30
  set.seed(20260829)
  covariate_defs <- list(
    chirps   = list(std_key = "rainfall",             is_static = FALSE),
    precip   = list(std_key = "total_precipitation",  is_static = FALSE),
    spi3     = list(std_key = "spi3",                 is_static = FALSE),
    t2m      = list(std_key = "temperature_2m",       is_static = FALSE),
    educ     = list(std_key = "educ",                 is_static = FALSE),
    wash     = list(std_key = "wash",                 is_static = FALSE),
    water    = list(std_key = "water",                is_static = FALSE),
    ntl      = list(std_key = "ntl",                  is_static = FALSE),
    built    = list(std_key = "built",                is_static = FALSE),
    ndvi     = list(std_key = "ndvi",                 is_static = FALSE),
    swl1     = list(std_key = "soil_water_1",         is_static = FALSE),
    elev     = list(std_key = "elevation",            is_static = TRUE),
    diarrhea  = list(std_key = "diarrhea",              is_static = FALSE),
    malaria  = list(std_key = "pfpr",                 is_static = FALSE)
  )
  
  present_keys <- names(all_standardized)
  missing_keys <- character(0)
  for (nm in names(covariate_defs))
    if (!covariate_defs[[nm]]$std_key %in% present_keys)
      missing_keys <- c(missing_keys, covariate_defs[[nm]]$std_key)
  if (length(missing_keys))
    stop("Missing from `all_standardized`: ",
         paste(unique(missing_keys), collapse = ", "), call. = FALSE)
  
  stunting_files <- vapply(stunting_years_hist,
                           function(y) find_year_file("stunting", y, stunting_dir),
                           character(1))
  missing_stunting <- stunting_years_hist[is.na(stunting_files)]
  if (length(missing_stunting))
    stop("Missing Stunting rasters for years: ",
         paste(missing_stunting, collapse = ", "),
         " in ", stunting_dir, call. = FALSE)
  
  stunting_stack <- rast(stunting_files)
  template       <- stunting_stack[[1]]
  valid_cells    <- which(!is.na(values(template)))
  coords         <- xyFromCell(template, valid_cells)
  n_pix          <- length(valid_cells)
  stunting_vals  <- values(stunting_stack)[valid_cells, , drop = FALSE]
  
  get_cov_vals <- function(r, wanted) {
    yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
    idx <- match(wanted, yrs)
    if (any(is.na(idx)))
      stop("Missing years: ",
           paste(wanted[is.na(idx)], collapse = ", "), call. = FALSE)
    values(r[[idx]])[seq_along(valid_cells), , drop = FALSE]
  }
  
  cov_vals <- list(); cov_is_static <- list()
  for (nm in names(covariate_defs)) {
    spec <- covariate_defs[[nm]]
    r    <- all_standardized[[spec$std_key]]
    if (spec$is_static) {
      cov_vals[[nm]]      <- values(r[[1]])[valid_cells]
      cov_is_static[[nm]] <- TRUE
    } else {
      cov_vals[[nm]]      <- get_cov_vals(r, stunting_years_hist)
      cov_is_static[[nm]] <- FALSE
    }
  }
   #  STUNTING HISTORICAL PANEL + VIF + CORRELATION
  # Uses stunting_stack / stunting_vals / cov_vals from Chunk 76.
  # No re-loading of the target.
  #  Panel  
  panel_list <- vector("list", length(stunting_years_hist))
  for (i in seq_along(stunting_years_hist)) {
    d <- data.frame(pixel_id = seq_len(n_pix),
                    x = coords[, 1], y = coords[, 2],
                    year = stunting_years_hist[i],
                    stunting = stunting_vals[, i])
    for (nm in names(cov_vals))
      d[[nm]] <- if (cov_is_static[[nm]]) cov_vals[[nm]] else cov_vals[[nm]][, i]
    panel_list[[i]] <- d
  }
  panel <- bind_rows(panel_list) |> filter(!is.na(stunting))
  for (nm in names(cov_vals)) panel <- panel[!is.na(panel[[nm]]), ]
  
  panel <- panel |>
    group_by(pixel_id) |> arrange(year, .by_group = TRUE) |>
    mutate(stunting_lag = dplyr::lag(stunting)) |> ungroup() |>
    filter(!is.na(stunting_lag))
  panel$year_id <- match(panel$year, sort(unique(panel$year)))
  panel$time    <- panel$year - min(stunting_years_hist)
  
  cat("Panel rows:", nrow(panel), "\n")
  
  #  VIF (single year 2010) 
  cat("\n--- VIF selection ---\n")
  all_cov_names <- names(covariate_defs)
  vif_data <- panel[panel$year == 2010, all_cov_names, drop = FALSE] |> na.omit()
  if (nrow(vif_data) > 10000)
    vif_data <- vif_data[sample.int(nrow(vif_data), 10000), , drop = FALSE] 
  vif_model <- lm(scale(vif_data[[1]]) ~ ., data = vif_data)
  vif_vals  <- car::vif(vif_model)
  selected_covs <- names(vif_vals)[vif_vals <= 10]
  #   Correlation pruning  
  cat("\n--- Correlation selection ---\n")
  cor_matrix <- cor(vif_data, use = "pairwise.complete.obs")
  high_pairs <- which(abs(cor_matrix) > 0.8 & abs(cor_matrix) < 1, arr.ind = TRUE)
  dropped_for_corr <- character(0)
  if (nrow(high_pairs)) {
    for (i in seq_len(nrow(high_pairs))) {
      r1 <- rownames(cor_matrix)[high_pairs[i, 1]]
      r2 <- colnames(cor_matrix)[high_pairs[i, 2]]
      if (r1 < r2 && r1 %in% selected_covs && r2 %in% selected_covs) {
        drop <- if (vif_vals[r1] >= vif_vals[r2]) r1 else r2
        dropped_for_corr <- union(dropped_for_corr, drop)
      }
    }
    selected_covs <- setdiff(selected_covs, dropped_for_corr)
  }
  cat(sprintf("\n[SELECTION] Final (%d): %s\n",
              length(selected_covs), paste(selected_covs, collapse = ", ")))
 #  SPLIT, BINNING, MESH, CAR GRAPH, FORMULAS
  panel_train_inla <- panel[panel$year %in% years_train, ]
  panel_test_inla  <- panel[panel$year %in% years_test, ]
  
  for (v in selected_covs) {
    panel_train_inla[[paste0(v, "_bin")]] <-
      inla.group(panel_train_inla[[v]], n = n_bins, method = "quantile")
    bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
    panel_test_inla[[paste0(v, "_bin")]] <- vapply(
      panel_test_inla[[v]], function(x) bv[which.min(abs(bv - x))], numeric(1))
  }
  panel_train_inla$Intercept <- 1
  panel_test_inla$Intercept  <- 1
  panel_train_inla$response  <- panel_train_inla$stunting
  panel_test_inla$response   <- panel_test_inla$stunting
  cat("Train rows:", nrow(panel_train_inla),
      "| Test rows:", nrow(panel_test_inla), "\n")
 #   SPDE mesh  
  set.seed(123)
  coords_mesh <- as.matrix(unique(panel[, c("x", "y")]))
  if (nrow(coords_mesh) > 3000L)
    coords_mesh <- coords_mesh[sample.int(nrow(coords_mesh), 3000L), ]
  mesh <- fm_mesh_2d_inla(loc = coords_mesh,
                          max.edge = c(120000, 300000),
                          cutoff = 30000, offset = c(200000, 400000))
  spde <- inla.spde2.pcmatern(mesh, alpha = 2,
                              prior.range = c(100000, 0.5),
                              prior.sigma = c(1, 0.01), constr = TRUE)
  spde_index <- inla.spde.make.index("spatial", n.spde = spde$n.spde)
  cat("Mesh nodes:", mesh$n, "\n")
  #   CAR graph  
  set.seed(123)
  coords_car <- as.matrix(unique(panel[, c("x", "y")]))
  if (nrow(coords_car) > 3000L)
    coords_car <- coords_car[sample.int(nrow(coords_car), 3000L), ]
  nb         <- spdep::dnearneigh(coords_car, d1 = 0, d2 = 50000)
  adj_matrix <- spdep::nb2mat(nb, style = "B", zero.policy = TRUE)
  graph      <- Matrix::Matrix(adj_matrix, sparse = TRUE)
  
  car_coords_df <- as.data.frame(coords_car)
  colnames(car_coords_df) <- c("x", "y")
  car_coords_df$graph_index <- seq_len(nrow(car_coords_df))
  pixel_coords <- panel[, c("pixel_id", "x", "y")] |> distinct()
  pixel_to_car <- left_join(pixel_coords, car_coords_df, by = c("x", "y")) |>
    filter(!is.na(graph_index))
  cat("CAR graph nodes:", nrow(graph), "\n")
  #   Formulas  
  rw2_terms <- paste(
    paste0("f(", selected_covs, "_bin, model='rw2', scale.model=TRUE, constr=TRUE)"),
    collapse = " + ")
  n_year <- length(stunting_years_hist)
  
  panel_train_inla <- left_join(panel_train_inla, pixel_to_car, by = "pixel_id")
  panel_test_inla  <- left_join(panel_test_inla,  pixel_to_car, by = "pixel_id")
  
  formula_M1 <- as.formula(paste(
    "response ~ -1 + Intercept + stunting_lag +", rw2_terms,
    "+ f(spatial, model=spde) + f(year_id, model='ar1', values = 1:", n_year, ")"))
  
  formula_M4 <- as.formula(paste(
    "response ~ -1 + Intercept + stunting_lag +", rw2_terms,
    "+ f(graph_index, model='bym2', graph=graph, constr=TRUE, scale.model=TRUE)",
    "+ f(year_id, model='ar1', values = 1:", n_year, ")"))
  
  formula_M5_simple <- as.formula(paste(
    "response ~ -1 + Intercept + stunting_lag + time +",
    paste(selected_covs, collapse = " + ")))
  
  model_formulas <- list(M1 = formula_M1, M4 = formula_M4, M5 = formula_M5_simple)
 
  #   FIT ALL 8 MODELS (M1..M8)
  #   INLA helper  
  fit_inla_test <- function(formula, name, spatial_type = "none",
                            data_train, data_test) {
    fit <- NULL; pred <- NULL
    if (spatial_type == "spde") {
      A_tr <- inla.spde.make.A(mesh, loc = coords[data_train$pixel_id, , drop = FALSE])
      A_te <- inla.spde.make.A(mesh, loc = coords[data_test$pixel_id,  , drop = FALSE])
      ec   <- c("Intercept", "stunting_lag",
                paste0(selected_covs, "_bin"), "year_id")
      s_tr <- inla.stack(data = list(response = data_train$response), A = list(1, A_tr),
                         effects = list(data_train[, ec], spatial = spde_index$spatial),
                         tag = "train")
      s_te <- inla.stack(data = list(response = rep(NA_real_, nrow(data_test))),
                         A = list(1, A_te),
                         effects = list(data_test[, ec], spatial = spde_index$spatial),
                         tag = "test")
      full <- inla.stack(s_tr, s_te)
      fit <- tryCatch(inla(formula, data = inla.stack.data(full), family = "gaussian",
                           control.predictor = list(A = inla.stack.A(full), compute = TRUE),
                           control.compute = list(dic = TRUE, waic = TRUE),
                           control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                           verbose = FALSE), error = function(e) NULL)
      if (!is.null(fit))
        pred <- fit$summary.fitted.values[inla.stack.index(full, "test")$data, ]
    } else {
      combined <- bind_rows(data_train, data_test |> mutate(response = NA_real_))
      fit <- tryCatch(inla(formula, data = combined, family = "gaussian",
                           control.predictor = list(compute = TRUE),
                           control.compute = list(dic = TRUE, waic = TRUE),
                           control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                           verbose = FALSE), error = function(e) NULL)
      if (!is.null(fit))
        pred <- fit$summary.fitted.values[(nrow(data_train)+1):nrow(combined), ]
    }
    if (is.null(fit) || is.null(pred)) {
      warning("INLA fit failed for model: ", name)
      return(list(name = name, fit_summary_fixed = NULL,
                  dic = NA_real_, waic = NA_real_,
                  test_truth = data_test$response,
                  test_pred_mean = rep(NA_real_, nrow(data_test)),
                  test_pred_sd = NA_real_,
                  test_pred_low = NA_real_, test_pred_high = NA_real_,
                  converged = FALSE))
    }
    list(name = name, fit_summary_fixed = fit$summary.fixed,
         dic = fit$dic$dic, waic = fit$waic$waic,
         test_truth = data_test$response,
         test_pred_mean = pred$mean, test_pred_sd = pred$sd,
         test_pred_low = pred$`0.025quant`,
         test_pred_high = pred$`0.975quant`,
         converged = TRUE)
  }
  
  results <- list()
  results$M1 <- fit_inla_test(formula_M1, "M1", "spde", panel_train_inla, panel_test_inla)
  results$M4 <- fit_inla_test(formula_M4, "M4", "car",  panel_train_inla, panel_test_inla)
  results$M5 <- fit_inla_test(formula_M5_simple, "M5", "none",
                              panel_train_inla, panel_test_inla)
   #   Coordinates for ML models  
  if (!("x" %in% colnames(panel_train_inla)))
    panel_train_inla$x <- coords[panel_train_inla$pixel_id, 1]
  if (!("y" %in% colnames(panel_train_inla)))
    panel_train_inla$y <- coords[panel_train_inla$pixel_id, 2]
  if (!("x" %in% colnames(panel_test_inla)))
    panel_test_inla$x <- coords[panel_test_inla$pixel_id, 1]
  if (!("y" %in% colnames(panel_test_inla)))
    panel_test_inla$y <- coords[panel_test_inla$pixel_id, 2]
  
  ml_feature_cols <- c(selected_covs, "x", "y", "stunting_lag", "time")
  #   M3 LightGBM  
  tr_fit <- panel_train_inla[panel_train_inla$year <= 2013, ]
  tr_val <- panel_train_inla[panel_train_inla$year == 2014, ]
  lgb_fit <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data   = lgb.Dataset(as.matrix(tr_fit[, ml_feature_cols]), label = tr_fit$response),
    valids = list(val = lgb.Dataset(as.matrix(tr_val[, ml_feature_cols]),
                                    label = tr_val$response)),
    nrounds = 2000, early_stopping_rounds = 50, verbose = -1)
  results$M3 <- list(
    name = "M3", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = predict(lgb_fit, as.matrix(panel_test_inla[, ml_feature_cols])),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    best_iter = lgb_fit$best_iter)
  #  M6 Random Forest  
  rf_fit <- ranger::ranger(response ~ .,
                           data = panel_train_inla[, c(ml_feature_cols, "response")],
                           num.trees = 500, mtry = floor(sqrt(length(ml_feature_cols))),
                           min.node.size = 5, seed = 123)
  results$M6 <- list(
    name = "M6", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = predict(rf_fit,
                             data = panel_test_inla[, ml_feature_cols])$predictions,
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_)
  #   M7 Elastic Net  
  enet_fit <- cv.glmnet(as.matrix(panel_train_inla[, ml_feature_cols]),
                        panel_train_inla$response, alpha = 0.5, nfolds = 5)
  results$M7 <- list(
    name = "M7", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = as.numeric(predict(enet_fit,
                                        newx = as.matrix(panel_test_inla[, ml_feature_cols]),
                                        s = "lambda.min")),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    lambda_min = enet_fit$lambda.min)
 #   M8 GAMM  
  train_gam <- panel[panel$year %in% years_train, ]
  test_gam  <- panel[panel$year %in% years_test, ]
  gam_formula <- as.formula(paste(
    "stunting ~ s(year, bs='tp') + te(x, y, year, d=c(2,1), bs=c('tp','tp')) +",
    paste(selected_covs, collapse = " + "), "+ stunting_lag"))
  gam_fit <- tryCatch(bam(gam_formula, data = train_gam, discrete = TRUE, nthreads = 4),
                      error = function(e) NULL)
  results$M8 <- list(
    name = "M8", dic = NA_real_, waic = NA_real_,
    test_truth = test_gam$stunting,
    test_pred_mean = if (!is.null(gam_fit)) predict(gam_fit, newdata = test_gam)
    else rep(NA_real_, nrow(test_gam)),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    converged = !is.null(gam_fit))
  #   M2 Stacking (M1, M3, M7, M8)  
  val_fit_years <- 2000:2013; val_year <- 2014
  panel_valfit <- panel_train_inla[panel_train_inla$year %in% val_fit_years, ]
  panel_val    <- panel_train_inla[panel_train_inla$year == val_year, ]
 # M1 validation
  A_vf <- inla.spde.make.A(mesh, loc = as.matrix(panel_valfit[, c("x","y")]))
  A_v  <- inla.spde.make.A(mesh, loc = as.matrix(panel_val[,  c("x","y")]))
  ec   <- c("Intercept", "stunting_lag",
            paste0(selected_covs, "_bin"), "year_id")
  s_vf <- inla.stack(data = list(response = panel_valfit$response), A = list(1, A_vf),
                     effects = list(panel_valfit[, ec], spatial = spde_index$spatial),
                     tag = "fit")
  s_v  <- inla.stack(data = list(response = rep(NA_real_, nrow(panel_val))),
                     A = list(1, A_v),
                     effects = list(panel_val[, ec], spatial = spde_index$spatial),
                     tag = "val")
  full_v <- inla.stack(s_vf, s_v)
  fit_v <- inla(formula_M1, data = inla.stack.data(full_v), family = "gaussian",
                control.predictor = list(A = inla.stack.A(full_v), compute = TRUE),
                control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                verbose = FALSE)
  val_M1 <- fit_v$summary.fitted.values[inla.stack.index(full_v, "val")$data, "mean"]
 # M3 validation
  lgb_val <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data = lgb.Dataset(as.matrix(panel_valfit[, ml_feature_cols]),
                       label = panel_valfit$response),
    nrounds = results$M3$best_iter, verbose = -1)
  val_M3 <- predict(lgb_val, as.matrix(panel_val[, ml_feature_cols]))
 # M7 validation
  enet_val <- cv.glmnet(as.matrix(panel_valfit[, ml_feature_cols]),
                        panel_valfit$response, alpha = 0.5, nfolds = 5)
  val_M7 <- as.numeric(predict(enet_val,
                               newx = as.matrix(panel_val[, ml_feature_cols]),
                               s = "lambda.min"))
 # M8 validation
  train_gam_v <- panel[panel$year %in% val_fit_years, ]
  test_gam_v  <- panel_val
  gam_fit_v <- tryCatch(bam(gam_formula, data = train_gam_v, discrete = TRUE, nthreads = 4),
                        error = function(e) NULL)
  val_M8 <- (if (!is.null(gam_fit_v)) predict(gam_fit_v, newdata = test_gam_v)
  else rep(NA_real_, nrow(test_gam_v)))
 # QP weights
  P <- cbind(M1 = val_M1, M3 = val_M3, M7 = val_M7, M8 = val_M8)
  y <- panel_val$response
  qp <- solve.QP(crossprod(P) + diag(1e-8, ncol(P)), crossprod(P, y),
                 cbind(rep(1, ncol(P)), diag(ncol(P))),
                 c(1, rep(0, ncol(P))), meq = 1)
  stack_weights <- setNames(qp$solution, colnames(P))
  cat("Stacking weights (M1, M3, M7, M8):",
      paste(round(stack_weights, 3), collapse = ", "), "\n")
  
  results$M2 <- list(
    name = "M2", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = stack_weights["M1"] * results$M1$test_pred_mean +
      stack_weights["M3"] * results$M3$test_pred_mean +
      stack_weights["M7"] * results$M7$test_pred_mean +
      stack_weights["M8"] * results$M8$test_pred_mean,
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    stack_weights = stack_weights)
   #  COMPARISON TABLE + BEST MODEL
  score_model <- function(r) {
    err <- r$test_pred_mean - r$test_truth
    data.frame(model = r$name,
               test_RMSE = sqrt(mean(err^2, na.rm = TRUE)),
               test_MAE  = mean(abs(err),   na.rm = TRUE),
               DIC  = r$dic, WAIC = r$waic,
               stringsAsFactors = FALSE)
  }
  
  all_models <- c("M1","M2","M3","M4","M5","M6","M7","M8")
  comparison_table <- bind_rows(lapply(results[all_models], score_model)) |>
    arrange(test_RMSE)
  print(comparison_table)
  
  best_model_name <- comparison_table$model[1]
  cat("\n[BEST MODEL]", best_model_name, "\n")
  
  best_info <- list(
    best_model_name  = best_model_name,
    best_formula     = if (best_model_name %in% names(model_formulas))
      model_formulas[[best_model_name]] else NULL,
    selected_covs    = selected_covs,
    stack_weights    = if (best_model_name == "M2") results$M2$stack_weights else NULL,
    comparison_table = comparison_table)
 #   STUNTING FORECAST 2020-2030 (M2 stacking)
  # Same logic as the original forecast block:
  #   - M1 (INLA SPDE): refit on 2000-2019 with year_id values extended
  #     to cover 2000-2030; AR(1) handles future years.
  #   - M3 (LightGBM): refit on 2000-2019.
  #   - M7 (Elastic Net): refit on 2000-2019.
  #   - M2 = weighted sum of M1 + M3 + M7 with fixed weights.
  #   - Recursive: each year's prediction becomes next year's stunting_lag.
  #   - sigma_hat from M2 test residuals.
  #   - Clamp to >= 0, load and cache uncertainty rasters in memory.
  
  feature_cols <- c(selected_covs, "x", "y", "stunting_lag", "time")
 #   sigma_hat from M2 test residuals  
  sigma_hat <- sd(results$M2$test_pred_mean - results$M2$test_truth, na.rm = TRUE)
  cat("sigma_hat from M2 test residuals =", round(sigma_hat, 6), "\n")
 #   Build panel_full for refitting (2000-2019)  
  panel_full <- panel[panel$year %in% stunting_years_hist, ]
  for (v in selected_covs) {
    bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
    panel_full[[paste0(v, "_bin")]] <- vapply(panel_full[[v]],
                                              function(x) bv[which.min(abs(bv - x))], numeric(1))
  }
  panel_full$Intercept <- 1
  panel_full$response  <- panel_full$stunting
  panel_full$year_id   <- panel_full$year - min_year + 1
  #  Refit M1 (INLA) with extended year_id  
  n_total_years <- length(stunting_years_hist) + length(forecast_years)
  formula_M1_full <- as.formula(paste(
    "response ~ -1 + Intercept + stunting_lag +", rw2_terms,
    "+ f(spatial, model=spde) + f(year_id, model='ar1', values = 1:", n_total_years, ")"))
  
  A_full <- inla.spde.make.A(mesh, loc = as.matrix(panel_full[, c("x", "y")]))
  ec_full <- c("Intercept", "stunting_lag",
               paste0(selected_covs, "_bin"), "year_id")
  s_full <- inla.stack(
    data = list(response = panel_full$response),
    A    = list(1, A_full),
    effects = list(panel_full[, ec_full], spatial = spde_index$spatial),
    tag  = "full")
  
  fit_M1_full <- inla(formula_M1_full,
                      data = inla.stack.data(s_full), family = "gaussian",
                      control.predictor = list(A = inla.stack.A(s_full), compute = TRUE),
                      control.compute   = list(dic = FALSE, waic = FALSE),
                      control.inla      = list(strategy = "gaussian",
                                               int.strategy = "eb"),
                      verbose = FALSE)
  #  Refit M3 (LightGBM) on 2000-2019  
  lgb_final <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data   = lgb.Dataset(as.matrix(panel_full[, feature_cols]),
                         label = panel_full$response),
    nrounds = results$M3$best_iter %||% 1000,
    verbose = -1)
 #  Refit M7 (Elastic Net) on 2000-2019  
  if (!("x" %in% colnames(panel_full)))
    panel_full$x <- coords[panel_full$pixel_id, 1]
  if (!("y" %in% colnames(panel_full)))
    panel_full$y <- coords[panel_full$pixel_id, 2]
  enet_final <- cv.glmnet(as.matrix(panel_full[, feature_cols]),
                          panel_full$response, alpha = 0.5, nfolds = 5)
  #  Recursive forecast loop  
  read_cov_year <- function(nm, yr) {
    spec   <- covariate_defs[[nm]]
    src_yr <- if (yr <= 2025) yr else 2025
    if (spec$is_static)
      return(values(all_standardized[[spec$std_key]][[1]])[valid_cells])
    r   <- all_standardized[[spec$std_key]]
    yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
    idx <- match(src_yr, yrs)
    if (is.na(idx)) idx <- which.min(abs(yrs - src_yr))
    values(r[[idx]])[valid_cells]
  }
  
  assign_bin <- function(x, breaks) {
    sapply(x, function(val) breaks[which.min(abs(breaks - val))])
  }
 # Initial lag = observed 2019
  lag_2019 <- panel[panel$year == 2019, c("pixel_id", "stunting")]
  current_lag <- rep(NA_real_, n_pix)
  current_lag[lag_2019$pixel_id] <- lag_2019$stunting
  if (anyNA(current_lag))
    current_lag[is.na(current_lag)] <- median(current_lag, na.rm = TRUE)
  
  forecast_rasters_stunting    <- list()
  uncertainty_rasters_stunting <- list()
  
  for (i in seq_along(forecast_years)) {
    yr <- forecast_years[i]
    cat("\nForecasting Stunting", yr, "\n")
    # Covariate values
    cov_year <- list()
    for (v in selected_covs) cov_year[[v]] <- read_cov_year(v, yr)
  # Feature matrix
    feat_mat <- cbind(
      x            = coords[, 1],
      y            = coords[, 2],
      stunting_lag = current_lag,
      time         = yr - min_year)
    for (v in selected_covs) feat_mat <- cbind(feat_mat, setNames(cov_year[[v]], v))
    feat_mat <- feat_mat[, feature_cols, drop = FALSE]
  # M3 prediction
    pred_M3 <- predict(lgb_final, as.matrix(feat_mat))
  # M7 prediction
    pred_M7 <- as.numeric(predict(enet_final,
                                  newx = as.matrix(feat_mat),
                                  s = "lambda.min"))
   # M1 prediction via INLA -- rebuild full stack with the future year
    df_future <- data.frame(
      Intercept    = 1,
      stunting_lag = current_lag,
      year_id      = length(stunting_years_hist) + i,
      response     = NA_real_)
    for (v in selected_covs) {
      bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
      df_future[[paste0(v, "_bin")]] <- assign_bin(cov_year[[v]], bv)
    }
    
    A_future <- inla.spde.make.A(mesh, loc = coords)
    s_future <- inla.stack(
      data = list(response = rep(NA_real_, n_pix)),
      A    = list(1, A_future),
      effects = list(df_future[, ec_full], spatial = spde_index$spatial),
      tag  = "future")
    full_stack <- inla.stack(s_full, s_future)
    pred_inla <- inla(
      formula_M1_full,
      data = inla.stack.data(full_stack), family = "gaussian",
      control.predictor = list(A = inla.stack.A(full_stack), compute = TRUE),
      control.mode      = list(theta = fit_M1_full$mode$theta, restart = FALSE),
      control.inla       = list(strategy = "gaussian", int.strategy = "eb"),
      verbose = FALSE)
    pred_M1 <- pred_inla$summary.fitted.values[
      inla.stack.index(full_stack, "future")$data, "mean"]
    rm(pred_inla, full_stack, s_future, A_future, df_future); gc()
 # Ensemble
    pred_ensemble <- stack_weights["M1"] * pred_M1 +
      stack_weights["M3"] * pred_M3 +
      stack_weights["M7"] * pred_M7 +
      stack_weights["M8"] * 0
  # Mean raster
    r_mean <- template; values(r_mean) <- NA
    values(r_mean)[valid_cells] <- pred_ensemble
    names(r_mean) <- paste0("ETH_stunting_", yr)
    forecast_rasters_stunting[[as.character(yr)]] <- r_mean
 # Uncertainty rasters
    r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
    r_lower <- r_mean
    values(r_lower) <- values(r_mean) - 1.96 * sigma_hat
    r_upper <- r_mean
    values(r_upper) <- values(r_mean) + 1.96 * sigma_hat
    r_lower <- clamp(r_lower, lower = 0, values = TRUE)
    r_upper <- clamp(r_upper, lower = 0, values = TRUE)
    names(r_sd)    <- paste0("ETH_stunting_sd_",    yr)
    names(r_lower) <- paste0("ETH_stunting_lower_", yr)
    names(r_upper) <- paste0("ETH_stunting_upper_", yr)
    
    uncertainty_rasters_stunting[[as.character(yr)]] <- list(
      sd = r_sd, lower = r_lower, upper = r_upper)
    
    current_lag <- pred_ensemble
    rm(feat_mat, cov_year, r_mean, r_sd, r_lower, r_upper,
       pred_M1, pred_M3, pred_M7, pred_ensemble); gc()
  }
  
  cat("\nForecasts complete for", length(forecast_years), "years.\n")
   #  STUNTING STANDARDISATION
  scaling_method <- "standard"
  scaling_suffix <- if (scaling_method == "standard") "standardized" else "minmax"
  skew_threshold <- 1.0
  cap_lower      <- -5
  cap_upper      <-  5
  cap_flag       <- TRUE
  years          <- 2000:2030
  
  scale_vector <- function(x, method, params) {
    if (method == "standard")    (x - params$mean) / params$sd
    else if (method == "minmax") (x - params$min) / (params$max - params$min)
    else stop("Unknown scaling method")
  }
  cap_vector <- function(x, lower, upper) {
    x[x < lower] <- lower; x[x > upper] <- upper; x
  }
 stunting_standardized <- list()
  
  for (yr in years) {
    r <- NULL
    if (yr %in% stunting_years_hist) {
      r <- stunting_stack[[match(yr, stunting_years_hist)]]
    } else if (exists("forecast_rasters_stunting") &&
               !is.null(forecast_rasters_stunting[[as.character(yr)]])) {
      r <- forecast_rasters_stunting[[as.character(yr)]]
    }
    if (is.null(r)) { warning("No raster for ", yr, " — skipping."); next }
    
    vals  <- values(r, mat = FALSE)
    valid <- !is.na(vals)
    if (!any(valid)) { warning("No valid pixels in ", yr, " — skipping."); next }
    orig_vals <- vals[valid]
    
    skew_val          <- skewness(orig_vals, na.rm = TRUE)
    transform_applied <- "none"
    if (abs(skew_val) > skew_threshold) {
      vals_trans        <- log1p(vals)
      transform_applied <- "log1p"
    } else {
      vals_trans <- vals
    }
    trans_vals <- vals_trans[valid]
    
    if (scaling_method == "standard") {
      scale_params <- list(mean = mean(trans_vals, na.rm = TRUE),
                           sd   = sd(trans_vals,   na.rm = TRUE))
    } else {
      scale_params <- list(min = min(trans_vals, na.rm = TRUE),
                           max = max(trans_vals, na.rm = TRUE))
    }
    vals_scaled        <- vals_trans
    vals_scaled[valid] <- scale_vector(vals_trans[valid], scaling_method, scale_params)
   vals_capped        <- vals_scaled
    cap_applied        <- cap_flag
    if (cap_flag)
      vals_capped[valid] <- cap_vector(vals_scaled[valid], cap_lower, cap_upper)
    r_out <- r
    values(r_out) <- vals_capped
    names(r_out)  <- paste0("ETH_stunting_", yr,
                            if (transform_applied != "none") "_log1p" else "",
                            "_", scaling_suffix,
                            if (cap_applied) "_capped" else "")
    stunting_standardized[[as.character(yr)]] <- r_out
    
    rm(r, r_out, vals, vals_trans, vals_scaled, vals_capped,
       trans_vals, orig_vals); gc()
  }
  
  cat("\nStandardised rasters for", length(stunting_standardized), "years.\n")
  #  SUMMARY (in memory)
  stunting_summary <- bind_rows(lapply(names(stunting_standardized), function(yr) {
    r <- stunting_standardized[[yr]]
    v <- values(r)[valid_cells]
    v <- v[is.finite(v)]
    if (!length(v)) return(NULL)
    data.frame(year = as.integer(yr),
               mean = mean(v), sd = sd(v),
               min = min(v), max = max(v),
               n_valid = length(v))
  }))
  cat("\nPer-year standardised summary:\n")
  print(stunting_summary, row.names = FALSE)
  
  stunting_forecast_summary <- bind_rows(lapply(names(forecast_rasters_stunting), function(yr) {
    r <- forecast_rasters_stunting[[yr]]
    v <- values(r)[valid_cells]
    v <- v[is.finite(v)]
    if (!length(v)) return(NULL)
    data.frame(year = as.integer(yr),
               mean = mean(v), sd = sd(v),
               min = min(v), max = max(v))
  }))
  cat("\nForecast summary (mean / SD / min / max):\n")
  print(stunting_forecast_summary, row.names = FALSE)
  
  stunting_metadata <- list(
    variable             = "Stunting",
    description          = "Standardised stunting covariate for Ethiopia, 2000-2030",
    source               = "GBD 5km resolution",
    historical_years     = stunting_years_hist,
    forecast_years       = forecast_years,
    training_years       = years_train,
    test_years           = years_test,
    selected_covariates  = selected_covs,
    vif_values           = vif_vals,
    dropped_by_correlation = dropped_for_corr,
    best_model           = best_model_name,
    comparison_table     = comparison_table,
    stack_weights        = as.list(stack_weights),
    sigma_hat            = sigma_hat,
    standardisation      = list(method    = scaling_method,
                                transform = "per-year skewness",
                                skew_threshold = skew_threshold,
                                cap_applied = cap_flag,
                                cap_lower = cap_lower,
                                cap_upper = cap_upper),
    summary              = stunting_summary,
    forecast_summary     = stunting_forecast_summary)
  #   FINAL STATE
  cat("\n=== STUNTING PIPELINE COMPLETE ===\n")
  cat("Objects in memory:\n")
  cat("  panel                  :", nrow(panel),            "rows\n")
  cat("  panel_train_inla       :", nrow(panel_train_inla), "rows\n")
  cat("  panel_test_inla        :", nrow(panel_test_inla),  "rows\n")
  cat("  results (M1..M8)       :", length(results),        "models\n")
  cat("  comparison_table       :", nrow(comparison_table), "rows\n")
  cat("  best_model_name        :", best_model_name,        "\n")
  cat("  selected_covs          :", paste(selected_covs, collapse = ", "), "\n")
  cat("  stack_weights          :",
      paste(names(stack_weights), round(stack_weights, 3), collapse = ", "), "\n")
  cat("  sigma_hat              :", round(sigma_hat, 6), "\n")
  cat("  mesh / spde / spde_index / graph / pixel_to_car : available\n")
  cat("  lgb_fit, rf_fit, enet_fit, lgb_final, enet_final, gam_fit : available\n")
  cat("  fit_M1_full            : M1 refit for forecast\n")
  cat("  forecast_rasters_stunting    :", length(forecast_rasters_stunting),   "SpatRasters\n")
  cat("  uncertainty_rasters_stunting :", length(uncertainty_rasters_stunting),"entries\n")
  cat("  stunting_standardized        :", length(stunting_standardized),      "SpatRasters\n")
  cat("  stunting_summary             :", nrow(stunting_summary),             "rows\n")
  cat("  stunting_forecast_summary    :", nrow(stunting_forecast_summary),    "rows\n")
  cat("  stunting_metadata            : 1 named list\n")
  
  
#----  8. DPT1  -------
 
 #  DPT1 SETUP
  # Fixes:
  #   1. Portable path via data_root.
  #   2. find_year_file matches ETH_DPT1_YYYY[_suffix].tif.
  #   3. get_cov_vals uses seq_along(valid_cells).
  dpt1_dir <- file.path(cfg$gbd_root, "dpt1")
  if (!exists("all_standardized") || length(all_standardized) == 0)
    stop("`all_standardized` not found.", call. = FALSE)
  if (!dir.exists(dpt1_dir))
    stop("`dpt1_dir` does not exist: ", dpt1_dir, call. = FALSE)
  
  dpt1_prefix <- "ETH_DPT1_"
 find_year_file <- function(prefix, year, dir) {
    pat <- paste0("^ETH_", prefix, "_", year, "[^/]*\\.tif$")
    hits <- list.files(dir, pattern = pat, full.names = TRUE, ignore.case = TRUE)
    if (!length(hits)) return(NA_character_)
    sort(hits)[1]
  }
  avail_years <- sort(unique(
    as.numeric(sub(".*_(\\d{4})[^/]*\\.tif$", "\\1",
                   list.files(dpt1_dir, pattern = "DPT1", ignore.case = TRUE)))
  ))
  avail_years <- avail_years[!is.na(avail_years) & avail_years <= 2016]
  if (!length(avail_years))
    stop("No historical DPT1 files found (<= 2016).", call. = FALSE)
  
  dpt1_years_hist <- avail_years
  n_years   <- length(dpt1_years_hist)
  train_idx <- 1:floor(0.8 * n_years)
  test_idx  <- (floor(0.8 * n_years) + 1):n_years
  years_train <- dpt1_years_hist[train_idx]
  years_test  <- dpt1_years_hist[test_idx]
  if (!length(years_test))
    stop("Test years empty; need at least 20% of years for testing.", call. = FALSE)
  
  forecast_years <- (max(dpt1_years_hist) + 1):2030
  min_year       <- min(dpt1_years_hist)
  n_bins         <- 30
  set.seed(20260829)
  
  covariate_defs <- list(
    educ  = list(std_key = "educ",      is_static = FALSE),
    ntl   = list(std_key = "ntl",       is_static = FALSE),
    built = list(std_key = "built",     is_static = FALSE),
    smod  = list(std_key = "smod",      is_static = FALSE),
    elev  = list(std_key = "elevation", is_static = TRUE),
    slope = list(std_key = "slope",     is_static = TRUE)
  )
  
  missing_keys <- character(0)
  for (nm in names(covariate_defs))
    if (!covariate_defs[[nm]]$std_key %in% names(all_standardized))
      missing_keys <- c(missing_keys, covariate_defs[[nm]]$std_key)
  if (length(missing_keys))
    stop("Missing from `all_standardized`: ",
         paste(unique(missing_keys), collapse = ", "), call. = FALSE)
  
  dpt1_files <- vapply(dpt1_years_hist,
                       function(y) find_year_file("DPT1", y, dpt1_dir),
                       character(1))
  missing_dpt1 <- dpt1_years_hist[is.na(dpt1_files)]
  if (length(missing_dpt1))
    stop("Missing DPT1 rasters for years: ",
         paste(missing_dpt1, collapse = ", "),
         " in ", dpt1_dir, call. = FALSE)
  
  dpt1_stack  <- rast(dpt1_files)
  template    <- dpt1_stack[[1]]
  valid_cells <- which(!is.na(values(template)))
  coords      <- xyFromCell(template, valid_cells)
  n_pix       <- length(valid_cells)
  dpt1_vals   <- values(dpt1_stack)[valid_cells, , drop = FALSE]
  
  get_cov_vals <- function(r, wanted) {
    yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
    idx <- match(wanted, yrs)
    if (any(is.na(idx)))
      stop("Missing years: ",
           paste(wanted[is.na(idx)], collapse = ", "), call. = FALSE)
    values(r[[idx]])[seq_along(valid_cells), , drop = FALSE]
  }
  
  cov_vals <- list(); cov_is_static <- list()
  for (nm in names(covariate_defs)) {
    spec <- covariate_defs[[nm]]
    r    <- all_standardized[[spec$std_key]]
    if (spec$is_static) {
      cov_vals[[nm]]      <- values(r[[1]])[valid_cells]
      cov_is_static[[nm]] <- TRUE
    } else {
      cov_vals[[nm]]      <- get_cov_vals(r, dpt1_years_hist)
      cov_is_static[[nm]] <- FALSE
    }
  }
 # C DPT1 HISTORICAL PANEL + VIF + CORRELATION
  # Uses dpt1_stack / dpt1_vals / cov_vals from Chunk 85.
  #    Panel  
  panel_list <- vector("list", length(dpt1_years_hist))
  for (i in seq_along(dpt1_years_hist)) {
    d <- data.frame(pixel_id = seq_len(n_pix),
                    x = coords[, 1], y = coords[, 2],
                    year = dpt1_years_hist[i],
                    dpt1 = dpt1_vals[, i])
    for (nm in names(cov_vals))
      d[[nm]] <- if (cov_is_static[[nm]]) cov_vals[[nm]] else cov_vals[[nm]][, i]
    panel_list[[i]] <- d
  }
  panel <- bind_rows(panel_list) |> filter(!is.na(dpt1))
  for (nm in names(cov_vals)) panel <- panel[!is.na(panel[[nm]]), ]
  
  panel <- panel |>
    group_by(pixel_id) |> arrange(year, .by_group = TRUE) |>
    mutate(dpt1_lag = dplyr::lag(dpt1)) |> ungroup() |>
    filter(!is.na(dpt1_lag))
  panel$year_id <- match(panel$year, sort(unique(panel$year)))
  panel$time    <- panel$year - min_year
 cat("Panel rows:", nrow(panel), "\n")
 #   2.4 VIF (single year)  
  cat("\n--- VIF selection ---\n")
  all_cov_names <- names(covariate_defs)
  safe_year <- years_train[2]
  if (is.na(safe_year) || !(safe_year %in% unique(panel$year))) {
    safe_year <- years_train[length(years_train)]
    if (!(safe_year %in% unique(panel$year)))
      safe_year <- intersect(unique(panel$year), years_train)[1]
  }
  cat("VIF year:", safe_year, "\n")
  
  vif_data <- panel[panel$year == safe_year, all_cov_names, drop = FALSE] |> na.omit()
  if (nrow(vif_data) > 10000)
    vif_data <- vif_data[sample.int(nrow(vif_data), 10000), , drop = FALSE]
 vif_model <- lm(scale(vif_data[[1]]) ~ ., data = vif_data)
  vif_vals  <- car::vif(vif_model)
  selected_covs <- names(vif_vals)[vif_vals <= 10]
 #  Correlation pruning  
  cat("\n--- Correlation selection ---\n")
  cor_matrix <- cor(vif_data, use = "pairwise.complete.obs")
  high_pairs <- which(abs(cor_matrix) > 0.8 & abs(cor_matrix) < 1, arr.ind = TRUE)
  dropped_for_corr <- character(0)
  if (nrow(high_pairs)) {
    for (i in seq_len(nrow(high_pairs))) {
      r1 <- rownames(cor_matrix)[high_pairs[i, 1]]
      r2 <- colnames(cor_matrix)[high_pairs[i, 2]]
      if (r1 < r2 && r1 %in% selected_covs && r2 %in% selected_covs) {
        drop <- if (vif_vals[r1] >= vif_vals[r2]) r1 else r2
        dropped_for_corr <- union(dropped_for_corr, drop)
      }
    }
    selected_covs <- setdiff(selected_covs, dropped_for_corr)
  }
  cat(sprintf("\n[SELECTION] Final (%d): %s\n",
              length(selected_covs), paste(selected_covs, collapse = ", ")))
 
  #   SPLIT, BINNING, MESH, CAR GRAPH, FORMULAS
  panel_train_inla <- panel[panel$year %in% years_train, ]
  panel_test_inla  <- panel[panel$year %in% years_test, ]
  
  for (v in selected_covs) {
    panel_train_inla[[paste0(v, "_bin")]] <-
      inla.group(panel_train_inla[[v]], n = n_bins, method = "quantile")
    bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
    panel_test_inla[[paste0(v, "_bin")]] <- vapply(
      panel_test_inla[[v]], function(x) bv[which.min(abs(bv - x))], numeric(1))
  }
  panel_train_inla$Intercept <- 1
  panel_test_inla$Intercept  <- 1
  panel_train_inla$response  <- panel_train_inla$dpt1
  panel_test_inla$response   <- panel_test_inla$dpt1
  cat("Train rows:", nrow(panel_train_inla),
      "| Test rows:", nrow(panel_test_inla), "\n")
   #   SPDE mesh  
  set.seed(123)
  coords_mesh <- as.matrix(unique(panel[, c("x", "y")]))
  if (nrow(coords_mesh) > 3000L)
    coords_mesh <- coords_mesh[sample.int(nrow(coords_mesh), 3000L), ]
  mesh <- fm_mesh_2d_inla(loc = coords_mesh,
                          max.edge = c(120000, 300000),
                          cutoff = 30000, offset = c(200000, 400000))
  spde <- inla.spde2.pcmatern(mesh, alpha = 2,
                              prior.range = c(100000, 0.5),
                              prior.sigma = c(1, 0.01), constr = TRUE)
  spde_index <- inla.spde.make.index("spatial", n.spde = spde$n.spde)
  cat("Mesh nodes:", mesh$n, "\n")
 #   CAR graph  
  set.seed(123)
  coords_car <- as.matrix(unique(panel[, c("x", "y")]))
  if (nrow(coords_car) > 3000L)
    coords_car <- coords_car[sample.int(nrow(coords_car), 3000L), ]
  nb         <- spdep::dnearneigh(coords_car, d1 = 0, d2 = 50000)
  adj_matrix <- spdep::nb2mat(nb, style = "B", zero.policy = TRUE)
  graph      <- Matrix::Matrix(adj_matrix, sparse = TRUE)
  
  car_coords_df <- as.data.frame(coords_car)
  colnames(car_coords_df) <- c("x", "y")
  car_coords_df$graph_index <- seq_len(nrow(car_coords_df))
  pixel_coords <- panel[, c("pixel_id", "x", "y")] |> distinct()
  pixel_to_car <- left_join(pixel_coords, car_coords_df, by = c("x", "y")) |>
    filter(!is.na(graph_index))
  cat("CAR graph nodes:", nrow(graph), "\n")
   #   Formulas (DPT1 uses linear time, NOT AR(1)) 
  rw2_terms <- paste(
    paste0("f(", selected_covs, "_bin, model='rw2', scale.model=TRUE, constr=TRUE)"),
    collapse = " + ")
  
  panel_train_inla <- left_join(panel_train_inla, pixel_to_car, by = "pixel_id")
  panel_test_inla  <- left_join(panel_test_inla,  pixel_to_car, by = "pixel_id")
  
  formula_M1 <- as.formula(paste(
    "response ~ -1 + Intercept + dpt1_lag +", rw2_terms,
    "+ f(spatial, model=spde) + time"))
  
  formula_M4 <- as.formula(paste(
    "response ~ -1 + Intercept + dpt1_lag +", rw2_terms,
    "+ f(graph_index, model='bym2', graph=graph, constr=TRUE, scale.model=TRUE)",
    "+ time"))
  
  formula_M5_simple <- as.formula(paste(
    "response ~ -1 + Intercept + dpt1_lag + time +",
    paste(selected_covs, collapse = " + ")))
  
  model_formulas <- list(M1 = formula_M1, M4 = formula_M4, M5 = formula_M5_simple)
  #  FIT ALL 8 MODELS (M1..M8)
  #    INLA helper  
  fit_inla_test <- function(formula, name, spatial_type = "none",
                            data_train, data_test) {
    fit <- NULL; pred <- NULL
    if (spatial_type == "spde") {
      A_tr <- inla.spde.make.A(mesh, loc = coords[data_train$pixel_id, , drop = FALSE])
      A_te <- inla.spde.make.A(mesh, loc = coords[data_test$pixel_id,  , drop = FALSE])
      ec   <- c("Intercept", "dpt1_lag",
                paste0(selected_covs, "_bin"), "time")
      s_tr <- inla.stack(data = list(response = data_train$response), A = list(1, A_tr),
                         effects = list(data_train[, ec], spatial = spde_index$spatial),
                         tag = "train")
      s_te <- inla.stack(data = list(response = rep(NA_real_, nrow(data_test))),
                         A = list(1, A_te),
                         effects = list(data_test[, ec], spatial = spde_index$spatial),
                         tag = "test")
      full <- inla.stack(s_tr, s_te)
      fit <- tryCatch(inla(formula, data = inla.stack.data(full), family = "gaussian",
                           control.predictor = list(A = inla.stack.A(full), compute = TRUE),
                           control.compute = list(dic = TRUE, waic = TRUE),
                           control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                           verbose = FALSE), error = function(e) NULL)
      if (!is.null(fit))
        pred <- fit$summary.fitted.values[inla.stack.index(full, "test")$data, ]
    } else {
      combined <- bind_rows(data_train, data_test |> mutate(response = NA_real_))
      fit <- tryCatch(inla(formula, data = combined, family = "gaussian",
                           control.predictor = list(compute = TRUE),
                           control.compute = list(dic = TRUE, waic = TRUE),
                           control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                           verbose = FALSE), error = function(e) NULL)
      if (!is.null(fit))
        pred <- fit$summary.fitted.values[(nrow(data_train)+1):nrow(combined), ]
    }
    if (is.null(fit) || is.null(pred)) {
      warning("INLA fit failed for model: ", name)
      return(list(name = name, fit_summary_fixed = NULL,
                  dic = NA_real_, waic = NA_real_,
                  test_truth = data_test$response,
                  test_pred_mean = rep(NA_real_, nrow(data_test)),
                  test_pred_sd = NA_real_,
                  test_pred_low = NA_real_, test_pred_high = NA_real_,
                  converged = FALSE))
    }
    list(name = name, fit_summary_fixed = fit$summary.fixed,
         dic = fit$dic$dic, waic = fit$waic$waic,
         test_truth = data_test$response,
         test_pred_mean = pred$mean, test_pred_sd = pred$sd,
         test_pred_low = pred$`0.025quant`,
         test_pred_high = pred$`0.975quant`,
         converged = TRUE)
  }
  results <- list()
  results$M1 <- fit_inla_test(formula_M1, "M1", "spde", panel_train_inla, panel_test_inla)
  results$M4 <- fit_inla_test(formula_M4, "M4", "car",  panel_train_inla, panel_test_inla)
  results$M5 <- fit_inla_test(formula_M5_simple, "M5", "none",
                              panel_train_inla, panel_test_inla)
  #  Coordinates for ML models  
  if (!("x" %in% colnames(panel_train_inla)))
    panel_train_inla$x <- coords[panel_train_inla$pixel_id, 1]
  if (!("y" %in% colnames(panel_train_inla)))
    panel_train_inla$y <- coords[panel_train_inla$pixel_id, 2]
  if (!("x" %in% colnames(panel_test_inla)))
    panel_test_inla$x <- coords[panel_test_inla$pixel_id, 1]
  if (!("y" %in% colnames(panel_test_inla)))
    panel_test_inla$y <- coords[panel_test_inla$pixel_id, 2]
  
  ml_feature_cols <- c(selected_covs, "x", "y", "dpt1_lag", "time")
 #   M3 LightGBM (validation on last 2 training years) 
  train_years_fit <- years_train[1:(length(years_train)-2)]
  train_years_val <- years_train[(length(years_train)-1):length(years_train)]
  tr_fit <- panel_train_inla[panel_train_inla$year %in% train_years_fit, ]
  tr_val <- panel_train_inla[panel_train_inla$year %in% train_years_val, ]
  lgb_fit <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data   = lgb.Dataset(as.matrix(tr_fit[, ml_feature_cols]), label = tr_fit$response),
    valids = list(val = lgb.Dataset(as.matrix(tr_val[, ml_feature_cols]),
                                    label = tr_val$response)),
    nrounds = 2000, early_stopping_rounds = 50, verbose = -1)
  results$M3 <- list(
    name = "M3", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = predict(lgb_fit, as.matrix(panel_test_inla[, ml_feature_cols])),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    best_iter = lgb_fit$best_iter)
 #   M6 Random Forest  
  rf_fit <- ranger::ranger(response ~ .,
                           data = panel_train_inla[, c(ml_feature_cols, "response")],
                           num.trees = 500, mtry = floor(sqrt(length(ml_feature_cols))),
                           min.node.size = 5, seed = 123)
  results$M6 <- list(
    name = "M6", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = predict(rf_fit,
                             data = panel_test_inla[, ml_feature_cols])$predictions,
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_)
 #   M7 Elastic Net  
  enet_fit <- cv.glmnet(as.matrix(panel_train_inla[, ml_feature_cols]),
                        panel_train_inla$response, alpha = 0.5, nfolds = 5)
  results$M7 <- list(
    name = "M7", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = as.numeric(predict(enet_fit,
                                        newx = as.matrix(panel_test_inla[, ml_feature_cols]),
                                        s = "lambda.min")),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    lambda_min = enet_fit$lambda.min)
 #   M8 GAMM  
  train_gam <- panel[panel$year %in% years_train, ]
  test_gam  <- panel[panel$year %in% years_test, ]
  gam_formula <- as.formula(paste(
    "dpt1 ~ s(year, bs='tp') + te(x, y, year, d=c(2,1), bs=c('tp','tp')) +",
    paste(selected_covs, collapse = " + "), "+ dpt1_lag"))
  gam_fit <- tryCatch(bam(gam_formula, data = train_gam, discrete = TRUE, nthreads = 4),
                      error = function(e) NULL)
  results$M8 <- list(
    name = "M8", dic = NA_real_, waic = NA_real_,
    test_truth = test_gam$dpt1,
    test_pred_mean = if (!is.null(gam_fit)) predict(gam_fit, newdata = test_gam)
    else rep(NA_real_, nrow(test_gam)),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    converged = !is.null(gam_fit))
 #  M2 Stacking (M1, M3, M7, M8)  
  val_fit_years <- years_train[1:(length(years_train)-1)]
  val_year      <- years_train[length(years_train)]
  panel_valfit <- panel_train_inla[panel_train_inla$year %in% val_fit_years, ]
  panel_val    <- panel_train_inla[panel_train_inla$year == val_year, ]
  val_M1 <- tryCatch({
    A_vf <- inla.spde.make.A(mesh, loc = as.matrix(panel_valfit[, c("x","y")]))
    A_v  <- inla.spde.make.A(mesh, loc = as.matrix(panel_val[,  c("x","y")]))
    ec   <- c("Intercept", "dpt1_lag", paste0(selected_covs, "_bin"), "time")
    s_vf <- inla.stack(data = list(response = panel_valfit$response), A = list(1, A_vf),
                       effects = list(panel_valfit[, ec], spatial = spde_index$spatial),
                       tag = "fit")
    s_v  <- inla.stack(data = list(response = rep(NA_real_, nrow(panel_val))),
                       A = list(1, A_v),
                       effects = list(panel_val[, ec], spatial = spde_index$spatial),
                       tag = "val")
    full_v <- inla.stack(s_vf, s_v)
    fit_v <- inla(formula_M1, data = inla.stack.data(full_v), family = "gaussian",
                  control.predictor = list(A = inla.stack.A(full_v), compute = TRUE),
                  control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                  verbose = FALSE)
    fit_v$summary.fitted.values[inla.stack.index(full_v, "val")$data, "mean"]
  }, error = function(e) rep(NA_real_, nrow(panel_val)))
  
  lgb_val <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data = lgb.Dataset(as.matrix(panel_valfit[, ml_feature_cols]),
                       label = panel_valfit$response),
    nrounds = results$M3$best_iter, verbose = -1)
  val_M3 <- predict(lgb_val, as.matrix(panel_val[, ml_feature_cols]))
  
  enet_val <- cv.glmnet(as.matrix(panel_valfit[, ml_feature_cols]),
                        panel_valfit$response, alpha = 0.5, nfolds = 5)
  val_M7 <- as.numeric(predict(enet_val,
                               newx = as.matrix(panel_val[, ml_feature_cols]),
                               s = "lambda.min"))
  
  train_gam_v <- panel[panel$year %in% val_fit_years, ]
  test_gam_v  <- panel_val
  gam_fit_v <- tryCatch(bam(gam_formula, data = train_gam_v, discrete = TRUE, nthreads = 4),
                        error = function(e) NULL)
  val_M8 <- (if (!is.null(gam_fit_v)) predict(gam_fit_v, newdata = test_gam_v)
  else rep(NA_real_, nrow(test_gam_v)))
 # QP weights (with fallback to inverse RMSE if validation fails)
  stack_weights <- tryCatch({
    P <- cbind(M1 = val_M1, M3 = val_M3, M7 = val_M7, M8 = val_M8)
    ok <- complete.cases(P) & is.finite(panel_val$response)
    if (sum(ok) < 100) stop("Too few complete validation rows")
    y <- panel_val$response[ok]
    P <- P[ok, , drop = FALSE]
    qp <- solve.QP(crossprod(P) + diag(1e-8, ncol(P)), crossprod(P, y),
                   cbind(rep(1, ncol(P)), diag(ncol(P))),
                   c(1, rep(0, ncol(P))), meq = 1)
    setNames(qp$solution, colnames(P))
  }, error = function(e) {
    cat("Validation-based stacking failed; using inverse RMSE fallback.\n")
    rmse_vals <- sapply(list(M1 = results$M1$test_pred_mean,
                             M3 = results$M3$test_pred_mean,
                             M7 = results$M7$test_pred_mean,
                             M8 = results$M8$test_pred_mean),
                        function(p) sqrt(mean((p - panel_test_inla$response)^2, na.rm = TRUE)))
    w <- (1 / rmse_vals) / sum(1 / rmse_vals)
    setNames(w, c("M1","M3","M7","M8"))
  })
   cat("Stacking weights (M1, M3, M7, M8):",
      paste(round(stack_weights, 3), collapse = ", "), "\n")
   results$M2 <- list(
    name = "M2", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = stack_weights["M1"] * results$M1$test_pred_mean +
      stack_weights["M3"] * results$M3$test_pred_mean +
      stack_weights["M7"] * results$M7$test_pred_mean +
      stack_weights["M8"] * results$M8$test_pred_mean,
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    stack_weights = stack_weights)
  #   COMPARISON TABLE + BEST MODEL
  score_model <- function(r) {
    if (is.null(r$test_pred_mean) || is.null(r$test_truth)) return(NULL)
    err <- r$test_pred_mean - r$test_truth
    data.frame(model = r$name,
               test_RMSE = sqrt(mean(err^2, na.rm = TRUE)),
               test_MAE  = mean(abs(err),   na.rm = TRUE),
               DIC  = if (!is.null(r$dic))  r$dic  else NA_real_,
               WAIC = if (!is.null(r$waic)) r$waic else NA_real_,
               stringsAsFactors = FALSE)
  }
  
  all_models <- c("M1","M2","M3","M4","M5","M6","M7","M8")
  comparison_table <- bind_rows(lapply(results[all_models], score_model)) |>
    filter(!is.na(test_RMSE)) |>
    arrange(test_RMSE)
  print(comparison_table)
  
  best_model_name <- comparison_table$model[1]
  cat("\n[BEST MODEL]", best_model_name, "\n")
  
  best_info <- list(
    best_model_name  = best_model_name,
    best_formula     = if (best_model_name %in% names(model_formulas))
      model_formulas[[best_model_name]] else NULL,
    selected_covs    = selected_covs,
    stack_weights    = if (best_model_name == "M2") results$M2$stack_weights else NULL,
    comparison_table = comparison_table)
  #  DPT1 FORECAST (uses the winning model from Chunk 5)
  # Branches on `best_model_name`. Each branch does the recursive
  # forecast in-memory with the correct model, collects `forecast_rasters_dpt1`
  # and `uncertainty_rasters_dpt1`, and leaves everything in the session.
  feature_cols <- c(selected_covs, "x", "y", "dpt1_lag", "time")
  # sigma_hat from the winning model's test residuals
  sigma_hat <- sd(
    results[[best_model_name]]$test_pred_mean -
      results[[best_model_name]]$test_truth, na.rm = TRUE)
  cat("sigma_hat (from", best_model_name, "test residuals) =",
      round(sigma_hat, 6), "\n")
  # Helpers  
  read_cov_year <- function(nm, yr) {
    spec   <- covariate_defs[[nm]]
    src_yr <- if (yr <= 2025) yr else 2025
    if (spec$is_static)
      return(values(all_standardized[[spec$std_key]][[1]])[valid_cells])
    r   <- all_standardized[[spec$std_key]]
    yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
    idx <- match(src_yr, yrs)
    if (is.na(idx)) idx <- which.min(abs(yrs - src_yr))
    values(r[[idx]])[valid_cells]
  }
  # Initial lag = observed last-year DPT1
  last_yr <- max(dpt1_years_hist)
  lag_last <- panel[panel$year == last_yr, c("pixel_id", "dpt1")]
  current_lag <- rep(NA_real_, n_pix)
  current_lag[lag_last$pixel_id] <- lag_last$dpt1
  if (anyNA(current_lag))
    current_lag[is.na(current_lag)] <- median(current_lag, na.rm = TRUE)
  #    M1, M4, M5 (INLA models)  
  if (best_model_name %in% c("M1", "M4", "M5")) {
    cat("Forecasting with", best_model_name, "(INLA)...\n")
  formula_win <- model_formulas[[best_model_name]]
    hist_win <- panel[panel$year %in% dpt1_years_hist, ]
    hist_win$Intercept <- 1
    hist_win$response  <- hist_win$dpt1
    for (v in selected_covs) {
      bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
      hist_win[[paste0(v, "_bin")]] <- vapply(hist_win[[v]],
                                              function(x) bv[which.min(abs(bv - x))], numeric(1))
    }
  if (best_model_name == "M1") {
      A_hist <- inla.spde.make.A(mesh, loc = as.matrix(hist_win[, c("x","y")]))
      ec     <- c("Intercept", "dpt1_lag",
                  paste0(selected_covs, "_bin"), "time")
      s_hist <- inla.stack(data = list(response = hist_win$response),
                           A = list(1, A_hist),
                           effects = list(hist_win[, ec], spatial = spde_index$spatial),
                           tag = "hist")
      fit_win <- inla(formula_win, data = inla.stack.data(s_hist), family = "gaussian",
                      control.predictor = list(A = inla.stack.A(s_hist), compute = TRUE),
                      control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                      verbose = FALSE)
    } else {
      fit_win <- inla(formula_win, data = hist_win, family = "gaussian",
                      control.predictor = list(compute = TRUE),
                      control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                      verbose = FALSE)
    }
    
    forecast_rasters_dpt1   <- list()
    uncertainty_rasters_dpt1 <- list()
    for (yr in forecast_years) {
      cat("Forecasting", yr, "\n")
      pred_df <- data.frame(
        pixel_id  = seq_len(n_pix),
        x         = coords[, 1], y = coords[, 2],
        year      = yr, year_id = yr - min_year + 1,
        time      = yr - min_year,
        Intercept = 1, dpt1_lag = current_lag)
      for (nm in names(covariate_defs)) pred_df[[nm]] <- read_cov_year(nm, yr)
      for (v  in selected_covs) {
        bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
        pred_df[[paste0(v, "_bin")]] <- vapply(pred_df[[v]],
                                               function(x) bv[which.min(abs(bv - x))], numeric(1))
      }
   if (best_model_name == "M1") {
        A_new <- inla.spde.make.A(mesh, loc = as.matrix(pred_df[, c("x","y")]))
        ec    <- c("Intercept", "dpt1_lag",
                   paste0(selected_covs, "_bin"), "time")
        s_new <- inla.stack(data = list(response = rep(NA_real_, n_pix)),
                            A = list(1, A_new),
                            effects = list(pred_df[, ec], spatial = spde_index$spatial),
                            tag = "pred")
        full <- inla.stack(s_hist, s_new)
        pr <- inla(formula_win, data = inla.stack.data(full), family = "gaussian",
                   control.predictor = list(A = inla.stack.A(full), compute = TRUE),
                   control.mode = list(theta = fit_win$mode$theta, restart = FALSE),
                   control.inla  = list(strategy = "gaussian", int.strategy = "eb"),
                   verbose = FALSE)
        pred_vals <- pr$summary.fitted.values[inla.stack.index(full, "pred")$data, "mean"]
      } else {
        combined <- bind_rows(
          hist_win[, c("response","Intercept","dpt1_lag","time",
                       paste0(selected_covs,"_bin"))],
          pred_df[, c("Intercept","dpt1_lag","time",
                      paste0(selected_covs,"_bin"))] |> mutate(response = NA_real_))
        pr <- inla(formula_win, data = combined, family = "gaussian",
                   control.predictor = list(compute = TRUE),
                   control.mode = list(theta = fit_win$mode$theta, restart = FALSE),
                   control.inla  = list(strategy = "gaussian", int.strategy = "eb"),
                   verbose = FALSE)
        pred_vals <- pr$summary.fitted.values[(nrow(hist_win)+1):(nrow(hist_win)+n_pix), "mean"]
      }
   pred_vals <- pmax(pmin(pred_vals, 1), 0)
  r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pred_vals
      names(r_mean) <- paste0("ETH_DPT1_", yr)
      forecast_rasters_dpt1[[as.character(yr)]] <- r_mean
      
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_DPT1_sd_",    yr)
      names(r_lower) <- paste0("ETH_DPT1_lower_", yr)
      names(r_upper) <- paste0("ETH_DPT1_upper_", yr)
      uncertainty_rasters_dpt1[[as.character(yr)]] <- list(
        sd = r_sd, lower = r_lower, upper = r_upper)
      
      current_lag <- pred_vals
    }
  }
  
  #    M3 (LightGBM) -
  if (best_model_name == "M3") {
    cat("Forecasting with M3 (LightGBM)...\n")
   # Refit on all historical
    hist_win <- panel[panel$year %in% dpt1_years_hist, ]
    if (!("x" %in% colnames(hist_win))) hist_win$x <- coords[hist_win$pixel_id, 1]
    if (!("y" %in% colnames(hist_win))) hist_win$y <- coords[hist_win$pixel_id, 2]
  # Use last 2 training years as validation for early stopping
    fit_years <- years_train[1:(length(years_train)-2)]
    val_years <- tail(years_train, 2)
    lgb_final <- lgb.train(
      params = list(objective = "regression", metric = "rmse",
                    learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
      data   = lgb.Dataset(as.matrix(hist_win[hist_win$year %in% fit_years, feature_cols]),
                           label = hist_win$dpt1[hist_win$year %in% fit_years]),
      valids = list(val = lgb.Dataset(as.matrix(hist_win[hist_win$year %in% val_years, feature_cols]),
                                      label = hist_win$dpt1[hist_win$year %in% val_years])),
      nrounds = 2000, early_stopping_rounds = 50, verbose = -1)
   forecast_rasters_dpt1   <- list()
    uncertainty_rasters_dpt1 <- list()
    for (yr in forecast_years) {
      cat("Forecasting", yr, "\n")
      feat_mat <- matrix(NA, n_pix, length(feature_cols),
                         dimnames = list(NULL, feature_cols))
      feat_mat[, "x"] <- coords[, 1]; feat_mat[, "y"] <- coords[, 2]
      feat_mat[, "time"] <- yr - min_year
      feat_mat[, "dpt1_lag"] <- current_lag
      for (v in selected_covs) feat_mat[, v] <- read_cov_year(v, yr)
  pred_vals <- predict(lgb_final, as.matrix(feat_mat))
      pred_vals <- pmax(pmin(pred_vals, 1), 0)
     r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pred_vals
      names(r_mean) <- paste0("ETH_DPT1_", yr)
      forecast_rasters_dpt1[[as.character(yr)]] <- r_mean
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_DPT1_sd_",    yr)
      names(r_lower) <- paste0("ETH_DPT1_lower_", yr)
      names(r_upper) <- paste0("ETH_DPT1_upper_", yr)
      uncertainty_rasters_dpt1[[as.character(yr)]] <- list(
        sd = r_sd, lower = r_lower, upper = r_upper)
      
      current_lag <- pred_vals
    }
  }
  
  #     M6 (Random Forest)  
  if (best_model_name == "M6") {
    cat("Forecasting with M6 (Random Forest)...\n")
    hist_win <- panel[panel$year %in% dpt1_years_hist, ]
    if (!("x" %in% colnames(hist_win))) hist_win$x <- coords[hist_win$pixel_id, 1]
    if (!("y" %in% colnames(hist_win))) hist_win$y <- coords[hist_win$pixel_id, 2]
    rf_final <- ranger::ranger(
      as.formula(paste("dpt1 ~", paste(feature_cols, collapse = " + "))),
      data = hist_win, num.trees = 1000, seed = 123)
    
    forecast_rasters_dpt1   <- list()
    uncertainty_rasters_dpt1 <- list()
    for (yr in forecast_years) {
      feat_df <- data.frame(x = coords[,1], y = coords[,2],
                            time = yr - min_year, dpt1_lag = current_lag)
      for (v in selected_covs) feat_df[[v]] <- read_cov_year(v, yr)
      pred_vals <- predict(rf_final, data = feat_df[, feature_cols])$predictions
      pred_vals <- pmax(pmin(pred_vals, 1), 0)
      
      r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pred_vals
      names(r_mean) <- paste0("ETH_DPT1_", yr)
      forecast_rasters_dpt1[[as.character(yr)]] <- r_mean
      
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_DPT1_sd_",    yr)
      names(r_lower) <- paste0("ETH_DPT1_lower_", yr)
      names(r_upper) <- paste0("ETH_DPT1_upper_", yr)
      uncertainty_rasters_dpt1[[as.character(yr)]] <- list(
        sd = r_sd, lower = r_lower, upper = r_upper)
      current_lag <- pred_vals
    }
  }
  
  #   M7 (Elastic Net)  
  if (best_model_name == "M7") {
    cat("Forecasting with M7 (Elastic Net)...\n")
    hist_win <- panel[panel$year %in% dpt1_years_hist, ]
    if (!("x" %in% colnames(hist_win))) hist_win$x <- coords[hist_win$pixel_id, 1]
    if (!("y" %in% colnames(hist_win))) hist_win$y <- coords[hist_win$pixel_id, 2]
    enet_final <- cv.glmnet(as.matrix(hist_win[, feature_cols]),
                            hist_win$dpt1, alpha = 0.5, nfolds = 5)
    
    forecast_rasters_dpt1   <- list()
    uncertainty_rasters_dpt1 <- list()
    for (yr in forecast_years) {
      feat_df <- data.frame(x = coords[,1], y = coords[,2],
                            time = yr - min_year, dpt1_lag = current_lag)
      for (v in selected_covs) feat_df[[v]] <- read_cov_year(v, yr)
      pred_vals <- as.numeric(predict(enet_final,
                                      newx = as.matrix(feat_df[, feature_cols]),
                                      s = "lambda.min"))
      pred_vals <- pmax(pmin(pred_vals, 1), 0)
      
      r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pred_vals
      names(r_mean) <- paste0("ETH_DPT1_", yr)
      forecast_rasters_dpt1[[as.character(yr)]] <- r_mean
      
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_DPT1_sd_",    yr)
      names(r_lower) <- paste0("ETH_DPT1_lower_", yr)
      names(r_upper) <- paste0("ETH_DPT1_upper_", yr)
      uncertainty_rasters_dpt1[[as.character(yr)]] <- list(
        sd = r_sd, lower = r_lower, upper = r_upper)
      current_lag <- pred_vals
    }
  }
  
  #  M8 (GAMM)  
  if (best_model_name == "M8") {
    cat("Forecasting with M8 (GAMM)...\n")
    hist_win <- panel[panel$year %in% dpt1_years_hist, ]
    if (!("x" %in% colnames(hist_win))) hist_win$x <- coords[hist_win$pixel_id, 1]
    if (!("y" %in% colnames(hist_win))) hist_win$y <- coords[hist_win$pixel_id, 2]
    gam_final <- bam(gam_formula, data = hist_win, discrete = TRUE, nthreads = 4)
    forecast_rasters_dpt1   <- list()
    uncertainty_rasters_dpt1 <- list()
    for (yr in forecast_years) {
      feat_df <- data.frame(x = coords[,1], y = coords[,2],
                            year = yr, time = yr - min_year,
                            dpt1_lag = current_lag)
      for (v in selected_covs) feat_df[[v]] <- read_cov_year(v, yr)
      pred_vals <- as.numeric(predict(gam_final, newdata = feat_df))
      pred_vals <- pmax(pmin(pred_vals, 1), 0)
      
      r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pred_vals
      names(r_mean) <- paste0("ETH_DPT1_", yr)
      forecast_rasters_dpt1[[as.character(yr)]] <- r_mean
      
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_DPT1_sd_",    yr)
      names(r_lower) <- paste0("ETH_DPT1_lower_", yr)
      names(r_upper) <- paste0("ETH_DPT1_upper_", yr)
      uncertainty_rasters_dpt1[[as.character(yr)]] <- list(
        sd = r_sd, lower = r_lower, upper = r_upper)
      current_lag <- pred_vals
    }
  }
  #   M2 (Stacking ensemble)  
  if (best_model_name == "M2") {
    cat("Forecasting with M2 (Stacking ensemble)...\n")
    # Reuse existing M1, M3, M7 fitters from above (they already used full historical)
    # Just need to run each branch forward and combine with stack_weights.
    # For simplicity, we forecast each sub-model separately and combine.
    # Since this branch is a superset of the code in branches 1..5, we compose.
    # Helper to forecast one sub-model across all future years
    forecast_one_sub <- function(model_name) {
      sub_forecasts <- list()
      if (model_name == "M1") {
        hist_win <- panel[panel$year %in% dpt1_years_hist, ]
        hist_win$Intercept <- 1; hist_win$response <- hist_win$dpt1
        for (v in selected_covs) {
          bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
          hist_win[[paste0(v, "_bin")]] <- vapply(hist_win[[v]],
                                                  function(x) bv[which.min(abs(bv - x))], numeric(1))
        }
        A_hist <- inla.spde.make.A(mesh, loc = as.matrix(hist_win[, c("x","y")]))
        ec <- c("Intercept", "dpt1_lag", paste0(selected_covs, "_bin"), "time")
        s_hist <- inla.stack(data = list(response = hist_win$response),
                             A = list(1, A_hist),
                             effects = list(hist_win[, ec], spatial = spde_index$spatial),
                             tag = "hist")
        fit_win <- inla(model_formulas$M1, data = inla.stack.data(s_hist),
                        family = "gaussian",
                        control.predictor = list(A = inla.stack.A(s_hist), compute = TRUE),
                        control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                        verbose = FALSE)
        lag <- current_lag
        for (yr in forecast_years) {
          pred_df <- data.frame(Intercept = 1, dpt1_lag = lag,
                                time = yr - min_year)
          for (v in selected_covs) {
            vals <- read_cov_year(v, yr)
            bv   <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
            pred_df[[paste0(v, "_bin")]] <- vapply(vals,
                                                   function(x) bv[which.min(abs(bv - x))], numeric(1))
          }
          A_new <- inla.spde.make.A(mesh, loc = coords)
          s_new <- inla.stack(data = list(response = rep(NA_real_, n_pix)),
                              A = list(1, A_new),
                              effects = list(pred_df[, ec], spatial = spde_index$spatial),
                              tag = "pred")
          full <- inla.stack(s_hist, s_new)
          pr <- inla(model_formulas$M1, data = inla.stack.data(full), family = "gaussian",
                     control.predictor = list(A = inla.stack.A(full), compute = TRUE),
                     control.mode = list(theta = fit_win$mode$theta, restart = FALSE),
                     control.inla  = list(strategy = "gaussian", int.strategy = "eb"),
                     verbose = FALSE)
          pv <- pr$summary.fitted.values[inla.stack.index(full, "pred")$data, "mean"]
          sub_forecasts[[as.character(yr)]] <- pv
          lag <- pv
        }
      } else if (model_name == "M3") {
        # LightGBM already fitted as `lgb_fit` from Chunk 4
        lag <- current_lag
        for (yr in forecast_years) {
          feat <- data.frame(x = coords[,1], y = coords[,2],
                             time = yr - min_year, dpt1_lag = lag)
          for (v in selected_covs) feat[[v]] <- read_cov_year(v, yr)
          pv <- predict(lgb_fit, as.matrix(feat[, feature_cols]))
          sub_forecasts[[as.character(yr)]] <- pv
          lag <- pv
        }
      } else if (model_name == "M7") {
        lag <- current_lag
        for (yr in forecast_years) {
          feat <- data.frame(x = coords[,1], y = coords[,2],
                             time = yr - min_year, dpt1_lag = lag)
          for (v in selected_covs) feat[[v]] <- read_cov_year(v, yr)
          pv <- as.numeric(predict(enet_fit, newx = as.matrix(feat[, feature_cols]),
                                   s = "lambda.min"))
          sub_forecasts[[as.character(yr)]] <- pv
          lag <- pv
        }
      } else if (model_name == "M8") {
        hist_win <- panel[panel$year %in% dpt1_years_hist, ]
        if (!("x" %in% colnames(hist_win))) hist_win$x <- coords[hist_win$pixel_id, 1]
        if (!("y" %in% colnames(hist_win))) hist_win$y <- coords[hist_win$pixel_id, 2]
        gam_final <- bam(gam_formula, data = hist_win, discrete = TRUE, nthreads = 4)
        lag <- current_lag
        for (yr in forecast_years) {
          feat <- data.frame(x = coords[,1], y = coords[,2],
                             year = yr, time = yr - min_year, dpt1_lag = lag)
          for (v in selected_covs) feat[[v]] <- read_cov_year(v, yr)
          pv <- as.numeric(predict(gam_final, newdata = feat))
          sub_forecasts[[as.character(yr)]] <- pv
          lag <- pv
        }
      }
      sub_forecasts
    }
    
    fc_M1 <- forecast_one_sub("M1")
    fc_M3 <- forecast_one_sub("M3")
    fc_M7 <- forecast_one_sub("M7")
    fc_M8 <- forecast_one_sub("M8")
    
    forecast_rasters_dpt1   <- list()
    uncertainty_rasters_dpt1 <- list()
    for (yr in forecast_years) {
      key <- as.character(yr)
      pred_vals <- stack_weights["M1"] * fc_M1[[key]] +
        stack_weights["M3"] * fc_M3[[key]] +
        stack_weights["M7"] * fc_M7[[key]] +
        stack_weights["M8"] * fc_M8[[key]]
      pred_vals <- pmax(pmin(pred_vals, 1), 0)
      
      r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pred_vals
      names(r_mean) <- paste0("ETH_DPT1_", yr)
      forecast_rasters_dpt1[[key]] <- r_mean
      
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_DPT1_sd_",    yr)
      names(r_lower) <- paste0("ETH_DPT1_lower_", yr)
      names(r_upper) <- paste0("ETH_DPT1_upper_", yr)
      uncertainty_rasters_dpt1[[key]] <- list(sd = r_sd, lower = r_lower, upper = r_upper)
    }
  }
  
  cat("\nForecasts complete for", length(forecast_years), "years, using",
      best_model_name, ".\n")
  #   DPT1 STANDARDISATION (transform + scale + cap)
  scaling_method <- "standard"
  scaling_suffix <- if (scaling_method == "standard") "standardized" else "minmax"
  skew_threshold <- 1.0
  cap_lower      <- -5
  cap_upper      <-  5
  cap_flag       <- TRUE
  years          <- 2000:2030
  
  scale_vector <- function(x, method, params) {
    if (method == "standard")    (x - params$mean) / params$sd
    else if (method == "minmax") (x - params$min) / (params$max - params$min)
    else stop("Unknown scaling method")
  }
  cap_vector <- function(x, lower, upper) {
    x[x < lower] <- lower; x[x > upper] <- upper; x
  }
  
  dpt1_standardized <- list()
  
  for (yr in years) {
    r <- NULL
    if (yr %in% dpt1_years_hist) {
      r <- dpt1_stack[[match(yr, dpt1_years_hist)]]
    } else if (exists("forecast_rasters_dpt1") &&
               !is.null(forecast_rasters_dpt1[[as.character(yr)]])) {
      r <- forecast_rasters_dpt1[[as.character(yr)]]
    }
    if (is.null(r)) { warning("No raster for ", yr, " — skipping."); next }
    
    vals  <- values(r, mat = FALSE)
    valid <- !is.na(vals)
    if (!any(valid)) { warning("No valid pixels in ", yr, " — skipping."); next }
    orig_vals <- vals[valid]
    
    skew_val          <- skewness(orig_vals, na.rm = TRUE)
    transform_applied <- "none"
    if (abs(skew_val) > skew_threshold) {
      vals_trans        <- log1p(vals)
      transform_applied <- "log1p"
    } else {
      vals_trans <- vals
    }
    trans_vals <- vals_trans[valid]
    
    if (scaling_method == "standard") {
      scale_params <- list(mean = mean(trans_vals, na.rm = TRUE),
                           sd   = sd(trans_vals,   na.rm = TRUE))
    } else {
      scale_params <- list(min = min(trans_vals, na.rm = TRUE),
                           max = max(trans_vals, na.rm = TRUE))
    }
    vals_scaled        <- vals_trans
    vals_scaled[valid] <- scale_vector(vals_trans[valid], scaling_method, scale_params)
    
    vals_capped        <- vals_scaled
    cap_applied        <- cap_flag
    if (cap_flag)
      vals_capped[valid] <- cap_vector(vals_scaled[valid], cap_lower, cap_upper)
    
    r_out <- r
    values(r_out) <- vals_capped
    names(r_out)  <- paste0("ETH_DPT1_", yr,
                            if (transform_applied != "none") "_log1p" else "",
                            "_", scaling_suffix,
                            if (cap_applied) "_capped" else "")
    dpt1_standardized[[as.character(yr)]] <- r_out
    rm(r, r_out, vals, vals_trans, vals_scaled, vals_capped,
       trans_vals, orig_vals); gc()
  }
   cat("\nStandardised rasters for", length(dpt1_standardized), "years.\n")
  #   SUMMARY (in memory)
   dpt1_summary <- bind_rows(lapply(names(dpt1_standardized), function(yr) {
    r <- dpt1_standardized[[yr]]
    v <- values(r)[valid_cells]; v <- v[is.finite(v)]
    if (!length(v)) return(NULL)
    data.frame(year = as.integer(yr), mean = mean(v), sd = sd(v),
               min = min(v), max = max(v), n_valid = length(v))
  }))
  cat("\nPer-year standardised summary:\n")
  print(dpt1_summary, row.names = FALSE)
  
  dpt1_forecast_summary <- bind_rows(lapply(names(forecast_rasters_dpt1), function(yr) {
    r <- forecast_rasters_dpt1[[yr]]
    v <- values(r)[valid_cells]; v <- v[is.finite(v)]
    if (!length(v)) return(NULL)
    data.frame(year = as.integer(yr), mean = mean(v), sd = sd(v),
               min = min(v), max = max(v))
  }))
  cat("\nForecast summary (mean / SD / min / max):\n")
  print(dpt1_forecast_summary, row.names = FALSE)
  
  dpt1_metadata <- list(
    variable             = "DPT1 Coverage",
    description          = "Standardised DPT1 covariate for Ethiopia, 2000-2030",
    source               = "GBD 5km resolution",
    historical_years     = dpt1_years_hist,
    forecast_years       = forecast_years,
    training_years       = years_train,
    test_years           = years_test,
    selected_covariates  = selected_covs,
    vif_values           = vif_vals,
    dropped_by_correlation = dropped_for_corr,
    best_model           = best_model_name,
    comparison_table     = comparison_table,
    stack_weights        = if (best_model_name == "M2") as.list(stack_weights) else NULL,
    sigma_hat            = sigma_hat,
    standardisation      = list(method    = scaling_method,
                                transform = "per-year skewness",
                                skew_threshold = skew_threshold,
                                cap_applied = cap_flag,
                                cap_lower = cap_lower,
                                cap_upper = cap_upper),
    summary              = dpt1_summary,
    forecast_summary     = dpt1_forecast_summary)
 #   FINAL STATE
  cat("\n=== DPT1 PIPELINE COMPLETE ===\n")
  cat("Objects in memory:\n")
  cat("  panel                  :", nrow(panel),            "rows\n")
  cat("  panel_train_inla       :", nrow(panel_train_inla), "rows\n")
  cat("  panel_test_inla        :", nrow(panel_test_inla),  "rows\n")
  cat("  results (M1..M8)       :", length(results),        "models\n")
  cat("  comparison_table       :", nrow(comparison_table), "rows\n")
  cat("  best_model_name        :", best_model_name,        "\n")
  cat("  selected_covs          :", paste(selected_covs, collapse = ", "), "\n")
  cat("  stack_weights (if M2)  :",
      if (exists("stack_weights")) paste(round(stack_weights, 3), collapse = ", ")
      else "n/a", "\n")
  cat("  sigma_hat              :", round(sigma_hat, 6), "\n")
  cat("  mesh / spde / spde_index / graph / pixel_to_car : available\n")
  cat("  lgb_fit, rf_fit, enet_fit, gam_fit : available\n")
  cat("  forecast_rasters_dpt1        :", length(forecast_rasters_dpt1),   "SpatRasters\n")
  cat("  uncertainty_rasters_dpt1     :", length(uncertainty_rasters_dpt1),"entries\n")
  cat("  dpt1_standardized            :", length(dpt1_standardized),      "SpatRasters\n")
  cat("  dpt1_summary                 :", nrow(dpt1_summary),             "rows\n")
  cat("  dpt1_forecast_summary        :", nrow(dpt1_forecast_summary),    "rows\n")
  cat("  dpt1_metadata                : 1 named list\n")
 
  
  #----  9. DPT3  ----
  
  #  DPT3 SETUP
  # Fixes:
  #   1. Portable path via data_root.
  #   2. find_year_file matches ETH_DPT3_YYYY[_suffix].tif.
  #   3. get_cov_vals uses seq_along(valid_cells).
  DPT3_dir <- file.path(cfg$gbd_root, "dpt3")
  
  if (!exists("all_standardized") || length(all_standardized) == 0)
    stop("`all_standardized` not found.", call. = FALSE)
  if (!dir.exists(DPT3_dir))
    stop("`DPT3_dir` does not exist: ", DPT3_dir, call. = FALSE)
  
  DPT3_prefix <- "ETH_DPT3_"
  
  find_year_file <- function(prefix, year, dir) {
    pat <- paste0("^ETH_", prefix, "_", year, "[^/]*\\.tif$")
    hits <- list.files(dir, pattern = pat, full.names = TRUE, ignore.case = TRUE)
    if (!length(hits)) return(NA_character_)
    sort(hits)[1]
  }
  
  avail_years <- sort(unique(
    as.numeric(sub(".*_(\\d{4})[^/]*\\.tif$", "\\1",
                   list.files(DPT3_dir, pattern = "DPT3", ignore.case = TRUE)))
  ))
  avail_years <- avail_years[!is.na(avail_years) & avail_years <= 2016]
  if (!length(avail_years))
    stop("No historical DPT3 files found (<= 2016).", call. = FALSE)
  
  DPT3_years_hist <- avail_years
  n_years   <- length(DPT3_years_hist)
  train_idx <- 1:floor(0.8 * n_years)
  test_idx  <- (floor(0.8 * n_years) + 1):n_years
  years_train <- DPT3_years_hist[train_idx]
  years_test  <- DPT3_years_hist[test_idx]
  if (!length(years_test))
    stop("Test years empty; need at least 20% of years for testing.", call. = FALSE)
  
  forecast_years <- (max(DPT3_years_hist) + 1):2030
  min_year       <- min(DPT3_years_hist)
  n_bins         <- 30
  set.seed(20260829)
  
  covariate_defs <- list(
    educ  = list(std_key = "educ",      is_static = FALSE),
    ntl   = list(std_key = "ntl",       is_static = FALSE),
    built = list(std_key = "built",     is_static = FALSE),
    smod  = list(std_key = "smod",      is_static = FALSE),
    elev  = list(std_key = "elevation", is_static = TRUE),
    slope = list(std_key = "slope",     is_static = TRUE)
  )
  
  missing_keys <- character(0)
  for (nm in names(covariate_defs))
    if (!covariate_defs[[nm]]$std_key %in% names(all_standardized))
      missing_keys <- c(missing_keys, covariate_defs[[nm]]$std_key)
  if (length(missing_keys))
    stop("Missing from `all_standardized`: ",
         paste(unique(missing_keys), collapse = ", "), call. = FALSE)
  
  DPT3_files <- vapply(DPT3_years_hist,
                       function(y) find_year_file("DPT3", y, DPT3_dir),
                       character(1))
  missing_DPT3 <- DPT3_years_hist[is.na(DPT3_files)]
  if (length(missing_DPT3))
    stop("Missing DPT3 rasters for years: ",
         paste(missing_DPT3, collapse = ", "),
         " in ", DPT3_dir, call. = FALSE)
  
  DPT3_stack  <- rast(DPT3_files)
  template    <- DPT3_stack[[1]]
  valid_cells <- which(!is.na(values(template)))
  coords      <- xyFromCell(template, valid_cells)
  n_pix       <- length(valid_cells)
  DPT3_vals   <- values(DPT3_stack)[valid_cells, , drop = FALSE]
  
  get_cov_vals <- function(r, wanted) {
    yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
    idx <- match(wanted, yrs)
    if (any(is.na(idx)))
      stop("Missing years: ",
           paste(wanted[is.na(idx)], collapse = ", "), call. = FALSE)
    values(r[[idx]])[seq_along(valid_cells), , drop = FALSE]
  }
  
  cov_vals <- list(); cov_is_static <- list()
  for (nm in names(covariate_defs)) {
    spec <- covariate_defs[[nm]]
    r    <- all_standardized[[spec$std_key]]
    if (spec$is_static) {
      cov_vals[[nm]]      <- values(r[[1]])[valid_cells]
      cov_is_static[[nm]] <- TRUE
    } else {
      cov_vals[[nm]]      <- get_cov_vals(r, DPT3_years_hist)
      cov_is_static[[nm]] <- FALSE
    }
  }
 #  DPT3 HISTORICAL PANEL + VIF + CORRELATION
  # Uses DPT3_stack / DPT3_vals / cov_vals from Chunk 94.
  #  Panel  
  panel_list <- vector("list", length(DPT3_years_hist))
  for (i in seq_along(DPT3_years_hist)) {
    d <- data.frame(pixel_id = seq_len(n_pix),
                    x = coords[, 1], y = coords[, 2],
                    year = DPT3_years_hist[i],
                    DPT3 = DPT3_vals[, i])
    for (nm in names(cov_vals))
      d[[nm]] <- if (cov_is_static[[nm]]) cov_vals[[nm]] else cov_vals[[nm]][, i]
    panel_list[[i]] <- d
  }
  panel <- bind_rows(panel_list) |> filter(!is.na(DPT3))
  for (nm in names(cov_vals)) panel <- panel[!is.na(panel[[nm]]), ]
  
  panel <- panel |>
    group_by(pixel_id) |> arrange(year, .by_group = TRUE) |>
    mutate(DPT3_lag = dplyr::lag(DPT3)) |> ungroup() |>
    filter(!is.na(DPT3_lag))
  panel$year_id <- match(panel$year, sort(unique(panel$year)))
  panel$time    <- panel$year - min_year
 cat("Panel rows:", nrow(panel), "\n")
  #  VIF (single year)  
  cat("\n--- VIF selection ---\n")
  all_cov_names <- names(covariate_defs)
  safe_year <- years_train[2]
  if (is.na(safe_year) || !(safe_year %in% unique(panel$year))) {
    safe_year <- years_train[length(years_train)]
    if (!(safe_year %in% unique(panel$year)))
      safe_year <- intersect(unique(panel$year), years_train)[1]
  }
  cat("VIF year:", safe_year, "\n")
  
  vif_data <- panel[panel$year == safe_year, all_cov_names, drop = FALSE] |> na.omit()
  if (nrow(vif_data) > 10000)
    vif_data <- vif_data[sample.int(nrow(vif_data), 10000), , drop = FALSE]
  
  vif_model <- lm(scale(vif_data[[1]]) ~ ., data = vif_data)
  vif_vals  <- car::vif(vif_model)
  selected_covs <- names(vif_vals)[vif_vals <= 10]
   #   Correlation pruning  
  cat("\n--- Correlation selection ---\n")
  cor_matrix <- cor(vif_data, use = "pairwise.complete.obs")
  high_pairs <- which(abs(cor_matrix) > 0.8 & abs(cor_matrix) < 1, arr.ind = TRUE)
  dropped_for_corr <- character(0)
  if (nrow(high_pairs)) {
    for (i in seq_len(nrow(high_pairs))) {
      r1 <- rownames(cor_matrix)[high_pairs[i, 1]]
      r2 <- colnames(cor_matrix)[high_pairs[i, 2]]
      if (r1 < r2 && r1 %in% selected_covs && r2 %in% selected_covs) {
        drop <- if (vif_vals[r1] >= vif_vals[r2]) r1 else r2
        dropped_for_corr <- union(dropped_for_corr, drop)
      }
    }
    selected_covs <- setdiff(selected_covs, dropped_for_corr)
  }
  cat(sprintf("\n[SELECTION] Final (%d): %s\n",
              length(selected_covs), paste(selected_covs, collapse = ", ")))
 #  SPLIT, BINNING, MESH, CAR GRAPH, FORMULAS
  panel_train_inla <- panel[panel$year %in% years_train, ]
  panel_test_inla  <- panel[panel$year %in% years_test, ]
  
  for (v in selected_covs) {
    panel_train_inla[[paste0(v, "_bin")]] <-
      inla.group(panel_train_inla[[v]], n = n_bins, method = "quantile")
    bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
    panel_test_inla[[paste0(v, "_bin")]] <- vapply(
      panel_test_inla[[v]], function(x) bv[which.min(abs(bv - x))], numeric(1))
  }
  panel_train_inla$Intercept <- 1
  panel_test_inla$Intercept  <- 1
  panel_train_inla$response  <- panel_train_inla$DPT3
  panel_test_inla$response   <- panel_test_inla$DPT3
  cat("Train rows:", nrow(panel_train_inla),
      "| Test rows:", nrow(panel_test_inla), "\n")
  #  SPDE mesh  
  set.seed(123)
  coords_mesh <- as.matrix(unique(panel[, c("x", "y")]))
  if (nrow(coords_mesh) > 3000L)
    coords_mesh <- coords_mesh[sample.int(nrow(coords_mesh), 3000L), ]
  mesh <- fm_mesh_2d_inla(loc = coords_mesh,
                          max.edge = c(120000, 300000),
                          cutoff = 30000, offset = c(200000, 400000))
  spde <- inla.spde2.pcmatern(mesh, alpha = 2,
                              prior.range = c(100000, 0.5),
                              prior.sigma = c(1, 0.01), constr = TRUE)
  spde_index <- inla.spde.make.index("spatial", n.spde = spde$n.spde)
  cat("Mesh nodes:", mesh$n, "\n")
  #   CAR graph  
  set.seed(123)
  coords_car <- as.matrix(unique(panel[, c("x", "y")]))
  if (nrow(coords_car) > 3000L)
    coords_car <- coords_car[sample.int(nrow(coords_car), 3000L), ]
  nb         <- spdep::dnearneigh(coords_car, d1 = 0, d2 = 50000)
  adj_matrix <- spdep::nb2mat(nb, style = "B", zero.policy = TRUE)
  graph      <- Matrix::Matrix(adj_matrix, sparse = TRUE)
  
  car_coords_df <- as.data.frame(coords_car)
  colnames(car_coords_df) <- c("x", "y")
  car_coords_df$graph_index <- seq_len(nrow(car_coords_df))
  pixel_coords <- panel[, c("pixel_id", "x", "y")] |> distinct()
  pixel_to_car <- left_join(pixel_coords, car_coords_df, by = c("x", "y")) |>
    filter(!is.na(graph_index))
  cat("CAR graph nodes:", nrow(graph), "\n")
   #  Formulas (linear time, no AR(1))  
  rw2_terms <- paste(
    paste0("f(", selected_covs, "_bin, model='rw2', scale.model=TRUE, constr=TRUE)"),
    collapse = " + ")
  
  panel_train_inla <- left_join(panel_train_inla, pixel_to_car, by = "pixel_id")
  panel_test_inla  <- left_join(panel_test_inla,  pixel_to_car, by = "pixel_id")
  
  formula_M1 <- as.formula(paste(
    "response ~ -1 + Intercept + DPT3_lag +", rw2_terms,
    "+ f(spatial, model=spde) + time"))
  
  formula_M4 <- as.formula(paste(
    "response ~ -1 + Intercept + DPT3_lag +", rw2_terms,
    "+ f(graph_index, model='bym2', graph=graph, constr=TRUE, scale.model=TRUE)",
    "+ time"))
  
  formula_M5_simple <- as.formula(paste(
    "response ~ -1 + Intercept + DPT3_lag + time +",
    paste(selected_covs, collapse = " + ")))
  
  model_formulas <- list(M1 = formula_M1, M4 = formula_M4, M5 = formula_M5_simple)
  #   FIT ALL 8 MODELS (M1..M8)
 #  INLA helper  
  fit_inla_test <- function(formula, name, spatial_type = "none",
                            data_train, data_test) {
    fit <- NULL; pred <- NULL
    if (spatial_type == "spde") {
      A_tr <- inla.spde.make.A(mesh, loc = coords[data_train$pixel_id, , drop = FALSE])
      A_te <- inla.spde.make.A(mesh, loc = coords[data_test$pixel_id,  , drop = FALSE])
      ec   <- c("Intercept", "DPT3_lag", paste0(selected_covs, "_bin"), "time")
      s_tr <- inla.stack(data = list(response = data_train$response), A = list(1, A_tr),
                         effects = list(data_train[, ec], spatial = spde_index$spatial),
                         tag = "train")
      s_te <- inla.stack(data = list(response = rep(NA_real_, nrow(data_test))),
                         A = list(1, A_te),
                         effects = list(data_test[, ec], spatial = spde_index$spatial),
                         tag = "test")
      full <- inla.stack(s_tr, s_te)
      fit <- tryCatch(inla(formula, data = inla.stack.data(full), family = "gaussian",
                           control.predictor = list(A = inla.stack.A(full), compute = TRUE),
                           control.compute = list(dic = TRUE, waic = TRUE),
                           control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                           verbose = FALSE), error = function(e) NULL)
      if (!is.null(fit))
        pred <- fit$summary.fitted.values[inla.stack.index(full, "test")$data, ]
    } else {
      combined <- bind_rows(data_train, data_test |> mutate(response = NA_real_))
      fit <- tryCatch(inla(formula, data = combined, family = "gaussian",
                           control.predictor = list(compute = TRUE),
                           control.compute = list(dic = TRUE, waic = TRUE),
                           control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                           verbose = FALSE), error = function(e) NULL)
      if (!is.null(fit))
        pred <- fit$summary.fitted.values[(nrow(data_train)+1):nrow(combined), ]
    }
    if (is.null(fit) || is.null(pred)) {
      warning("INLA fit failed for model: ", name)
      return(list(name = name, fit_summary_fixed = NULL,
                  dic = NA_real_, waic = NA_real_,
                  test_truth = data_test$response,
                  test_pred_mean = rep(NA_real_, nrow(data_test)),
                  test_pred_sd = NA_real_,
                  test_pred_low = NA_real_, test_pred_high = NA_real_,
                  converged = FALSE))
    }
    list(name = name, fit_summary_fixed = fit$summary.fixed,
         dic = fit$dic$dic, waic = fit$waic$waic,
         test_truth = data_test$response,
         test_pred_mean = pred$mean, test_pred_sd = pred$sd,
         test_pred_low = pred$`0.025quant`,
         test_pred_high = pred$`0.975quant`,
         converged = TRUE)
  }
  
  results <- list()
  results$M1 <- fit_inla_test(formula_M1, "M1", "spde", panel_train_inla, panel_test_inla)
  results$M4 <- fit_inla_test(formula_M4, "M4", "car",  panel_train_inla, panel_test_inla)
  results$M5 <- fit_inla_test(formula_M5_simple, "M5", "none",
                              panel_train_inla, panel_test_inla)
  #  Coordinates for ML models  
  if (!("x" %in% colnames(panel_train_inla)))
    panel_train_inla$x <- coords[panel_train_inla$pixel_id, 1]
  if (!("y" %in% colnames(panel_train_inla)))
    panel_train_inla$y <- coords[panel_train_inla$pixel_id, 2]
  if (!("x" %in% colnames(panel_test_inla)))
    panel_test_inla$x <- coords[panel_test_inla$pixel_id, 1]
  if (!("y" %in% colnames(panel_test_inla)))
    panel_test_inla$y <- coords[panel_test_inla$pixel_id, 2]
  
  ml_feature_cols <- c(selected_covs, "x", "y", "DPT3_lag", "time")
  #   M3 LightGBM (validation on last 2 training years)  
  train_years_fit <- years_train[1:(length(years_train)-2)]
  train_years_val <- years_train[(length(years_train)-1):length(years_train)]
  tr_fit <- panel_train_inla[panel_train_inla$year %in% train_years_fit, ]
  tr_val <- panel_train_inla[panel_train_inla$year %in% train_years_val, ]
  lgb_fit <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data   = lgb.Dataset(as.matrix(tr_fit[, ml_feature_cols]), label = tr_fit$response),
    valids = list(val = lgb.Dataset(as.matrix(tr_val[, ml_feature_cols]),
                                    label = tr_val$response)),
    nrounds = 2000, early_stopping_rounds = 50, verbose = -1)
  results$M3 <- list(
    name = "M3", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = predict(lgb_fit, as.matrix(panel_test_inla[, ml_feature_cols])),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    best_iter = lgb_fit$best_iter)
  #  M6 Random Forest  
  rf_fit <- ranger::ranger(response ~ .,
                           data = panel_train_inla[, c(ml_feature_cols, "response")],
                           num.trees = 500, mtry = floor(sqrt(length(ml_feature_cols))),
                           min.node.size = 5, seed = 123)
  results$M6 <- list(
    name = "M6", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = predict(rf_fit,
                             data = panel_test_inla[, ml_feature_cols])$predictions,
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_)
   #   M7 Elastic Net  
  enet_fit <- cv.glmnet(as.matrix(panel_train_inla[, ml_feature_cols]),
                        panel_train_inla$response, alpha = 0.5, nfolds = 5)
  results$M7 <- list(
    name = "M7", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = as.numeric(predict(enet_fit,
                                        newx = as.matrix(panel_test_inla[, ml_feature_cols]),
                                        s = "lambda.min")),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    lambda_min = enet_fit$lambda.min)
  #   M8 GAMM  
  train_gam <- panel[panel$year %in% years_train, ]
  test_gam  <- panel[panel$year %in% years_test, ]
  gam_formula <- as.formula(paste(
    "DPT3 ~ s(year, bs='tp') + te(x, y, year, d=c(2,1), bs=c('tp','tp')) +",
    paste(selected_covs, collapse = " + "), "+ DPT3_lag"))
  gam_fit <- tryCatch(bam(gam_formula, data = train_gam, discrete = TRUE, nthreads = 4),
                      error = function(e) NULL)
  results$M8 <- list(
    name = "M8", dic = NA_real_, waic = NA_real_,
    test_truth = test_gam$DPT3,
    test_pred_mean = if (!is.null(gam_fit)) predict(gam_fit, newdata = test_gam)
    else rep(NA_real_, nrow(test_gam)),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    converged = !is.null(gam_fit))
  #  M2 Stacking (M1, M3, M7, M8)  
  val_fit_years <- years_train[1:(length(years_train)-1)]
  val_year      <- years_train[length(years_train)]
  panel_valfit <- panel_train_inla[panel_train_inla$year %in% val_fit_years, ]
  panel_val    <- panel_train_inla[panel_train_inla$year == val_year, ]
  
  val_M1 <- tryCatch({
    A_vf <- inla.spde.make.A(mesh, loc = as.matrix(panel_valfit[, c("x","y")]))
    A_v  <- inla.spde.make.A(mesh, loc = as.matrix(panel_val[,  c("x","y")]))
    ec   <- c("Intercept", "DPT3_lag", paste0(selected_covs, "_bin"), "time")
    s_vf <- inla.stack(data = list(response = panel_valfit$response), A = list(1, A_vf),
                       effects = list(panel_valfit[, ec], spatial = spde_index$spatial),
                       tag = "fit")
    s_v  <- inla.stack(data = list(response = rep(NA_real_, nrow(panel_val))),
                       A = list(1, A_v),
                       effects = list(panel_val[, ec], spatial = spde_index$spatial),
                       tag = "val")
    full_v <- inla.stack(s_vf, s_v)
    fit_v <- inla(formula_M1, data = inla.stack.data(full_v), family = "gaussian",
                  control.predictor = list(A = inla.stack.A(full_v), compute = TRUE),
                  control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                  verbose = FALSE)
    fit_v$summary.fitted.values[inla.stack.index(full_v, "val")$data, "mean"]
  }, error = function(e) rep(NA_real_, nrow(panel_val)))
  
  lgb_val <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data = lgb.Dataset(as.matrix(panel_valfit[, ml_feature_cols]),
                       label = panel_valfit$response),
    nrounds = results$M3$best_iter, verbose = -1)
  val_M3 <- predict(lgb_val, as.matrix(panel_val[, ml_feature_cols]))
  
  enet_val <- cv.glmnet(as.matrix(panel_valfit[, ml_feature_cols]),
                        panel_valfit$response, alpha = 0.5, nfolds = 5)
  val_M7 <- as.numeric(predict(enet_val,
                               newx = as.matrix(panel_val[, ml_feature_cols]),
                               s = "lambda.min"))
  
  train_gam_v <- panel[panel$year %in% val_fit_years, ]
  test_gam_v  <- panel_val
  gam_fit_v <- tryCatch(bam(gam_formula, data = train_gam_v, discrete = TRUE, nthreads = 4),
                        error = function(e) NULL)
  val_M8 <- (if (!is.null(gam_fit_v)) predict(gam_fit_v, newdata = test_gam_v)
  else rep(NA_real_, nrow(test_gam_v)))
  # QP weights (with fallback to inverse RMSE if validation fails)
  stack_weights <- tryCatch({
    P <- cbind(M1 = val_M1, M3 = val_M3, M7 = val_M7, M8 = val_M8)
    ok <- complete.cases(P) & is.finite(panel_val$response)
    if (sum(ok) < 100) stop("Too few complete validation rows")
    y <- panel_val$response[ok]
    P <- P[ok, , drop = FALSE]
    qp <- solve.QP(crossprod(P) + diag(1e-8, ncol(P)), crossprod(P, y),
                   cbind(rep(1, ncol(P)), diag(ncol(P))),
                   c(1, rep(0, ncol(P))), meq = 1)
    setNames(qp$solution, colnames(P))
  }, error = function(e) {
    cat("Validation-based stacking failed; using inverse RMSE fallback.\n")
    rmse_vals <- sapply(list(M1 = results$M1$test_pred_mean,
                             M3 = results$M3$test_pred_mean,
                             M7 = results$M7$test_pred_mean,
                             M8 = results$M8$test_pred_mean),
                        function(p) sqrt(mean((p - panel_test_inla$response)^2, na.rm = TRUE)))
    w <- (1 / rmse_vals) / sum(1 / rmse_vals)
    setNames(w, c("M1","M3","M7","M8"))
  })
  
  cat("Stacking weights (M1, M3, M7, M8):",
      paste(round(stack_weights, 3), collapse = ", "), "\n")
  
  results$M2 <- list(
    name = "M2", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = stack_weights["M1"] * results$M1$test_pred_mean +
      stack_weights["M3"] * results$M3$test_pred_mean +
      stack_weights["M7"] * results$M7$test_pred_mean +
      stack_weights["M8"] * results$M8$test_pred_mean,
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    stack_weights = stack_weights)
  #   COMPARISON TABLE + BEST MODEL
  score_model <- function(r) {
    if (is.null(r$test_pred_mean) || is.null(r$test_truth)) return(NULL)
    err <- r$test_pred_mean - r$test_truth
    data.frame(model = r$name,
               test_RMSE = sqrt(mean(err^2, na.rm = TRUE)),
               test_MAE  = mean(abs(err),   na.rm = TRUE),
               DIC  = if (!is.null(r$dic))  r$dic  else NA_real_,
               WAIC = if (!is.null(r$waic)) r$waic else NA_real_,
               stringsAsFactors = FALSE)
  }
  
  all_models <- c("M1","M2","M3","M4","M5","M6","M7","M8")
  comparison_table <- bind_rows(lapply(results[all_models], score_model)) |>
    filter(!is.na(test_RMSE)) |>
    arrange(test_RMSE)
  print(comparison_table)
  
  best_model_name <- comparison_table$model[1]
  cat("\n[BEST MODEL]", best_model_name, "\n")
  
  best_info <- list(
    best_model_name  = best_model_name,
    best_formula     = if (best_model_name %in% names(model_formulas))
      model_formulas[[best_model_name]] else NULL,
    selected_covs    = selected_covs,
    stack_weights    = if (best_model_name == "M2") results$M2$stack_weights else NULL,
    comparison_table = comparison_table)
  #  DPT3 FORECAST (uses the winning model from Chunk 5)
   # Branches on `best_model_name`. Recursive forecast uses the winning
  # model, collects `forecast_rasters_dpt3` and `uncertainty_rasters_dpt3`.
  
  feature_cols <- c(selected_covs, "x", "y", "DPT3_lag", "time")
  
  sigma_hat <- sd(
    results[[best_model_name]]$test_pred_mean -
      results[[best_model_name]]$test_truth, na.rm = TRUE)
  cat("sigma_hat (from", best_model_name, "test residuals) =",
      round(sigma_hat, 6), "\n")
  
  read_cov_year <- function(nm, yr) {
    spec   <- covariate_defs[[nm]]
    src_yr <- if (yr <= 2025) yr else 2025
    if (spec$is_static)
      return(values(all_standardized[[spec$std_key]][[1]])[valid_cells])
    r   <- all_standardized[[spec$std_key]]
    yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
    idx <- match(src_yr, yrs)
    if (is.na(idx)) idx <- which.min(abs(yrs - src_yr))
    values(r[[idx]])[valid_cells]
  }
  
  last_yr   <- max(DPT3_years_hist)
  lag_last  <- panel[panel$year == last_yr, c("pixel_id", "DPT3")]
  current_lag <- rep(NA_real_, n_pix)
  current_lag[lag_last$pixel_id] <- lag_last$DPT3
  if (anyNA(current_lag))
    current_lag[is.na(current_lag)] <- median(current_lag, na.rm = TRUE)
   #  Branch 1: M1, M4, M5 (INLA)  
  if (best_model_name %in% c("M1", "M4", "M5")) {
    cat("Forecasting with", best_model_name, "(INLA)...\n")
    formula_win <- model_formulas[[best_model_name]]
    hist_win <- panel[panel$year %in% DPT3_years_hist, ]
    hist_win$Intercept <- 1; hist_win$response <- hist_win$DPT3
    for (v in selected_covs) {
      bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
      hist_win[[paste0(v, "_bin")]] <- vapply(hist_win[[v]],
                                              function(x) bv[which.min(abs(bv - x))], numeric(1))
    }
    if (best_model_name == "M1") {
      A_hist <- inla.spde.make.A(mesh, loc = as.matrix(hist_win[, c("x","y")]))
      ec     <- c("Intercept", "DPT3_lag",
                  paste0(selected_covs, "_bin"), "time")
      s_hist <- inla.stack(data = list(response = hist_win$response),
                           A = list(1, A_hist),
                           effects = list(hist_win[, ec], spatial = spde_index$spatial),
                           tag = "hist")
      fit_win <- inla(formula_win, data = inla.stack.data(s_hist), family = "gaussian",
                      control.predictor = list(A = inla.stack.A(s_hist), compute = TRUE),
                      control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                      verbose = FALSE)
    } else {
      fit_win <- inla(formula_win, data = hist_win, family = "gaussian",
                      control.predictor = list(compute = TRUE),
                      control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                      verbose = FALSE)
    }
    forecast_rasters_dpt3    <- list()
    uncertainty_rasters_dpt3 <- list()
    for (yr in forecast_years) {
      cat("Forecasting", yr, "\n")
      pred_df <- data.frame(
        pixel_id = seq_len(n_pix),
        x = coords[,1], y = coords[,2],
        year = yr, year_id = yr - min_year + 1,
        time = yr - min_year,
        Intercept = 1, DPT3_lag = current_lag)
      for (nm in names(covariate_defs)) pred_df[[nm]] <- read_cov_year(nm, yr)
      for (v  in selected_covs) {
        bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
        pred_df[[paste0(v, "_bin")]] <- vapply(pred_df[[v]],
                                               function(x) bv[which.min(abs(bv - x))], numeric(1))
      }
      if (best_model_name == "M1") {
        A_new <- inla.spde.make.A(mesh, loc = as.matrix(pred_df[, c("x","y")]))
        ec    <- c("Intercept", "DPT3_lag",
                   paste0(selected_covs, "_bin"), "time")
        s_new <- inla.stack(data = list(response = rep(NA_real_, n_pix)),
                            A = list(1, A_new),
                            effects = list(pred_df[, ec], spatial = spde_index$spatial),
                            tag = "pred")
        full <- inla.stack(s_hist, s_new)
        pr <- inla(formula_win, data = inla.stack.data(full), family = "gaussian",
                   control.predictor = list(A = inla.stack.A(full), compute = TRUE),
                   control.mode = list(theta = fit_win$mode$theta, restart = FALSE),
                   control.inla  = list(strategy = "gaussian", int.strategy = "eb"),
                   verbose = FALSE)
        pv <- pr$summary.fitted.values[inla.stack.index(full, "pred")$data, "mean"]
      } else {
        combined <- bind_rows(
          hist_win[, c("response","Intercept","DPT3_lag","time",
                       paste0(selected_covs,"_bin"))],
          pred_df[, c("Intercept","DPT3_lag","time",
                      paste0(selected_covs,"_bin"))] |> mutate(response = NA_real_))
        pr <- inla(formula_win, data = combined, family = "gaussian",
                   control.predictor = list(compute = TRUE),
                   control.mode = list(theta = fit_win$mode$theta, restart = FALSE),
                   control.inla  = list(strategy = "gaussian", int.strategy = "eb"),
                   verbose = FALSE)
        pv <- pr$summary.fitted.values[(nrow(hist_win)+1):(nrow(hist_win)+n_pix), "mean"]
      }
      pv <- pmax(pmin(pv, 1), 0)
      
      r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pv
      names(r_mean) <- paste0("ETH_DPT3_", yr)
      forecast_rasters_dpt3[[as.character(yr)]] <- r_mean
      
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_DPT3_sd_",    yr)
      names(r_lower) <- paste0("ETH_DPT3_lower_", yr)
      names(r_upper) <- paste0("ETH_DPT3_upper_", yr)
      uncertainty_rasters_dpt3[[as.character(yr)]] <- list(
        sd = r_sd, lower = r_lower, upper = r_upper)
      current_lag <- pv
    }
  }
  #   Branch 2: M3 (LightGBM) 
  if (best_model_name == "M3") {
    cat("Forecasting with M3 (LightGBM)...\n")
    hist_win <- panel[panel$year %in% DPT3_years_hist, ]
    if (!("x" %in% colnames(hist_win))) hist_win$x <- coords[hist_win$pixel_id, 1]
    if (!("y" %in% colnames(hist_win))) hist_win$y <- coords[hist_win$pixel_id, 2]
    fit_years <- years_train[1:(length(years_train)-2)]
    val_years <- tail(years_train, 2)
    lgb_final <- lgb.train(
      params = list(objective = "regression", metric = "rmse",
                    learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
      data   = lgb.Dataset(as.matrix(hist_win[hist_win$year %in% fit_years, feature_cols]),
                           label = hist_win$DPT3[hist_win$year %in% fit_years]),
      valids = list(val = lgb.Dataset(as.matrix(hist_win[hist_win$year %in% val_years, feature_cols]),
                                      label = hist_win$DPT3[hist_win$year %in% val_years])),
      nrounds = 2000, early_stopping_rounds = 50, verbose = -1)
    forecast_rasters_dpt3    <- list()
    uncertainty_rasters_dpt3 <- list()
    for (yr in forecast_years) {
      cat("Forecasting", yr, "\n")
      feat <- matrix(NA, n_pix, length(feature_cols),
                     dimnames = list(NULL, feature_cols))
      feat[, "x"] <- coords[,1]; feat[, "y"] <- coords[,2]
      feat[, "time"] <- yr - min_year
      feat[, "DPT3_lag"] <- current_lag
      for (v in selected_covs) feat[, v] <- read_cov_year(v, yr)
      pv <- predict(lgb_final, as.matrix(feat))
      pv <- pmax(pmin(pv, 1), 0)
      
      r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pv
      names(r_mean) <- paste0("ETH_DPT3_", yr)
      forecast_rasters_dpt3[[as.character(yr)]] <- r_mean
      
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_DPT3_sd_",    yr)
      names(r_lower) <- paste0("ETH_DPT3_lower_", yr)
      names(r_upper) <- paste0("ETH_DPT3_upper_", yr)
      uncertainty_rasters_dpt3[[as.character(yr)]] <- list(
        sd = r_sd, lower = r_lower, upper = r_upper)
      current_lag <- pv
    }
  }
 #   Branch 3: M6 (Random Forest) 
  if (best_model_name == "M6") {
    cat("Forecasting with M6 (Random Forest)...\n")
    hist_win <- panel[panel$year %in% DPT3_years_hist, ]
    if (!("x" %in% colnames(hist_win))) hist_win$x <- coords[hist_win$pixel_id, 1]
    if (!("y" %in% colnames(hist_win))) hist_win$y <- coords[hist_win$pixel_id, 2]
    rf_final <- ranger::ranger(
      as.formula(paste("DPT3 ~", paste(feature_cols, collapse = " + "))),
      data = hist_win, num.trees = 1000, seed = 123)
    forecast_rasters_dpt3    <- list()
    uncertainty_rasters_dpt3 <- list()
    for (yr in forecast_years) {
      feat <- data.frame(x = coords[,1], y = coords[,2],
                         time = yr - min_year, DPT3_lag = current_lag)
      for (v in selected_covs) feat[[v]] <- read_cov_year(v, yr)
      pv <- predict(rf_final, data = feat[, feature_cols])$predictions
      pv <- pmax(pmin(pv, 1), 0)
      
      r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pv
      names(r_mean) <- paste0("ETH_DPT3_", yr)
      forecast_rasters_dpt3[[as.character(yr)]] <- r_mean
      
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_DPT3_sd_",    yr)
      names(r_lower) <- paste0("ETH_DPT3_lower_", yr)
      names(r_upper) <- paste0("ETH_DPT3_upper_", yr)
      uncertainty_rasters_dpt3[[as.character(yr)]] <- list(
        sd = r_sd, lower = r_lower, upper = r_upper)
      current_lag <- pv
    }
  }
   #   Branch 4: M7 (Elastic Net)  
  if (best_model_name == "M7") {
    cat("Forecasting with M7 (Elastic Net)...\n")
    hist_win <- panel[panel$year %in% DPT3_years_hist, ]
    if (!("x" %in% colnames(hist_win))) hist_win$x <- coords[hist_win$pixel_id, 1]
    if (!("y" %in% colnames(hist_win))) hist_win$y <- coords[hist_win$pixel_id, 2]
    enet_final <- cv.glmnet(as.matrix(hist_win[, feature_cols]),
                            hist_win$DPT3, alpha = 0.5, nfolds = 5)
    forecast_rasters_dpt3    <- list()
    uncertainty_rasters_dpt3 <- list()
    for (yr in forecast_years) {
      feat <- data.frame(x = coords[,1], y = coords[,2],
                         time = yr - min_year, DPT3_lag = current_lag)
      for (v in selected_covs) feat[[v]] <- read_cov_year(v, yr)
      pv <- as.numeric(predict(enet_final,
                               newx = as.matrix(feat[, feature_cols]),
                               s = "lambda.min"))
      pv <- pmax(pmin(pv, 1), 0)
      
      r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pv
      names(r_mean) <- paste0("ETH_DPT3_", yr)
      forecast_rasters_dpt3[[as.character(yr)]] <- r_mean
      
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_DPT3_sd_",    yr)
      names(r_lower) <- paste0("ETH_DPT3_lower_", yr)
      names(r_upper) <- paste0("ETH_DPT3_upper_", yr)
      uncertainty_rasters_dpt3[[as.character(yr)]] <- list(
        sd = r_sd, lower = r_lower, upper = r_upper)
      current_lag <- pv
    }
  }
   #   Branch 5: M8 (GAMM)  
  if (best_model_name == "M8") {
    cat("Forecasting with M8 (GAMM)...\n")
    hist_win <- panel[panel$year %in% DPT3_years_hist, ]
    if (!("x" %in% colnames(hist_win))) hist_win$x <- coords[hist_win$pixel_id, 1]
    if (!("y" %in% colnames(hist_win))) hist_win$y <- coords[hist_win$pixel_id, 2]
    gam_final <- bam(gam_formula, data = hist_win, discrete = TRUE, nthreads = 4)
    forecast_rasters_dpt3    <- list()
    uncertainty_rasters_dpt3 <- list()
    for (yr in forecast_years) {
      feat <- data.frame(x = coords[,1], y = coords[,2],
                         year = yr, time = yr - min_year, DPT3_lag = current_lag)
      for (v in selected_covs) feat[[v]] <- read_cov_year(v, yr)
      pv <- as.numeric(predict(gam_final, newdata = feat))
      pv <- pmax(pmin(pv, 1), 0)
      
      r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pv
      names(r_mean) <- paste0("ETH_DPT3_", yr)
      forecast_rasters_dpt3[[as.character(yr)]] <- r_mean
      
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_DPT3_sd_",    yr)
      names(r_lower) <- paste0("ETH_DPT3_lower_", yr)
      names(r_upper) <- paste0("ETH_DPT3_upper_", yr)
      uncertainty_rasters_dpt3[[as.character(yr)]] <- list(
        sd = r_sd, lower = r_lower, upper = r_upper)
      current_lag <- pv
    }
  }
  #   Branch 6: M2 (Stacking ensemble)  
  if (best_model_name == "M2") {
    cat("Forecasting with M2 (Stacking ensemble)...\n")
    # Reuse the fitted sub-models in `results` and `lgb_fit`/`enet_fit`/`gam_fit`
    forecast_one_sub <- function(model_name) {
      sub_forecasts <- list()
      lag <- current_lag
      if (model_name == "M1") {
        hist_win <- panel[panel$year %in% DPT3_years_hist, ]
        hist_win$Intercept <- 1; hist_win$response <- hist_win$DPT3
        for (v in selected_covs) {
          bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
          hist_win[[paste0(v, "_bin")]] <- vapply(hist_win[[v]],
                                                  function(x) bv[which.min(abs(bv - x))], numeric(1))
        }
        A_hist <- inla.spde.make.A(mesh, loc = as.matrix(hist_win[, c("x","y")]))
        ec <- c("Intercept", "DPT3_lag", paste0(selected_covs, "_bin"), "time")
        s_hist <- inla.stack(data = list(response = hist_win$response),
                             A = list(1, A_hist),
                             effects = list(hist_win[, ec], spatial = spde_index$spatial),
                             tag = "hist")
        fit_win <- inla(model_formulas$M1, data = inla.stack.data(s_hist),
                        family = "gaussian",
                        control.predictor = list(A = inla.stack.A(s_hist), compute = TRUE),
                        control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                        verbose = FALSE)
        for (yr in forecast_years) {
          pred_df <- data.frame(Intercept = 1, DPT3_lag = lag,
                                time = yr - min_year)
          for (v in selected_covs) {
            vals <- read_cov_year(v, yr)
            bv   <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
            pred_df[[paste0(v, "_bin")]] <- vapply(vals,
                                                   function(x) bv[which.min(abs(bv - x))], numeric(1))
          }
          A_new <- inla.spde.make.A(mesh, loc = coords)
          s_new <- inla.stack(data = list(response = rep(NA_real_, n_pix)),
                              A = list(1, A_new),
                              effects = list(pred_df[, ec], spatial = spde_index$spatial),
                              tag = "pred")
          full <- inla.stack(s_hist, s_new)
          pr <- inla(model_formulas$M1, data = inla.stack.data(full), family = "gaussian",
                     control.predictor = list(A = inla.stack.A(full), compute = TRUE),
                     control.mode = list(theta = fit_win$mode$theta, restart = FALSE),
                     control.inla  = list(strategy = "gaussian", int.strategy = "eb"),
                     verbose = FALSE)
          pv <- pr$summary.fitted.values[inla.stack.index(full, "pred")$data, "mean"]
          sub_forecasts[[as.character(yr)]] <- pv
          lag <- pv
        }
      } else if (model_name == "M3") {
        for (yr in forecast_years) {
          feat <- data.frame(x = coords[,1], y = coords[,2],
                             time = yr - min_year, DPT3_lag = lag)
          for (v in selected_covs) feat[[v]] <- read_cov_year(v, yr)
          pv <- predict(lgb_fit, as.matrix(feat[, feature_cols]))
          sub_forecasts[[as.character(yr)]] <- pv
          lag <- pv
        }
      } else if (model_name == "M7") {
        for (yr in forecast_years) {
          feat <- data.frame(x = coords[,1], y = coords[,2],
                             time = yr - min_year, DPT3_lag = lag)
          for (v in selected_covs) feat[[v]] <- read_cov_year(v, yr)
          pv <- as.numeric(predict(enet_fit, newx = as.matrix(feat[, feature_cols]),
                                   s = "lambda.min"))
          sub_forecasts[[as.character(yr)]] <- pv
          lag <- pv
        }
      } else if (model_name == "M8") {
        hist_win <- panel[panel$year %in% DPT3_years_hist, ]
        if (!("x" %in% colnames(hist_win))) hist_win$x <- coords[hist_win$pixel_id, 1]
        if (!("y" %in% colnames(hist_win))) hist_win$y <- coords[hist_win$pixel_id, 2]
        gam_final <- bam(gam_formula, data = hist_win, discrete = TRUE, nthreads = 4)
        for (yr in forecast_years) {
          feat <- data.frame(x = coords[,1], y = coords[,2],
                             year = yr, time = yr - min_year, DPT3_lag = lag)
          for (v in selected_covs) feat[[v]] <- read_cov_year(v, yr)
          pv <- as.numeric(predict(gam_final, newdata = feat))
          sub_forecasts[[as.character(yr)]] <- pv
          lag <- pv
        }
      }
      sub_forecasts
    }
    
    fc_M1 <- forecast_one_sub("M1")
    fc_M3 <- forecast_one_sub("M3")
    fc_M7 <- forecast_one_sub("M7")
    fc_M8 <- forecast_one_sub("M8")
    
    forecast_rasters_dpt3    <- list()
    uncertainty_rasters_dpt3 <- list()
    for (yr in forecast_years) {
      key <- as.character(yr)
      pv <- stack_weights["M1"] * fc_M1[[key]] +
        stack_weights["M3"] * fc_M3[[key]] +
        stack_weights["M7"] * fc_M7[[key]] +
        stack_weights["M8"] * fc_M8[[key]]
      pv <- pmax(pmin(pv, 1), 0)
      
      r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pv
      names(r_mean) <- paste0("ETH_DPT3_", yr)
      forecast_rasters_dpt3[[key]] <- r_mean
      
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_DPT3_sd_",    yr)
      names(r_lower) <- paste0("ETH_DPT3_lower_", yr)
      names(r_upper) <- paste0("ETH_DPT3_upper_", yr)
      uncertainty_rasters_dpt3[[key]] <- list(sd = r_sd, lower = r_lower, upper = r_upper)
    }
  }
  
  cat("\nForecasts complete for", length(forecast_years), "years, using",
      best_model_name, ".\n")
  #   DPT3 STANDARDISATION
  scaling_method <- "standard"
  scaling_suffix <- if (scaling_method == "standard") "standardized" else "minmax"
  skew_threshold <- 1.0
  cap_lower      <- -5
  cap_upper      <-  5
  cap_flag       <- TRUE
  years          <- 2000:2030
  
  scale_vector <- function(x, method, params) {
    if (method == "standard")    (x - params$mean) / params$sd
    else if (method == "minmax") (x - params$min) / (params$max - params$min)
    else stop("Unknown scaling method")
  }
  cap_vector <- function(x, lower, upper) {
    x[x < lower] <- lower; x[x > upper] <- upper; x
  }
  
  dpt3_standardized <- list()
  
  for (yr in years) {
    r <- NULL
    if (yr %in% DPT3_years_hist) {
      r <- DPT3_stack[[match(yr, DPT3_years_hist)]]
    } else if (exists("forecast_rasters_dpt3") &&
               !is.null(forecast_rasters_dpt3[[as.character(yr)]])) {
      r <- forecast_rasters_dpt3[[as.character(yr)]]
    }
    if (is.null(r)) { warning("No raster for ", yr, " — skipping."); next }
    
    vals  <- values(r, mat = FALSE)
    valid <- !is.na(vals)
    if (!any(valid)) { warning("No valid pixels in ", yr, " — skipping."); next }
    orig_vals <- vals[valid]
    
    skew_val          <- skewness(orig_vals, na.rm = TRUE)
    transform_applied <- "none"
    if (abs(skew_val) > skew_threshold) {
      vals_trans        <- log1p(vals)
      transform_applied <- "log1p"
    } else {
      vals_trans <- vals
    }
    trans_vals <- vals_trans[valid]
    
    if (scaling_method == "standard") {
      scale_params <- list(mean = mean(trans_vals, na.rm = TRUE),
                           sd   = sd(trans_vals,   na.rm = TRUE))
    } else {
      scale_params <- list(min = min(trans_vals, na.rm = TRUE),
                           max = max(trans_vals, na.rm = TRUE))
    }
    vals_scaled        <- vals_trans
    vals_scaled[valid] <- scale_vector(vals_trans[valid], scaling_method, scale_params)
    
    vals_capped        <- vals_scaled
    cap_applied        <- cap_flag
    if (cap_flag)
      vals_capped[valid] <- cap_vector(vals_scaled[valid], cap_lower, cap_upper)
    
    r_out <- r
    values(r_out) <- vals_capped
    names(r_out)  <- paste0("ETH_DPT3_", yr,
                            if (transform_applied != "none") "_log1p" else "",
                            "_", scaling_suffix,
                            if (cap_applied) "_capped" else "")
    dpt3_standardized[[as.character(yr)]] <- r_out
    
    rm(r, r_out, vals, vals_trans, vals_scaled, vals_capped,
       trans_vals, orig_vals); gc()
  }
  
  cat("\nStandardised rasters for", length(dpt3_standardized), "years.\n")
 #  SUMMARY (in memory)
  dpt3_summary <- bind_rows(lapply(names(dpt3_standardized), function(yr) {
    r <- dpt3_standardized[[yr]]
    v <- values(r)[valid_cells]; v <- v[is.finite(v)]
    if (!length(v)) return(NULL)
    data.frame(year = as.integer(yr), mean = mean(v), sd = sd(v),
               min = min(v), max = max(v), n_valid = length(v))
  }))
  cat("\nPer-year standardised summary:\n")
  print(dpt3_summary, row.names = FALSE)
  
  dpt3_forecast_summary <- bind_rows(lapply(names(forecast_rasters_dpt3), function(yr) {
    r <- forecast_rasters_dpt3[[yr]]
    v <- values(r)[valid_cells]; v <- v[is.finite(v)]
    if (!length(v)) return(NULL)
    data.frame(year = as.integer(yr), mean = mean(v), sd = sd(v),
               min = min(v), max = max(v))
  }))
  cat("\nForecast summary (mean / SD / min / max):\n")
  print(dpt3_forecast_summary, row.names = FALSE)
  
  dpt3_metadata <- list(
    variable             = "DPT3 Coverage",
    description          = "Standardised DPT3 covariate for Ethiopia, 2000-2030",
    source               = "GBD 5km resolution",
    historical_years     = DPT3_years_hist,
    forecast_years       = forecast_years,
    training_years       = years_train,
    test_years           = years_test,
    selected_covariates  = selected_covs,
    vif_values           = vif_vals,
    dropped_by_correlation = dropped_for_corr,
    best_model           = best_model_name,
    comparison_table     = comparison_table,
    stack_weights        = if (best_model_name == "M2") as.list(stack_weights) else NULL,
    sigma_hat            = sigma_hat,
    standardisation      = list(method    = scaling_method,
                                transform = "per-year skewness",
                                skew_threshold = skew_threshold,
                                cap_applied = cap_flag,
                                cap_lower = cap_lower,
                                cap_upper = cap_upper),
    summary              = dpt3_summary,
    forecast_summary     = dpt3_forecast_summary)
 #   FINAL STATE
  cat("\n=== DPT3 PIPELINE COMPLETE ===\n")
  cat("Objects in memory:\n")
  cat("  panel                  :", nrow(panel),            "rows\n")
  cat("  panel_train_inla       :", nrow(panel_train_inla), "rows\n")
  cat("  panel_test_inla        :", nrow(panel_test_inla),  "rows\n")
  cat("  results (M1..M8)       :", length(results),        "models\n")
  cat("  comparison_table       :", nrow(comparison_table), "rows\n")
  cat("  best_model_name        :", best_model_name,        "\n")
  cat("  selected_covs          :", paste(selected_covs, collapse = ", "), "\n")
  cat("  stack_weights (if M2)  :",
      if (exists("stack_weights")) paste(round(stack_weights, 3), collapse = ", ")
      else "n/a", "\n")
  cat("  sigma_hat              :", round(sigma_hat, 6), "\n")
  cat("  mesh / spde / spde_index / graph / pixel_to_car : available\n")
  cat("  lgb_fit, rf_fit, enet_fit, gam_fit : available\n")
  cat("  forecast_rasters_dpt3        :", length(forecast_rasters_dpt3),   "SpatRasters\n")
  cat("  uncertainty_rasters_dpt3     :", length(uncertainty_rasters_dpt3),"entries\n")
  cat("  dpt3_standardized            :", length(dpt3_standardized),      "SpatRasters\n")
  cat("  dpt3_summary                 :", nrow(dpt3_summary),             "rows\n")
  cat("  dpt3_forecast_summary        :", nrow(dpt3_forecast_summary),    "rows\n")
  cat("  dpt3_metadata                : 1 named list\n")

  
  #----   10. Exclusive breast feeding   ----
  
 #  EBF SETUP
  # Fixes:
  #   1. Portable path via data_root.
  #   2. find_year_file matches ETH_EBF_YYYY[_suffix].tif.
  #   3. get_cov_vals uses seq_along(valid_cells).
   EBF_dir <- file.path(cfg$gbd_root, "ebf")
  
  if (!exists("all_standardized") || length(all_standardized) == 0)
    stop("`all_standardized` not found.", call. = FALSE)
  if (!dir.exists(EBF_dir))
    stop("`EBF_dir` does not exist: ", EBF_dir, call. = FALSE)
  
  EBF_prefix <- "ETH_EBF_"
  
  find_year_file <- function(prefix, year, dir) {
    pat <- paste0("^ETH_", prefix, "_", year, "[^/]*\\.tif$")
    hits <- list.files(dir, pattern = pat, full.names = TRUE, ignore.case = TRUE)
    if (!length(hits)) return(NA_character_)
    sort(hits)[1]
  }
  avail_years <- sort(unique(
    as.numeric(sub(".*_(\\d{4})[^/]*\\.tif$", "\\1",
                   list.files(EBF_dir, pattern = "EBF", ignore.case = TRUE)))
  ))
  avail_years <- avail_years[!is.na(avail_years) & avail_years <= 2017]
  if (!length(avail_years))
    stop("No historical EBF files found (<= 2017).", call. = FALSE)
  EBF_years_hist <- avail_years
  n_years   <- length(EBF_years_hist)
  train_idx <- 1:floor(0.8 * n_years)
  test_idx  <- (floor(0.8 * n_years) + 1):n_years
  years_train <- EBF_years_hist[train_idx]
  years_test  <- EBF_years_hist[test_idx]
  if (!length(years_test))
    stop("Test years empty; need at least 20% of years for testing.", call. = FALSE)
  
  forecast_years <- (max(EBF_years_hist) + 1):2030
  min_year       <- min(EBF_years_hist)
  n_bins         <- 30
  set.seed(20260829)
   covariate_defs <- list(
    educ  = list(std_key = "educ",  is_static = FALSE),
    ntl   = list(std_key = "ntl",   is_static = FALSE),
    built = list(std_key = "built", is_static = FALSE),
    smod  = list(std_key = "smod",  is_static = FALSE)
  )
   missing_keys <- character(0)
  for (nm in names(covariate_defs))
    if (!covariate_defs[[nm]]$std_key %in% names(all_standardized))
      missing_keys <- c(missing_keys, covariate_defs[[nm]]$std_key)
  if (length(missing_keys))
    stop("Missing from `all_standardized`: ",
         paste(unique(missing_keys), collapse = ", "), call. = FALSE)
  
  EBF_files <- vapply(EBF_years_hist,
                      function(y) find_year_file("EBF", y, EBF_dir),
                      character(1))
  missing_EBF <- EBF_years_hist[is.na(EBF_files)]
  if (length(missing_EBF))
    stop("Missing EBF rasters for years: ",
         paste(missing_EBF, collapse = ", "),
         " in ", EBF_dir, call. = FALSE)
  
  EBF_stack   <- rast(EBF_files)
  template    <- EBF_stack[[1]]
  valid_cells <- which(!is.na(values(template)))
  coords      <- xyFromCell(template, valid_cells)
  n_pix       <- length(valid_cells)
  EBF_vals    <- values(EBF_stack)[valid_cells, , drop = FALSE]
  
  get_cov_vals <- function(r, wanted) {
    yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
    idx <- match(wanted, yrs)
    if (any(is.na(idx)))
      stop("Missing years: ",
           paste(wanted[is.na(idx)], collapse = ", "), call. = FALSE)
    values(r[[idx]])[seq_along(valid_cells), , drop = FALSE]
  }
  
  cov_vals <- list(); cov_is_static <- list()
  for (nm in names(covariate_defs)) {
    spec <- covariate_defs[[nm]]
    r    <- all_standardized[[spec$std_key]]
    if (spec$is_static) {
      cov_vals[[nm]]      <- values(r[[1]])[valid_cells]
      cov_is_static[[nm]] <- TRUE
    } else {
      cov_vals[[nm]]      <- get_cov_vals(r, EBF_years_hist)
      cov_is_static[[nm]] <- FALSE
    }
  }
  #  EBF HISTORICAL PANEL + VIF + CORRELATION
  # Uses EBF_stack / EBF_vals / cov_vals from Chunk 103.
  #   Panel  
  panel_list <- vector("list", length(EBF_years_hist))
  for (i in seq_along(EBF_years_hist)) {
    d <- data.frame(pixel_id = seq_len(n_pix),
                    x = coords[, 1], y = coords[, 2],
                    year = EBF_years_hist[i],
                    EBF = EBF_vals[, i])
    for (nm in names(cov_vals))
      d[[nm]] <- if (cov_is_static[[nm]]) cov_vals[[nm]] else cov_vals[[nm]][, i]
    panel_list[[i]] <- d
  }
  panel <- bind_rows(panel_list) |> filter(!is.na(EBF))
  for (nm in names(cov_vals)) panel <- panel[!is.na(panel[[nm]]), ]
  
  panel <- panel |>
    group_by(pixel_id) |> arrange(year, .by_group = TRUE) |>
    mutate(EBF_lag = dplyr::lag(EBF)) |> ungroup() |>
    filter(!is.na(EBF_lag))
  panel$year_id <- match(panel$year, sort(unique(panel$year)))
  panel$time    <- panel$year - min_year
  
  cat("Panel rows:", nrow(panel), "\n")
  #  VIF (single year)  
  cat("\n--- VIF selection ---\n")
  all_cov_names <- names(covariate_defs)
  safe_year <- years_train[2]
  if (is.na(safe_year) || !(safe_year %in% unique(panel$year))) {
    safe_year <- years_train[length(years_train)]
    if (!(safe_year %in% unique(panel$year)))
      safe_year <- intersect(unique(panel$year), years_train)[1]
  }
  cat("VIF year:", safe_year, "\n")
  
  vif_data <- panel[panel$year == safe_year, all_cov_names, drop = FALSE] |> na.omit()
  if (nrow(vif_data) > 10000)
    vif_data <- vif_data[sample.int(nrow(vif_data), 10000), , drop = FALSE]
  
  vif_model <- lm(scale(vif_data[[1]]) ~ ., data = vif_data)
  vif_vals  <- car::vif(vif_model)
  selected_covs <- names(vif_vals)[vif_vals <= 10]
   #  Correlation pruning  
  cat("\n--- Correlation selection ---\n")
  cor_matrix <- cor(vif_data, use = "pairwise.complete.obs")
  high_pairs <- which(abs(cor_matrix) > 0.8 & abs(cor_matrix) < 1, arr.ind = TRUE)
  dropped_for_corr <- character(0)
  if (nrow(high_pairs)) {
    for (i in seq_len(nrow(high_pairs))) {
      r1 <- rownames(cor_matrix)[high_pairs[i, 1]]
      r2 <- colnames(cor_matrix)[high_pairs[i, 2]]
      if (r1 < r2 && r1 %in% selected_covs && r2 %in% selected_covs) {
        drop <- if (vif_vals[r1] >= vif_vals[r2]) r1 else r2
        dropped_for_corr <- union(dropped_for_corr, drop)
      }
    }
    selected_covs <- setdiff(selected_covs, dropped_for_corr)
  }
  cat(sprintf("\n[SELECTION] Final (%d): %s\n",
              length(selected_covs), paste(selected_covs, collapse = ", ")))
 #   SPLIT, BINNING, MESH, CAR GRAPH, FORMULAS
  panel_train_inla <- panel[panel$year %in% years_train, ]
  panel_test_inla  <- panel[panel$year %in% years_test, ]
  
  for (v in selected_covs) {
    panel_train_inla[[paste0(v, "_bin")]] <-
      inla.group(panel_train_inla[[v]], n = n_bins, method = "quantile")
    bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
    panel_test_inla[[paste0(v, "_bin")]] <- vapply(
      panel_test_inla[[v]], function(x) bv[which.min(abs(bv - x))], numeric(1))
  }
  panel_train_inla$Intercept <- 1
  panel_test_inla$Intercept  <- 1
  panel_train_inla$response  <- panel_train_inla$EBF
  panel_test_inla$response   <- panel_test_inla$EBF
  cat("Train rows:", nrow(panel_train_inla),
      "| Test rows:", nrow(panel_test_inla), "\n")
 #  SPDE mesh  
  set.seed(123)
  coords_mesh <- as.matrix(unique(panel[, c("x", "y")]))
  if (nrow(coords_mesh) > 3000L)
    coords_mesh <- coords_mesh[sample.int(nrow(coords_mesh), 3000L), ]
  mesh <- fm_mesh_2d_inla(loc = coords_mesh,
                          max.edge = c(120000, 300000),
                          cutoff = 30000, offset = c(200000, 400000))
  spde <- inla.spde2.pcmatern(mesh, alpha = 2,
                              prior.range = c(100000, 0.5),
                              prior.sigma = c(1, 0.01), constr = TRUE)
  spde_index <- inla.spde.make.index("spatial", n.spde = spde$n.spde)
  cat("Mesh nodes:", mesh$n, "\n")
 #   CAR graph  
  set.seed(123)
  coords_car <- as.matrix(unique(panel[, c("x", "y")]))
  if (nrow(coords_car) > 3000L)
    coords_car <- coords_car[sample.int(nrow(coords_car), 3000L), ]
  nb         <- spdep::dnearneigh(coords_car, d1 = 0, d2 = 50000)
  adj_matrix <- spdep::nb2mat(nb, style = "B", zero.policy = TRUE)
  graph      <- Matrix::Matrix(adj_matrix, sparse = TRUE)
  
  car_coords_df <- as.data.frame(coords_car)
  colnames(car_coords_df) <- c("x", "y")
  car_coords_df$graph_index <- seq_len(nrow(car_coords_df))
  pixel_coords <- panel[, c("pixel_id", "x", "y")] |> distinct()
  pixel_to_car <- left_join(pixel_coords, car_coords_df, by = c("x", "y")) |>
    filter(!is.na(graph_index))
  cat("CAR graph nodes:", nrow(graph), "\n")
 #  Formulas (linear time, no AR(1))  
  rw2_terms <- paste(
    paste0("f(", selected_covs, "_bin, model='rw2', scale.model=TRUE, constr=TRUE)"),
    collapse = " + ")
 panel_train_inla <- left_join(panel_train_inla, pixel_to_car, by = "pixel_id")
  panel_test_inla  <- left_join(panel_test_inla,  pixel_to_car, by = "pixel_id")
  formula_M1 <- as.formula(paste(
    "response ~ -1 + Intercept + EBF_lag +", rw2_terms,
    "+ f(spatial, model=spde) + time"))
  
  formula_M4 <- as.formula(paste(
    "response ~ -1 + Intercept + EBF_lag +", rw2_terms,
    "+ f(graph_index, model='bym2', graph=graph, constr=TRUE, scale.model=TRUE)",
    "+ time"))
  formula_M5_simple <- as.formula(paste(
    "response ~ -1 + Intercept + EBF_lag + time +",
    paste(selected_covs, collapse = " + ")))
  
  model_formulas <- list(M1 = formula_M1, M4 = formula_M4, M5 = formula_M5_simple)
  #   FIT ALL 8 MODELS (M1..M8)
  #  INLA helper  
  fit_inla_test <- function(formula, name, spatial_type = "none",
                            data_train, data_test) {
    fit <- NULL; pred <- NULL
    if (spatial_type == "spde") {
      A_tr <- inla.spde.make.A(mesh, loc = coords[data_train$pixel_id, , drop = FALSE])
      A_te <- inla.spde.make.A(mesh, loc = coords[data_test$pixel_id,  , drop = FALSE])
      ec   <- c("Intercept", "EBF_lag", paste0(selected_covs, "_bin"), "time")
      s_tr <- inla.stack(data = list(response = data_train$response), A = list(1, A_tr),
                         effects = list(data_train[, ec], spatial = spde_index$spatial),
                         tag = "train")
      s_te <- inla.stack(data = list(response = rep(NA_real_, nrow(data_test))),
                         A = list(1, A_te),
                         effects = list(data_test[, ec], spatial = spde_index$spatial),
                         tag = "test")
      full <- inla.stack(s_tr, s_te)
      fit <- tryCatch(inla(formula, data = inla.stack.data(full), family = "gaussian",
                           control.predictor = list(A = inla.stack.A(full), compute = TRUE),
                           control.compute = list(dic = TRUE, waic = TRUE),
                           control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                           verbose = FALSE), error = function(e) NULL)
      if (!is.null(fit))
        pred <- fit$summary.fitted.values[inla.stack.index(full, "test")$data, ]
    } else {
      combined <- bind_rows(data_train, data_test |> mutate(response = NA_real_))
      fit <- tryCatch(inla(formula, data = combined, family = "gaussian",
                           control.predictor = list(compute = TRUE),
                           control.compute = list(dic = TRUE, waic = TRUE),
                           control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                           verbose = FALSE), error = function(e) NULL)
      if (!is.null(fit))
        pred <- fit$summary.fitted.values[(nrow(data_train)+1):nrow(combined), ]
    }
    if (is.null(fit) || is.null(pred)) {
      warning("INLA fit failed for model: ", name)
      return(list(name = name, fit_summary_fixed = NULL,
                  dic = NA_real_, waic = NA_real_,
                  test_truth = data_test$response,
                  test_pred_mean = rep(NA_real_, nrow(data_test)),
                  test_pred_sd = NA_real_,
                  test_pred_low = NA_real_, test_pred_high = NA_real_,
                  converged = FALSE))
    }
    list(name = name, fit_summary_fixed = fit$summary.fixed,
         dic = fit$dic$dic, waic = fit$waic$waic,
         test_truth = data_test$response,
         test_pred_mean = pred$mean, test_pred_sd = pred$sd,
         test_pred_low = pred$`0.025quant`,
         test_pred_high = pred$`0.975quant`,
         converged = TRUE)
  }
  
  results <- list()
  results$M1 <- fit_inla_test(formula_M1, "M1", "spde", panel_train_inla, panel_test_inla)
  results$M4 <- fit_inla_test(formula_M4, "M4", "car",  panel_train_inla, panel_test_inla)
  results$M5 <- fit_inla_test(formula_M5_simple, "M5", "none",
                              panel_train_inla, panel_test_inla)
  #   Coordinates for ML models 
  if (!("x" %in% colnames(panel_train_inla)))
    panel_train_inla$x <- coords[panel_train_inla$pixel_id, 1]
  if (!("y" %in% colnames(panel_train_inla)))
    panel_train_inla$y <- coords[panel_train_inla$pixel_id, 2]
  if (!("x" %in% colnames(panel_test_inla)))
    panel_test_inla$x <- coords[panel_test_inla$pixel_id, 1]
  if (!("y" %in% colnames(panel_test_inla)))
    panel_test_inla$y <- coords[panel_test_inla$pixel_id, 2]
  
  ml_feature_cols <- c(selected_covs, "x", "y", "EBF_lag", "time")
 #  M3 LightGBM (validation on last 2 training years)  
  train_years_fit <- years_train[1:(length(years_train)-2)]
  train_years_val <- years_train[(length(years_train)-1):length(years_train)]
  tr_fit <- panel_train_inla[panel_train_inla$year %in% train_years_fit, ]
  tr_val <- panel_train_inla[panel_train_inla$year %in% train_years_val, ]
  lgb_fit <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data   = lgb.Dataset(as.matrix(tr_fit[, ml_feature_cols]), label = tr_fit$response),
    valids = list(val = lgb.Dataset(as.matrix(tr_val[, ml_feature_cols]),
                                    label = tr_val$response)),
    nrounds = 2000, early_stopping_rounds = 50, verbose = -1)
  results$M3 <- list(
    name = "M3", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = predict(lgb_fit, as.matrix(panel_test_inla[, ml_feature_cols])),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    best_iter = lgb_fit$best_iter)
  #   M6 Random Forest  
  rf_fit <- ranger::ranger(response ~ .,
                           data = panel_train_inla[, c(ml_feature_cols, "response")],
                           num.trees = 500, mtry = floor(sqrt(length(ml_feature_cols))),
                           min.node.size = 5, seed = 123)
  results$M6 <- list(
    name = "M6", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = predict(rf_fit,
                             data = panel_test_inla[, ml_feature_cols])$predictions,
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_)
  #   M7 Elastic Net 
  enet_fit <- cv.glmnet(as.matrix(panel_train_inla[, ml_feature_cols]),
                        panel_train_inla$response, alpha = 0.5, nfolds = 5)
  results$M7 <- list(
    name = "M7", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = as.numeric(predict(enet_fit,
                                        newx = as.matrix(panel_test_inla[, ml_feature_cols]),
                                        s = "lambda.min")),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    lambda_min = enet_fit$lambda.min)
 #   M8 GAMM  
  train_gam <- panel[panel$year %in% years_train, ]
  test_gam  <- panel[panel$year %in% years_test, ]
  gam_formula <- as.formula(paste(
    "EBF ~ s(year, bs='tp') + te(x, y, year, d=c(2,1), bs=c('tp','tp')) +",
    paste(selected_covs, collapse = " + "), "+ EBF_lag"))
  gam_fit <- tryCatch(bam(gam_formula, data = train_gam, discrete = TRUE, nthreads = 4),
                      error = function(e) NULL)
  results$M8 <- list(
    name = "M8", dic = NA_real_, waic = NA_real_,
    test_truth = test_gam$EBF,
    test_pred_mean = if (!is.null(gam_fit)) predict(gam_fit, newdata = test_gam)
    else rep(NA_real_, nrow(test_gam)),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    converged = !is.null(gam_fit))
  #  M2 Stacking (M1, M3, M7, M8)  
  val_fit_years <- years_train[1:(length(years_train)-1)]
  val_year      <- years_train[length(years_train)]
  panel_valfit <- panel_train_inla[panel_train_inla$year %in% val_fit_years, ]
  panel_val    <- panel_train_inla[panel_train_inla$year == val_year, ]
  val_M1 <- tryCatch({
    A_vf <- inla.spde.make.A(mesh, loc = as.matrix(panel_valfit[, c("x","y")]))
    A_v  <- inla.spde.make.A(mesh, loc = as.matrix(panel_val[,  c("x","y")]))
    ec   <- c("Intercept", "EBF_lag", paste0(selected_covs, "_bin"), "time")
    s_vf <- inla.stack(data = list(response = panel_valfit$response), A = list(1, A_vf),
                       effects = list(panel_valfit[, ec], spatial = spde_index$spatial),
                       tag = "fit")
    s_v  <- inla.stack(data = list(response = rep(NA_real_, nrow(panel_val))),
                       A = list(1, A_v),
                       effects = list(panel_val[, ec], spatial = spde_index$spatial),
                       tag = "val")
    full_v <- inla.stack(s_vf, s_v)
    fit_v <- inla(formula_M1, data = inla.stack.data(full_v), family = "gaussian",
                  control.predictor = list(A = inla.stack.A(full_v), compute = TRUE),
                  control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                  verbose = FALSE)
    fit_v$summary.fitted.values[inla.stack.index(full_v, "val")$data, "mean"]
  }, error = function(e) rep(NA_real_, nrow(panel_val)))
  
  lgb_val <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data = lgb.Dataset(as.matrix(panel_valfit[, ml_feature_cols]),
                       label = panel_valfit$response),
    nrounds = results$M3$best_iter, verbose = -1)
  val_M3 <- predict(lgb_val, as.matrix(panel_val[, ml_feature_cols]))
  
  enet_val <- cv.glmnet(as.matrix(panel_valfit[, ml_feature_cols]),
                        panel_valfit$response, alpha = 0.5, nfolds = 5)
  val_M7 <- as.numeric(predict(enet_val,
                               newx = as.matrix(panel_val[, ml_feature_cols]),
                               s = "lambda.min"))
  
  train_gam_v <- panel[panel$year %in% val_fit_years, ]
  test_gam_v  <- panel_val
  gam_fit_v <- tryCatch(bam(gam_formula, data = train_gam_v, discrete = TRUE, nthreads = 4),
                        error = function(e) NULL)
  val_M8 <- (if (!is.null(gam_fit_v)) predict(gam_fit_v, newdata = test_gam_v)
  else rep(NA_real_, nrow(test_gam_v)))
  # QP weights (with fallback to inverse RMSE if validation fails)
  stack_weights <- tryCatch({
    P <- cbind(M1 = val_M1, M3 = val_M3, M7 = val_M7, M8 = val_M8)
    ok <- complete.cases(P) & is.finite(panel_val$response)
    if (sum(ok) < 100) stop("Too few complete validation rows")
    y <- panel_val$response[ok]
    P <- P[ok, , drop = FALSE]
    qp <- solve.QP(crossprod(P) + diag(1e-8, ncol(P)), crossprod(P, y),
                   cbind(rep(1, ncol(P)), diag(ncol(P))),
                   c(1, rep(0, ncol(P))), meq = 1)
    setNames(qp$solution, colnames(P))
  }, error = function(e) {
    cat("Validation-based stacking failed; using inverse RMSE fallback.\n")
    rmse_vals <- sapply(list(M1 = results$M1$test_pred_mean,
                             M3 = results$M3$test_pred_mean,
                             M7 = results$M7$test_pred_mean,
                             M8 = results$M8$test_pred_mean),
                        function(p) sqrt(mean((p - panel_test_inla$response)^2, na.rm = TRUE)))
    w <- (1 / rmse_vals) / sum(1 / rmse_vals)
    setNames(w, c("M1","M3","M7","M8"))
  })
   cat("Stacking weights (M1, M3, M7, M8):",
      paste(round(stack_weights, 3), collapse = ", "), "\n")
  
  results$M2 <- list(
    name = "M2", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = stack_weights["M1"] * results$M1$test_pred_mean +
      stack_weights["M3"] * results$M3$test_pred_mean +
      stack_weights["M7"] * results$M7$test_pred_mean +
      stack_weights["M8"] * results$M8$test_pred_mean,
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    stack_weights = stack_weights)
  #  COMPARISON TABLE + BEST MODEL
  score_model <- function(r) {
    if (is.null(r$test_pred_mean) || is.null(r$test_truth)) return(NULL)
    err <- r$test_pred_mean - r$test_truth
    data.frame(model = r$name,
               test_RMSE = sqrt(mean(err^2, na.rm = TRUE)),
               test_MAE  = mean(abs(err),   na.rm = TRUE),
               DIC  = if (!is.null(r$dic))  r$dic  else NA_real_,
               WAIC = if (!is.null(r$waic)) r$waic else NA_real_,
               stringsAsFactors = FALSE)
  }
  
  all_models <- c("M1","M2","M3","M4","M5","M6","M7","M8")
  comparison_table <- bind_rows(lapply(results[all_models], score_model)) |>
    filter(!is.na(test_RMSE)) |>
    arrange(test_RMSE)
  print(comparison_table)
  
  best_model_name <- comparison_table$model[1]
  cat("\n[BEST MODEL]", best_model_name, "\n")
  
  best_info <- list(
    best_model_name  = best_model_name,
    best_formula     = if (best_model_name %in% names(model_formulas))
      model_formulas[[best_model_name]] else NULL,
    selected_covs    = selected_covs,
    stack_weights    = if (best_model_name == "M2") results$M2$stack_weights else NULL,
    comparison_table = comparison_table)
  #  EBF FORECAST (uses the winning model from Chunk 5)
  # Branches on `best_model_name`. Recursive forecast uses the winning
  # model, collects `forecast_rasters_ebf` and `uncertainty_rasters_ebf`.
  feature_cols <- c(selected_covs, "x", "y", "EBF_lag", "time")
  
  sigma_hat <- sd(
    results[[best_model_name]]$test_pred_mean -
      results[[best_model_name]]$test_truth, na.rm = TRUE)
  cat("sigma_hat (from", best_model_name, "test residuals) =",
      round(sigma_hat, 6), "\n")
  read_cov_year <- function(nm, yr) {
    spec   <- covariate_defs[[nm]]
    src_yr <- if (yr <= 2025) yr else 2025
    if (spec$is_static)
      return(values(all_standardized[[spec$std_key]][[1]])[valid_cells])
    r   <- all_standardized[[spec$std_key]]
    yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
    idx <- match(src_yr, yrs)
    if (is.na(idx)) idx <- which.min(abs(yrs - src_yr))
    values(r[[idx]])[valid_cells]
  }
   last_yr    <- max(EBF_years_hist)
  lag_last   <- panel[panel$year == last_yr, c("pixel_id", "EBF")]
  current_lag <- rep(NA_real_, n_pix)
  current_lag[lag_last$pixel_id] <- lag_last$EBF
  if (anyNA(current_lag))
    current_lag[is.na(current_lag)] <- median(current_lag, na.rm = TRUE)
   #   Branch 1: M1, M4, M5 (INLA)  
  if (best_model_name %in% c("M1", "M4", "M5")) {
    cat("Forecasting with", best_model_name, "(INLA)...\n")
    formula_win <- model_formulas[[best_model_name]]
    hist_win <- panel[panel$year %in% EBF_years_hist, ]
    hist_win$Intercept <- 1; hist_win$response <- hist_win$EBF
    for (v in selected_covs) {
      bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
      hist_win[[paste0(v, "_bin")]] <- vapply(hist_win[[v]],
                                              function(x) bv[which.min(abs(bv - x))], numeric(1))
    }
    if (best_model_name == "M1") {
      A_hist <- inla.spde.make.A(mesh, loc = as.matrix(hist_win[, c("x","y")]))
      ec     <- c("Intercept", "EBF_lag",
                  paste0(selected_covs, "_bin"), "time")
      s_hist <- inla.stack(data = list(response = hist_win$response),
                           A = list(1, A_hist),
                           effects = list(hist_win[, ec], spatial = spde_index$spatial),
                           tag = "hist")
      fit_win <- inla(formula_win, data = inla.stack.data(s_hist), family = "gaussian",
                      control.predictor = list(A = inla.stack.A(s_hist), compute = TRUE),
                      control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                      verbose = FALSE)
    } else {
      fit_win <- inla(formula_win, data = hist_win, family = "gaussian",
                      control.predictor = list(compute = TRUE),
                      control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                      verbose = FALSE)
    }
    forecast_rasters_ebf    <- list()
    uncertainty_rasters_ebf <- list()
    for (yr in forecast_years) {
      cat("Forecasting", yr, "\n")
      pred_df <- data.frame(
        pixel_id = seq_len(n_pix),
        x = coords[,1], y = coords[,2],
        year = yr, year_id = yr - min_year + 1,
        time = yr - min_year,
        Intercept = 1, EBF_lag = current_lag)
      for (nm in names(covariate_defs)) pred_df[[nm]] <- read_cov_year(nm, yr)
      for (v  in selected_covs) {
        bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
        pred_df[[paste0(v, "_bin")]] <- vapply(pred_df[[v]],
                                               function(x) bv[which.min(abs(bv - x))], numeric(1))
      }
      if (best_model_name == "M1") {
        A_new <- inla.spde.make.A(mesh, loc = as.matrix(pred_df[, c("x","y")]))
        ec    <- c("Intercept", "EBF_lag",
                   paste0(selected_covs, "_bin"), "time")
        s_new <- inla.stack(data = list(response = rep(NA_real_, n_pix)),
                            A = list(1, A_new),
                            effects = list(pred_df[, ec], spatial = spde_index$spatial),
                            tag = "pred")
        full <- inla.stack(s_hist, s_new)
        pr <- inla(formula_win, data = inla.stack.data(full), family = "gaussian",
                   control.predictor = list(A = inla.stack.A(full), compute = TRUE),
                   control.mode = list(theta = fit_win$mode$theta, restart = FALSE),
                   control.inla  = list(strategy = "gaussian", int.strategy = "eb"),
                   verbose = FALSE)
        pv <- pr$summary.fitted.values[inla.stack.index(full, "pred")$data, "mean"]
      } else {
        combined <- bind_rows(
          hist_win[, c("response","Intercept","EBF_lag","time",
                       paste0(selected_covs,"_bin"))],
          pred_df[, c("Intercept","EBF_lag","time",
                      paste0(selected_covs,"_bin"))] |> mutate(response = NA_real_))
        pr <- inla(formula_win, data = combined, family = "gaussian",
                   control.predictor = list(compute = TRUE),
                   control.mode = list(theta = fit_win$mode$theta, restart = FALSE),
                   control.inla  = list(strategy = "gaussian", int.strategy = "eb"),
                   verbose = FALSE)
        pv <- pr$summary.fitted.values[(nrow(hist_win)+1):(nrow(hist_win)+n_pix), "mean"]
      }
      pv <- pmax(pmin(pv, 1), 0)
      
      r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pv
      names(r_mean) <- paste0("ETH_EBF_", yr)
      forecast_rasters_ebf[[as.character(yr)]] <- r_mean
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_EBF_sd_",    yr)
      names(r_lower) <- paste0("ETH_EBF_lower_", yr)
      names(r_upper) <- paste0("ETH_EBF_upper_", yr)
      uncertainty_rasters_ebf[[as.character(yr)]] <- list(
        sd = r_sd, lower = r_lower, upper = r_upper)
      current_lag <- pv
    }
  }
  
  #   Branch 2: M3 (LightGBM) 
  if (best_model_name == "M3") {
    cat("Forecasting with M3 (LightGBM)...\n")
    hist_win <- panel[panel$year %in% EBF_years_hist, ]
    if (!("x" %in% colnames(hist_win))) hist_win$x <- coords[hist_win$pixel_id, 1]
    if (!("y" %in% colnames(hist_win))) hist_win$y <- coords[hist_win$pixel_id, 2]
    fit_years <- years_train[1:(length(years_train)-2)]
    val_years <- tail(years_train, 2)
    lgb_final <- lgb.train(
      params = list(objective = "regression", metric = "rmse",
                    learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
      data   = lgb.Dataset(as.matrix(hist_win[hist_win$year %in% fit_years, feature_cols]),
                           label = hist_win$EBF[hist_win$year %in% fit_years]),
      valids = list(val = lgb.Dataset(as.matrix(hist_win[hist_win$year %in% val_years, feature_cols]),
                                      label = hist_win$EBF[hist_win$year %in% val_years])),
      nrounds = 2000, early_stopping_rounds = 50, verbose = -1)
    forecast_rasters_ebf    <- list()
    uncertainty_rasters_ebf <- list()
    for (yr in forecast_years) {
      cat("Forecasting", yr, "\n")
      feat <- matrix(NA, n_pix, length(feature_cols),
                     dimnames = list(NULL, feature_cols))
      feat[, "x"] <- coords[,1]; feat[, "y"] <- coords[,2]
      feat[, "time"] <- yr - min_year
      feat[, "EBF_lag"] <- current_lag
      for (v in selected_covs) feat[, v] <- read_cov_year(v, yr)
      pv <- predict(lgb_final, as.matrix(feat))
      pv <- pmax(pmin(pv, 1), 0)
      
      r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pv
      names(r_mean) <- paste0("ETH_EBF_", yr)
      forecast_rasters_ebf[[as.character(yr)]] <- r_mean
      
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_EBF_sd_",    yr)
      names(r_lower) <- paste0("ETH_EBF_lower_", yr)
      names(r_upper) <- paste0("ETH_EBF_upper_", yr)
      uncertainty_rasters_ebf[[as.character(yr)]] <- list(
        sd = r_sd, lower = r_lower, upper = r_upper)
      current_lag <- pv
    }
  }
  #   Branch 3: M6 (Random Forest)  
  if (best_model_name == "M6") {
    cat("Forecasting with M6 (Random Forest)...\n")
    hist_win <- panel[panel$year %in% EBF_years_hist, ]
    if (!("x" %in% colnames(hist_win))) hist_win$x <- coords[hist_win$pixel_id, 1]
    if (!("y" %in% colnames(hist_win))) hist_win$y <- coords[hist_win$pixel_id, 2]
    rf_final <- ranger::ranger(
      as.formula(paste("EBF ~", paste(feature_cols, collapse = " + "))),
      data = hist_win, num.trees = 1000, seed = 123)
    forecast_rasters_ebf    <- list()
    uncertainty_rasters_ebf <- list()
    for (yr in forecast_years) {
      feat <- data.frame(x = coords[,1], y = coords[,2],
                         time = yr - min_year, EBF_lag = current_lag)
      for (v in selected_covs) feat[[v]] <- read_cov_year(v, yr)
      pv <- predict(rf_final, data = feat[, feature_cols])$predictions
      pv <- pmax(pmin(pv, 1), 0)
      
      r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pv
      names(r_mean) <- paste0("ETH_EBF_", yr)
      forecast_rasters_ebf[[as.character(yr)]] <- r_mean
       r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_EBF_sd_",    yr)
      names(r_lower) <- paste0("ETH_EBF_lower_", yr)
      names(r_upper) <- paste0("ETH_EBF_upper_", yr)
      uncertainty_rasters_ebf[[as.character(yr)]] <- list(
        sd = r_sd, lower = r_lower, upper = r_upper)
      current_lag <- pv
    }
  }
  #  Branch 4: M7 (Elastic Net)  
  if (best_model_name == "M7") {
    cat("Forecasting with M7 (Elastic Net)...\n")
    hist_win <- panel[panel$year %in% EBF_years_hist, ]
    if (!("x" %in% colnames(hist_win))) hist_win$x <- coords[hist_win$pixel_id, 1]
    if (!("y" %in% colnames(hist_win))) hist_win$y <- coords[hist_win$pixel_id, 2]
    enet_final <- cv.glmnet(as.matrix(hist_win[, feature_cols]),
                            hist_win$EBF, alpha = 0.5, nfolds = 5)
    forecast_rasters_ebf    <- list()
    uncertainty_rasters_ebf <- list()
    for (yr in forecast_years) {
      feat <- data.frame(x = coords[,1], y = coords[,2],
                         time = yr - min_year, EBF_lag = current_lag)
      for (v in selected_covs) feat[[v]] <- read_cov_year(v, yr)
      pv <- as.numeric(predict(enet_final,
                               newx = as.matrix(feat[, feature_cols]),
                               s = "lambda.min"))
      pv <- pmax(pmin(pv, 1), 0)
    r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pv
      names(r_mean) <- paste0("ETH_EBF_", yr)
      forecast_rasters_ebf[[as.character(yr)]] <- r_mean
       r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_EBF_sd_",    yr)
      names(r_lower) <- paste0("ETH_EBF_lower_", yr)
      names(r_upper) <- paste0("ETH_EBF_upper_", yr)
      uncertainty_rasters_ebf[[as.character(yr)]] <- list(
        sd = r_sd, lower = r_lower, upper = r_upper)
      current_lag <- pv
    }
  }
  #  Branch 5: M8 (GAMM)  
  if (best_model_name == "M8") {
    cat("Forecasting with M8 (GAMM)...\n")
    hist_win <- panel[panel$year %in% EBF_years_hist, ]
    if (!("x" %in% colnames(hist_win))) hist_win$x <- coords[hist_win$pixel_id, 1]
    if (!("y" %in% colnames(hist_win))) hist_win$y <- coords[hist_win$pixel_id, 2]
    gam_final <- bam(gam_formula, data = hist_win, discrete = TRUE, nthreads = 4)
    forecast_rasters_ebf    <- list()
    uncertainty_rasters_ebf <- list()
    for (yr in forecast_years) {
      feat <- data.frame(x = coords[,1], y = coords[,2],
                         year = yr, time = yr - min_year, EBF_lag = current_lag)
      for (v in selected_covs) feat[[v]] <- read_cov_year(v, yr)
      pv <- as.numeric(predict(gam_final, newdata = feat))
      pv <- pmax(pmin(pv, 1), 0)
      
      r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pv
      names(r_mean) <- paste0("ETH_EBF_", yr)
      forecast_rasters_ebf[[as.character(yr)]] <- r_mean
      
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_EBF_sd_",    yr)
      names(r_lower) <- paste0("ETH_EBF_lower_", yr)
      names(r_upper) <- paste0("ETH_EBF_upper_", yr)
      uncertainty_rasters_ebf[[as.character(yr)]] <- list(
        sd = r_sd, lower = r_lower, upper = r_upper)
      current_lag <- pv
    }
  }
   #  Branch 6: M2 (Stacking ensemble)  
  if (best_model_name == "M2") {
    cat("Forecasting with M2 (Stacking ensemble)...\n")
    forecast_one_sub <- function(model_name) {
      sub_forecasts <- list(); lag <- current_lag
      if (model_name == "M1") {
        hist_win <- panel[panel$year %in% EBF_years_hist, ]
        hist_win$Intercept <- 1; hist_win$response <- hist_win$EBF
        for (v in selected_covs) {
          bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
          hist_win[[paste0(v, "_bin")]] <- vapply(hist_win[[v]],
                                                  function(x) bv[which.min(abs(bv - x))], numeric(1))
        }
        A_hist <- inla.spde.make.A(mesh, loc = as.matrix(hist_win[, c("x","y")]))
        ec <- c("Intercept", "EBF_lag", paste0(selected_covs, "_bin"), "time")
        s_hist <- inla.stack(data = list(response = hist_win$response),
                             A = list(1, A_hist),
                             effects = list(hist_win[, ec], spatial = spde_index$spatial),
                             tag = "hist")
        fit_win <- inla(model_formulas$M1, data = inla.stack.data(s_hist),
                        family = "gaussian",
                        control.predictor = list(A = inla.stack.A(s_hist), compute = TRUE),
                        control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                        verbose = FALSE)
        for (yr in forecast_years) {
          pred_df <- data.frame(Intercept = 1, EBF_lag = lag, time = yr - min_year)
          for (v in selected_covs) {
            vals <- read_cov_year(v, yr)
            bv   <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
            pred_df[[paste0(v, "_bin")]] <- vapply(vals,
                                                   function(x) bv[which.min(abs(bv - x))], numeric(1))
          }
          A_new <- inla.spde.make.A(mesh, loc = coords)
          s_new <- inla.stack(data = list(response = rep(NA_real_, n_pix)),
                              A = list(1, A_new),
                              effects = list(pred_df[, ec], spatial = spde_index$spatial),
                              tag = "pred")
          full <- inla.stack(s_hist, s_new)
          pr <- inla(model_formulas$M1, data = inla.stack.data(full), family = "gaussian",
                     control.predictor = list(A = inla.stack.A(full), compute = TRUE),
                     control.mode = list(theta = fit_win$mode$theta, restart = FALSE),
                     control.inla  = list(strategy = "gaussian", int.strategy = "eb"),
                     verbose = FALSE)
          pv <- pr$summary.fitted.values[inla.stack.index(full, "pred")$data, "mean"]
          sub_forecasts[[as.character(yr)]] <- pv; lag <- pv
        }
      } else if (model_name == "M3") {
        for (yr in forecast_years) {
          feat <- data.frame(x = coords[,1], y = coords[,2],
                             time = yr - min_year, EBF_lag = lag)
          for (v in selected_covs) feat[[v]] <- read_cov_year(v, yr)
          pv <- predict(lgb_fit, as.matrix(feat[, feature_cols]))
          sub_forecasts[[as.character(yr)]] <- pv; lag <- pv
        }
      } else if (model_name == "M7") {
        for (yr in forecast_years) {
          feat <- data.frame(x = coords[,1], y = coords[,2],
                             time = yr - min_year, EBF_lag = lag)
          for (v in selected_covs) feat[[v]] <- read_cov_year(v, yr)
          pv <- as.numeric(predict(enet_fit, newx = as.matrix(feat[, feature_cols]),
                                   s = "lambda.min"))
          sub_forecasts[[as.character(yr)]] <- pv; lag <- pv
        }
      } else if (model_name == "M8") {
        hist_win <- panel[panel$year %in% EBF_years_hist, ]
        if (!("x" %in% colnames(hist_win))) hist_win$x <- coords[hist_win$pixel_id, 1]
        if (!("y" %in% colnames(hist_win))) hist_win$y <- coords[hist_win$pixel_id, 2]
        gam_final <- bam(gam_formula, data = hist_win, discrete = TRUE, nthreads = 4)
        for (yr in forecast_years) {
          feat <- data.frame(x = coords[,1], y = coords[,2],
                             year = yr, time = yr - min_year, EBF_lag = lag)
          for (v in selected_covs) feat[[v]] <- read_cov_year(v, yr)
          pv <- as.numeric(predict(gam_final, newdata = feat))
          sub_forecasts[[as.character(yr)]] <- pv; lag <- pv
        }
      }
      sub_forecasts
    }
    
    fc_M1 <- forecast_one_sub("M1")
    fc_M3 <- forecast_one_sub("M3")
    fc_M7 <- forecast_one_sub("M7")
    fc_M8 <- forecast_one_sub("M8")
    
    forecast_rasters_ebf    <- list()
    uncertainty_rasters_ebf <- list()
    for (yr in forecast_years) {
      key <- as.character(yr)
      pv <- stack_weights["M1"] * fc_M1[[key]] +
        stack_weights["M3"] * fc_M3[[key]] +
        stack_weights["M7"] * fc_M7[[key]] +
        stack_weights["M8"] * fc_M8[[key]]
      pv <- pmax(pmin(pv, 1), 0)
      
      r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pv
      names(r_mean) <- paste0("ETH_EBF_", yr)
      forecast_rasters_ebf[[key]] <- r_mean
      
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_EBF_sd_",    yr)
      names(r_lower) <- paste0("ETH_EBF_lower_", yr)
      names(r_upper) <- paste0("ETH_EBF_upper_", yr)
      uncertainty_rasters_ebf[[key]] <- list(sd = r_sd, lower = r_lower, upper = r_upper)
    }
  }
  
  cat("\nForecasts complete for", length(forecast_years), "years, using",
      best_model_name, ".\n")
  #   EBF STANDARDISATION
  scaling_method <- "standard"
  scaling_suffix <- if (scaling_method == "standard") "standardized" else "minmax"
  skew_threshold <- 1.0
  cap_lower      <- -5
  cap_upper      <-  5
  cap_flag       <- TRUE
  years          <- 2000:2030
  
  scale_vector <- function(x, method, params) {
    if (method == "standard")    (x - params$mean) / params$sd
    else if (method == "minmax") (x - params$min) / (params$max - params$min)
    else stop("Unknown scaling method")
  }
  cap_vector <- function(x, lower, upper) {
    x[x < lower] <- lower; x[x > upper] <- upper; x
  }
  ebf_standardized <- list()
  
  for (yr in years) {
    r <- NULL
    if (yr %in% EBF_years_hist) {
      r <- EBF_stack[[match(yr, EBF_years_hist)]]
    } else if (exists("forecast_rasters_ebf") &&
               !is.null(forecast_rasters_ebf[[as.character(yr)]])) {
      r <- forecast_rasters_ebf[[as.character(yr)]]
    }
    if (is.null(r)) { warning("No raster for ", yr, " — skipping."); next }
   vals  <- values(r, mat = FALSE)
    valid <- !is.na(vals)
    if (!any(valid)) { warning("No valid pixels in ", yr, " — skipping."); next }
    orig_vals <- vals[valid]
    
    skew_val          <- skewness(orig_vals, na.rm = TRUE)
    transform_applied <- "none"
    if (abs(skew_val) > skew_threshold) {
      vals_trans        <- log1p(vals)
      transform_applied <- "log1p"
    } else {
      vals_trans <- vals
    }
    trans_vals <- vals_trans[valid]
    
    if (scaling_method == "standard") {
      scale_params <- list(mean = mean(trans_vals, na.rm = TRUE),
                           sd   = sd(trans_vals,   na.rm = TRUE))
    } else {
      scale_params <- list(min = min(trans_vals, na.rm = TRUE),
                           max = max(trans_vals, na.rm = TRUE))
    }
    vals_scaled        <- vals_trans
    vals_scaled[valid] <- scale_vector(vals_trans[valid], scaling_method, scale_params)
    
    vals_capped        <- vals_scaled
    cap_applied        <- cap_flag
    if (cap_flag)
      vals_capped[valid] <- cap_vector(vals_scaled[valid], cap_lower, cap_upper)
   r_out <- r
    values(r_out) <- vals_capped
    names(r_out)  <- paste0("ETH_EBF_", yr,
                            if (transform_applied != "none") "_log1p" else "",
                            "_", scaling_suffix,
                            if (cap_applied) "_capped" else "")
    ebf_standardized[[as.character(yr)]] <- r_out
    rm(r, r_out, vals, vals_trans, vals_scaled, vals_capped,
       trans_vals, orig_vals); gc()
  }
  
  cat("\nStandardised rasters for", length(ebf_standardized), "years.\n")
  #   SUMMARY (in memory)
  ebf_summary <- bind_rows(lapply(names(ebf_standardized), function(yr) {
    r <- ebf_standardized[[yr]]
    v <- values(r)[valid_cells]; v <- v[is.finite(v)]
    if (!length(v)) return(NULL)
    data.frame(year = as.integer(yr), mean = mean(v), sd = sd(v),
               min = min(v), max = max(v), n_valid = length(v))
  }))
  cat("\nPer-year standardised summary:\n")
  print(ebf_summary, row.names = FALSE)
  
  ebf_forecast_summary <- bind_rows(lapply(names(forecast_rasters_ebf), function(yr) {
    r <- forecast_rasters_ebf[[yr]]
    v <- values(r)[valid_cells]; v <- v[is.finite(v)]
    if (!length(v)) return(NULL)
    data.frame(year = as.integer(yr), mean = mean(v), sd = sd(v),
               min = min(v), max = max(v))
  }))
  cat("\nForecast summary (mean / SD / min / max):\n")
  print(ebf_forecast_summary, row.names = FALSE)
  
  ebf_metadata <- list(
    variable             = "Exclusive Breastfeeding (EBF)",
    description          = "Standardised EBF covariate for Ethiopia, 2000-2030",
    source               = "GBD 5km resolution",
    historical_years     = EBF_years_hist,
    forecast_years       = forecast_years,
    training_years       = years_train,
    test_years           = years_test,
    selected_covariates  = selected_covs,
    vif_values           = vif_vals,
    dropped_by_correlation = dropped_for_corr,
    best_model           = best_model_name,
    comparison_table     = comparison_table,
    stack_weights        = if (best_model_name == "M2") as.list(stack_weights) else NULL,
    sigma_hat            = sigma_hat,
    standardisation      = list(method    = scaling_method,
                                transform = "per-year skewness",
                                skew_threshold = skew_threshold,
                                cap_applied = cap_flag,
                                cap_lower = cap_lower,
                                cap_upper = cap_upper),
    summary              = ebf_summary,
    forecast_summary     = ebf_forecast_summary)
  #   FINAL STATE
  cat("\n=== EBF PIPELINE COMPLETE ===\n")
  cat("Objects in memory:\n")
  cat("  panel                  :", nrow(panel),            "rows\n")
  cat("  panel_train_inla       :", nrow(panel_train_inla), "rows\n")
  cat("  panel_test_inla        :", nrow(panel_test_inla),  "rows\n")
  cat("  results (M1..M8)       :", length(results),        "models\n")
  cat("  comparison_table       :", nrow(comparison_table), "rows\n")
  cat("  best_model_name        :", best_model_name,        "\n")
  cat("  selected_covs          :", paste(selected_covs, collapse = ", "), "\n")
  cat("  stack_weights (if M2)  :",
      if (exists("stack_weights")) paste(round(stack_weights, 3), collapse = ", ")
      else "n/a", "\n")
  cat("  sigma_hat              :", round(sigma_hat, 6), "\n")
  cat("  mesh / spde / spde_index / graph / pixel_to_car : available\n")
  cat("  lgb_fit, rf_fit, enet_fit, gam_fit : available\n")
  cat("  forecast_rasters_ebf        :", length(forecast_rasters_ebf),   "SpatRasters\n")
  cat("  uncertainty_rasters_ebf     :", length(uncertainty_rasters_ebf),"entries\n")
  cat("  ebf_standardized            :", length(ebf_standardized),      "SpatRasters\n")
  cat("  ebf_summary                 :", nrow(ebf_summary),             "rows\n")
  cat("  ebf_forecast_summary        :", nrow(ebf_forecast_summary),    "rows\n")
  cat("  ebf_metadata                : 1 named list\n")

  
   #----  11.  Sever wasting   ---- 
  
  #  SEVERE WASTING SETUP
  # Fixes:
  #   1. Portable path via data_root.
  #   2. find_year_file matches ETH_Severe_wasting_YYYY[_suffix].tif.
  #   3. get_cov_vals uses seq_along(valid_cells).
  #   4. `severe_Anaemia` key removed (not in all_standardized).
  severe_dir <- file.path(cfg$gbd_root, "wast")
  
  if (!exists("all_standardized") || length(all_standardized) == 0)
    stop("`all_standardized` not found.", call. = FALSE)
  if (!dir.exists(severe_dir))
    stop("`severe_dir` does not exist: ", severe_dir, call. = FALSE)
  
  severe_prefix     <- "ETH_Severe_wasting_"
  severe_years_hist <- 2000:2019
  years_train       <- 2000:2014
  years_test        <- 2015:2019
  forecast_years    <- 2020:2030
  min_year          <- min(severe_years_hist)
  n_bins            <- 30
  set.seed(20260829)
  
  covariate_defs <- list(
    educ  = list(std_key = "educ",              is_static = FALSE),
    water = list(std_key = "water",             is_static = FALSE),
    wash  = list(std_key = "wash",              is_static = FALSE),
    chirps= list(std_key = "rainfall",          is_static = FALSE),
    spi3  = list(std_key = "spi3",              is_static = FALSE),
    t2m   = list(std_key = "temperature_2m",    is_static = FALSE),
    ndvi  = list(std_key = "ndvi",              is_static = FALSE),
    pm25  = list(std_key = "pm25",              is_static = FALSE),
    ntl   = list(std_key = "ntl",               is_static = FALSE),
    built = list(std_key = "built",             is_static = FALSE),
    smod  = list(std_key = "smod",              is_static = FALSE),
    sw1   = list(std_key = "soil_water_1",      is_static = FALSE),
    dust  = list(std_key = "dust",              is_static = FALSE),
    elev  = list(std_key = "elevation",         is_static = TRUE),
    all_Anaemia    = list(std_key = "all_Anaemia",    is_static = FALSE),
    stunting      = list(std_key = "stunting",      is_static = FALSE),
    diarrhea       = list(std_key = "diarrhea",       is_static = FALSE),
    ebf           = list(std_key = "ebf",           is_static = FALSE),
    dpt1          = list(std_key = "dpt1",          is_static = FALSE),
    dpt3          = list(std_key = "dpt3",          is_static = FALSE)
  )
  
  missing_keys <- character(0)
  for (nm in names(covariate_defs))
    if (!covariate_defs[[nm]]$std_key %in% names(all_standardized))
      missing_keys <- c(missing_keys, covariate_defs[[nm]]$std_key)
  if (length(missing_keys))
    stop("Missing from `all_standardized`: ",
         paste(unique(missing_keys), collapse = ", "), call. = FALSE)
  
  find_year_file <- function(prefix, year, dir) {
    pat <- paste0("^ETH_", prefix, "_", year, "[^/]*\\.tif$")
    hits <- list.files(dir, pattern = pat, full.names = TRUE, ignore.case = TRUE)
    if (!length(hits)) return(NA_character_)
    sort(hits)[1]
  }
  
  severe_files <- vapply(severe_years_hist,
                         function(y) find_year_file("Severe_wasting", y, severe_dir),
                         character(1))
  missing_severe <- severe_years_hist[is.na(severe_files)]
  if (length(missing_severe))
    stop("Missing Severe wasting rasters for years: ",
         paste(missing_severe, collapse = ", "),
         " in ", severe_dir, call. = FALSE)
  
  severe_stack <- rast(severe_files)
  template     <- severe_stack[[1]]
  valid_cells  <- which(!is.na(values(template)))
  coords       <- xyFromCell(template, valid_cells)
  n_pix        <- length(valid_cells)
  severe_vals  <- values(severe_stack)[valid_cells, , drop = FALSE]
  
  get_cov_vals <- function(r, wanted) {
    yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
    idx <- match(wanted, yrs)
    if (any(is.na(idx)))
      stop("Missing years: ",
           paste(wanted[is.na(idx)], collapse = ", "), call. = FALSE)
    values(r[[idx]])[seq_along(valid_cells), , drop = FALSE]
  }
  
  cov_vals <- list(); cov_is_static <- list()
  for (nm in names(covariate_defs)) {
    spec <- covariate_defs[[nm]]
    r    <- all_standardized[[spec$std_key]]
    if (spec$is_static) {
      cov_vals[[nm]]      <- values(r[[1]])[valid_cells]
      cov_is_static[[nm]] <- TRUE
    } else {
      cov_vals[[nm]]      <- get_cov_vals(r, severe_years_hist)
      cov_is_static[[nm]] <- FALSE
    }
  }
  #  SEVERE WASTING PANEL + VIF + CORRELATION
  #  Uses severe_stack / severe_vals / cov_vals 
  #  Panel  
  panel_list <- vector("list", length(severe_years_hist))
  for (i in seq_along(severe_years_hist)) {
    d <- data.frame(pixel_id = seq_len(n_pix),
                    x = coords[, 1], y = coords[, 2],
                    year = severe_years_hist[i],
                    severe = severe_vals[, i])
    for (nm in names(cov_vals))
      d[[nm]] <- if (cov_is_static[[nm]]) cov_vals[[nm]] else cov_vals[[nm]][, i]
    panel_list[[i]] <- d
  }
  panel <- bind_rows(panel_list) |> filter(!is.na(severe))
  for (nm in names(cov_vals)) panel <- panel[!is.na(panel[[nm]]), ]
  
  panel <- panel |>
    group_by(pixel_id) |> arrange(year, .by_group = TRUE) |>
    mutate(severe_lag = dplyr::lag(severe)) |> ungroup() |>
    filter(!is.na(severe_lag))
  panel$year_id <- match(panel$year, sort(unique(panel$year)))
  panel$time    <- panel$year - min_year
  
  cat("Panel rows:", nrow(panel), "\n")
  #  VIF (single year 2010) 
  cat("\n--- VIF selection ---\n")
  all_cov_names <- names(covariate_defs)
  vif_data <- panel[panel$year == 2010, all_cov_names, drop = FALSE] |> na.omit()
  if (nrow(vif_data) > 10000)
    vif_data <- vif_data[sample.int(nrow(vif_data), 10000), , drop = FALSE]
  vif_model <- lm(scale(vif_data[[1]]) ~ ., data = vif_data)
  vif_vals  <- car::vif(vif_model)
  selected_covs <- names(vif_vals)[vif_vals <= 10]
 #   Correlation pruning  
  cat("\n--- Correlation selection ---\n")
  cor_matrix <- cor(vif_data, use = "pairwise.complete.obs")
  high_pairs <- which(abs(cor_matrix) > 0.8 & abs(cor_matrix) < 1, arr.ind = TRUE)
  dropped_for_corr <- character(0)
  if (nrow(high_pairs)) {
    for (i in seq_len(nrow(high_pairs))) {
      r1 <- rownames(cor_matrix)[high_pairs[i, 1]]
      r2 <- colnames(cor_matrix)[high_pairs[i, 2]]
      if (r1 < r2 && r1 %in% selected_covs && r2 %in% selected_covs) {
        drop <- if (vif_vals[r1] >= vif_vals[r2]) r1 else r2
        dropped_for_corr <- union(dropped_for_corr, drop)
      }
    }
    selected_covs <- setdiff(selected_covs, dropped_for_corr)
  }
  cat(sprintf("\n[SELECTION] Final (%d): %s\n",
              length(selected_covs), paste(selected_covs, collapse = ", ")))
  #   SPLIT, BINNING, MESH, CAR GRAPH, FORMULAS
  panel_train_inla <- panel[panel$year %in% years_train, ]
  panel_test_inla  <- panel[panel$year %in% years_test, ]
  
  for (v in selected_covs) {
    panel_train_inla[[paste0(v, "_bin")]] <-
      inla.group(panel_train_inla[[v]], n = n_bins, method = "quantile")
    bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
    panel_test_inla[[paste0(v, "_bin")]] <- vapply(
      panel_test_inla[[v]], function(x) bv[which.min(abs(bv - x))], numeric(1))
  }
  panel_train_inla$Intercept <- 1
  panel_test_inla$Intercept  <- 1
  panel_train_inla$response  <- panel_train_inla$severe
  panel_test_inla$response   <- panel_test_inla$severe
  cat("Train rows:", nrow(panel_train_inla),
      "| Test rows:", nrow(panel_test_inla), "\n")
   #   SPDE mesh  
  set.seed(123)
  coords_mesh <- as.matrix(unique(panel[, c("x", "y")]))
  if (nrow(coords_mesh) > 3000L)
    coords_mesh <- coords_mesh[sample.int(nrow(coords_mesh), 3000L), ]
  mesh <- fm_mesh_2d_inla(loc = coords_mesh,
                          max.edge = c(120000, 300000),
                          cutoff = 30000, offset = c(200000, 400000))
  spde <- inla.spde2.pcmatern(mesh, alpha = 2,
                              prior.range = c(100000, 0.5),
                              prior.sigma = c(1, 0.01), constr = TRUE)
  spde_index <- inla.spde.make.index("spatial", n.spde = spde$n.spde)
  cat("Mesh nodes:", mesh$n, "\n")
  #   CAR graph  
  set.seed(123)
  coords_car <- as.matrix(unique(panel[, c("x", "y")]))
  if (nrow(coords_car) > 3000L)
    coords_car <- coords_car[sample.int(nrow(coords_car), 3000L), ]
  nb         <- spdep::dnearneigh(coords_car, d1 = 0, d2 = 50000)
  adj_matrix <- spdep::nb2mat(nb, style = "B", zero.policy = TRUE)
  graph      <- Matrix::Matrix(adj_matrix, sparse = TRUE)
  
  car_coords_df <- as.data.frame(coords_car)
  colnames(car_coords_df) <- c("x", "y")
  car_coords_df$graph_index <- seq_len(nrow(car_coords_df))
  pixel_coords <- panel[, c("pixel_id", "x", "y")] |> distinct()
  pixel_to_car <- left_join(pixel_coords, car_coords_df, by = c("x", "y")) |>
    filter(!is.na(graph_index))
  cat("CAR graph nodes:", nrow(graph), "\n")
  #   Formulas (Severe Wasting uses AR(1) year effect)  
  rw2_terms <- paste(
    paste0("f(", selected_covs, "_bin, model='rw2', scale.model=TRUE, constr=TRUE)"),
    collapse = " + ")
  n_year <- length(severe_years_hist)
  
  panel_train_inla <- left_join(panel_train_inla, pixel_to_car, by = "pixel_id")
  panel_test_inla  <- left_join(panel_test_inla,  pixel_to_car, by = "pixel_id")
  
  formula_M1 <- as.formula(paste(
    "response ~ -1 + Intercept + severe_lag +", rw2_terms,
    "+ f(spatial, model=spde) + f(year_id, model='ar1', values = 1:", n_year, ")"))
  
  formula_M4 <- as.formula(paste(
    "response ~ -1 + Intercept + severe_lag +", rw2_terms,
    "+ f(graph_index, model='bym2', graph=graph, constr=TRUE, scale.model=TRUE)",
    "+ f(year_id, model='ar1', values = 1:", n_year, ")"))
  
  formula_M5_simple <- as.formula(paste(
    "response ~ -1 + Intercept + severe_lag + time +",
    paste(selected_covs, collapse = " + ")))
  
  model_formulas <- list(M1 = formula_M1, M4 = formula_M4, M5 = formula_M5_simple)
 #  FIT ALL 8 MODELS (M1..M8)
  #   INLA helper 
  fit_inla_test <- function(formula, name, spatial_type = "none",
                            data_train, data_test) {
    fit <- NULL; pred <- NULL
    if (spatial_type == "spde") {
      A_tr <- inla.spde.make.A(mesh, loc = coords[data_train$pixel_id, , drop = FALSE])
      A_te <- inla.spde.make.A(mesh, loc = coords[data_test$pixel_id,  , drop = FALSE])
      ec   <- c("Intercept", "severe_lag",
                paste0(selected_covs, "_bin"), "year_id")
      s_tr <- inla.stack(data = list(response = data_train$response), A = list(1, A_tr),
                         effects = list(data_train[, ec], spatial = spde_index$spatial),
                         tag = "train")
      s_te <- inla.stack(data = list(response = rep(NA_real_, nrow(data_test))),
                         A = list(1, A_te),
                         effects = list(data_test[, ec], spatial = spde_index$spatial),
                         tag = "test")
      full <- inla.stack(s_tr, s_te)
      fit <- tryCatch(inla(formula, data = inla.stack.data(full), family = "gaussian",
                           control.predictor = list(A = inla.stack.A(full), compute = TRUE),
                           control.compute = list(dic = TRUE, waic = TRUE),
                           control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                           verbose = FALSE), error = function(e) NULL)
      if (!is.null(fit))
        pred <- fit$summary.fitted.values[inla.stack.index(full, "test")$data, ]
    } else {
      combined <- bind_rows(data_train, data_test |> mutate(response = NA_real_))
      fit <- tryCatch(inla(formula, data = combined, family = "gaussian",
                           control.predictor = list(compute = TRUE),
                           control.compute = list(dic = TRUE, waic = TRUE),
                           control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                           verbose = FALSE), error = function(e) NULL)
      if (!is.null(fit))
        pred <- fit$summary.fitted.values[(nrow(data_train)+1):nrow(combined), ]
    }
    if (is.null(fit) || is.null(pred)) {
      warning("INLA fit failed for model: ", name)
      return(list(name = name, fit_summary_fixed = NULL,
                  dic = NA_real_, waic = NA_real_,
                  test_truth = data_test$response,
                  test_pred_mean = rep(NA_real_, nrow(data_test)),
                  test_pred_sd = NA_real_,
                  test_pred_low = NA_real_, test_pred_high = NA_real_,
                  converged = FALSE))
    }
    list(name = name, fit_summary_fixed = fit$summary.fixed,
         dic = fit$dic$dic, waic = fit$waic$waic,
         test_truth = data_test$response,
         test_pred_mean = pred$mean, test_pred_sd = pred$sd,
         test_pred_low = pred$`0.025quant`,
         test_pred_high = pred$`0.975quant`,
         converged = TRUE)
  }
  
  results <- list()
  results$M1 <- fit_inla_test(formula_M1, "M1", "spde", panel_train_inla, panel_test_inla)
  results$M4 <- fit_inla_test(formula_M4, "M4", "car",  panel_train_inla, panel_test_inla)
  results$M5 <- fit_inla_test(formula_M5_simple, "M5", "none",
                              panel_train_inla, panel_test_inla)
  #   Coordinates for ML models  
  if (!("x" %in% colnames(panel_train_inla)))
    panel_train_inla$x <- coords[panel_train_inla$pixel_id, 1]
  if (!("y" %in% colnames(panel_train_inla)))
    panel_train_inla$y <- coords[panel_train_inla$pixel_id, 2]
  if (!("x" %in% colnames(panel_test_inla)))
    panel_test_inla$x <- coords[panel_test_inla$pixel_id, 1]
  if (!("y" %in% colnames(panel_test_inla)))
    panel_test_inla$y <- coords[panel_test_inla$pixel_id, 2]
  
  ml_feature_cols <- c(selected_covs, "x", "y", "severe_lag", "time")
 #   M3 LightGBM  
  tr_fit <- panel_train_inla[panel_train_inla$year <= 2013, ]
  tr_val <- panel_train_inla[panel_train_inla$year == 2014, ]
  lgb_fit <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data   = lgb.Dataset(as.matrix(tr_fit[, ml_feature_cols]), label = tr_fit$response),
    valids = list(val = lgb.Dataset(as.matrix(tr_val[, ml_feature_cols]),
                                    label = tr_val$response)),
    nrounds = 2000, early_stopping_rounds = 50, verbose = -1)
  results$M3 <- list(
    name = "M3", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = predict(lgb_fit, as.matrix(panel_test_inla[, ml_feature_cols])),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    best_iter = lgb_fit$best_iter)
  #   M6 Random Forest  
  rf_fit <- ranger::ranger(response ~ .,
                           data = panel_train_inla[, c(ml_feature_cols, "response")],
                           num.trees = 500, mtry = floor(sqrt(length(ml_feature_cols))),
                           min.node.size = 5, seed = 123)
  results$M6 <- list(
    name = "M6", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = predict(rf_fit,
                             data = panel_test_inla[, ml_feature_cols])$predictions,
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_)
  #  M7 Elastic Net 
  enet_fit <- cv.glmnet(as.matrix(panel_train_inla[, ml_feature_cols]),
                        panel_train_inla$response, alpha = 0.5, nfolds = 5)
  results$M7 <- list(
    name = "M7", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = as.numeric(predict(enet_fit,
                                        newx = as.matrix(panel_test_inla[, ml_feature_cols]),
                                        s = "lambda.min")),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    lambda_min = enet_fit$lambda.min)
  #   M8 GAMM  
  train_gam <- panel[panel$year %in% years_train, ]
  test_gam  <- panel[panel$year %in% years_test, ]
  gam_formula <- as.formula(paste(
    "severe ~ s(year, bs='tp') + te(x, y, year, d=c(2,1), bs=c('tp','tp')) +",
    paste(selected_covs, collapse = " + "), "+ severe_lag"))
  gam_fit <- tryCatch(bam(gam_formula, data = train_gam, discrete = TRUE, nthreads = 4),
                      error = function(e) NULL)
  results$M8 <- list(
    name = "M8", dic = NA_real_, waic = NA_real_,
    test_truth = test_gam$severe,
    test_pred_mean = if (!is.null(gam_fit)) predict(gam_fit, newdata = test_gam)
    else rep(NA_real_, nrow(test_gam)),
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    converged = !is.null(gam_fit))
   #   M2 Stacking (M1, M3, M7, M8)  
  val_fit_years <- 2000:2013; val_year <- 2014
  panel_valfit <- panel_train_inla[panel_train_inla$year %in% val_fit_years, ]
  panel_val    <- panel_train_inla[panel_train_inla$year == val_year, ]
  
  val_M1 <- tryCatch({
    A_vf <- inla.spde.make.A(mesh, loc = as.matrix(panel_valfit[, c("x","y")]))
    A_v  <- inla.spde.make.A(mesh, loc = as.matrix(panel_val[,  c("x","y")]))
    ec   <- c("Intercept", "severe_lag",
              paste0(selected_covs, "_bin"), "year_id")
    s_vf <- inla.stack(data = list(response = panel_valfit$response), A = list(1, A_vf),
                       effects = list(panel_valfit[, ec], spatial = spde_index$spatial),
                       tag = "fit")
    s_v  <- inla.stack(data = list(response = rep(NA_real_, nrow(panel_val))),
                       A = list(1, A_v),
                       effects = list(panel_val[, ec], spatial = spde_index$spatial),
                       tag = "val")
    full_v <- inla.stack(s_vf, s_v)
    fit_v <- inla(formula_M1, data = inla.stack.data(full_v), family = "gaussian",
                  control.predictor = list(A = inla.stack.A(full_v), compute = TRUE),
                  control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                  verbose = FALSE)
    fit_v$summary.fitted.values[inla.stack.index(full_v, "val")$data, "mean"]
  }, error = function(e) rep(NA_real_, nrow(panel_val)))
  
  lgb_val <- lgb.train(
    params = list(objective = "regression", metric = "rmse",
                  learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
    data = lgb.Dataset(as.matrix(panel_valfit[, ml_feature_cols]),
                       label = panel_valfit$response),
    nrounds = results$M3$best_iter, verbose = -1)
  val_M3 <- predict(lgb_val, as.matrix(panel_val[, ml_feature_cols]))
  
  enet_val <- cv.glmnet(as.matrix(panel_valfit[, ml_feature_cols]),
                        panel_valfit$response, alpha = 0.5, nfolds = 5)
  val_M7 <- as.numeric(predict(enet_val,
                               newx = as.matrix(panel_val[, ml_feature_cols]),
                               s = "lambda.min"))
  
  train_gam_v <- panel[panel$year %in% val_fit_years, ]
  test_gam_v  <- panel_val
  gam_fit_v <- tryCatch(bam(gam_formula, data = train_gam_v, discrete = TRUE, nthreads = 4),
                        error = function(e) NULL)
  val_M8 <- (if (!is.null(gam_fit_v)) predict(gam_fit_v, newdata = test_gam_v)
  else rep(NA_real_, nrow(test_gam_v)))
  
  stack_weights <- tryCatch({
    P <- cbind(M1 = val_M1, M3 = val_M3, M7 = val_M7, M8 = val_M8)
    ok <- complete.cases(P) & is.finite(panel_val$response)
    if (sum(ok) < 100) stop("Too few complete validation rows")
    y <- panel_val$response[ok]
    P <- P[ok, , drop = FALSE]
    qp <- solve.QP(crossprod(P) + diag(1e-8, ncol(P)), crossprod(P, y),
                   cbind(rep(1, ncol(P)), diag(ncol(P))),
                   c(1, rep(0, ncol(P))), meq = 1)
    setNames(qp$solution, colnames(P))
  }, error = function(e) {
    cat("Validation-based stacking failed; using inverse RMSE fallback.\n")
    rmse_vals <- sapply(list(M1 = results$M1$test_pred_mean,
                             M3 = results$M3$test_pred_mean,
                             M7 = results$M7$test_pred_mean,
                             M8 = results$M8$test_pred_mean),
                        function(p) sqrt(mean((p - panel_test_inla$response)^2, na.rm = TRUE)))
    w <- (1 / rmse_vals) / sum(1 / rmse_vals)
    setNames(w, c("M1","M3","M7","M8"))
  })
  
  cat("Stacking weights (M1, M3, M7, M8):",
      paste(round(stack_weights, 3), collapse = ", "), "\n")
  
  results$M2 <- list(
    name = "M2", dic = NA_real_, waic = NA_real_,
    test_truth = panel_test_inla$response,
    test_pred_mean = stack_weights["M1"] * results$M1$test_pred_mean +
      stack_weights["M3"] * results$M3$test_pred_mean +
      stack_weights["M7"] * results$M7$test_pred_mean +
      stack_weights["M8"] * results$M8$test_pred_mean,
    test_pred_sd = NA_real_, test_pred_low = NA_real_, test_pred_high = NA_real_,
    stack_weights = stack_weights)
  #   COMPARISON TABLE + BEST MODEL
  score_model <- function(r) {
    if (is.null(r$test_pred_mean) || is.null(r$test_truth)) return(NULL)
    err <- r$test_pred_mean - r$test_truth
    data.frame(model = r$name,
               test_RMSE = sqrt(mean(err^2, na.rm = TRUE)),
               test_MAE  = mean(abs(err),   na.rm = TRUE),
               DIC  = if (!is.null(r$dic))  r$dic  else NA_real_,
               WAIC = if (!is.null(r$waic)) r$waic else NA_real_,
               stringsAsFactors = FALSE)
  }
  
  all_models <- c("M1","M2","M3","M4","M5","M6","M7","M8")
  comparison_table <- bind_rows(lapply(results[all_models], score_model)) |>
    filter(!is.na(test_RMSE)) |>
    arrange(test_RMSE)
  print(comparison_table)
  
  best_model_name <- comparison_table$model[1]
  cat("\n[BEST MODEL]", best_model_name, "\n")
  
  best_info <- list(
    best_model_name  = best_model_name,
    best_formula     = if (best_model_name %in% names(model_formulas))
      model_formulas[[best_model_name]] else NULL,
    selected_covs    = selected_covs,
    stack_weights    = if (best_model_name == "M2") results$M2$stack_weights else NULL,
    comparison_table = comparison_table)
  #  SEVERE WASTING FORECAST (uses the winning model)
  # Branches on `best_model_name`. Recursive forecast uses the winning
  # model. Results in `forecast_rasters_severe` and `uncertainty_rasters_severe`.
  
  feature_cols <- c(selected_covs, "x", "y", "severe_lag", "time")
   sigma_hat <- sd(
    results[[best_model_name]]$test_pred_mean -
      results[[best_model_name]]$test_truth, na.rm = TRUE)
  cat("sigma_hat (from", best_model_name, "test residuals) =",
      round(sigma_hat, 6), "\n")
  
  read_cov_year <- function(nm, yr) {
    spec   <- covariate_defs[[nm]]
    src_yr <- if (yr <= 2025) yr else 2025
    if (spec$is_static)
      return(values(all_standardized[[spec$std_key]][[1]])[valid_cells])
    r   <- all_standardized[[spec$std_key]]
    yrs <- suppressWarnings(as.numeric(sub(".*_(\\d{4}).*$", "\\1", names(r))))
    idx <- match(src_yr, yrs)
    if (is.na(idx)) idx <- which.min(abs(yrs - src_yr))
    values(r[[idx]])[valid_cells]
  }
  last_yr    <- max(severe_years_hist)
  lag_last   <- panel[panel$year == last_yr, c("pixel_id", "severe")]
  current_lag <- rep(NA_real_, n_pix)
  current_lag[lag_last$pixel_id] <- lag_last$severe
  if (anyNA(current_lag))
    current_lag[is.na(current_lag)] <- median(current_lag, na.rm = TRUE)
  #   Branch 1: M1, M4, M5 (INLA, AR(1) year effect)  
  if (best_model_name %in% c("M1", "M4", "M5")) {
    cat("Forecasting with", best_model_name, "(INLA)...\n")
    formula_win <- model_formulas[[best_model_name]]
    hist_win <- panel[panel$year %in% severe_years_hist, ]
    hist_win$Intercept <- 1; hist_win$response <- hist_win$severe
    for (v in selected_covs) {
      bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
      hist_win[[paste0(v, "_bin")]] <- vapply(hist_win[[v]],
                                              function(x) bv[which.min(abs(bv - x))], numeric(1))
    }
    if (best_model_name == "M1") {
      A_hist <- inla.spde.make.A(mesh, loc = as.matrix(hist_win[, c("x","y")]))
      ec     <- c("Intercept", "severe_lag",
                  paste0(selected_covs, "_bin"), "year_id")
      s_hist <- inla.stack(data = list(response = hist_win$response),
                           A = list(1, A_hist),
                           effects = list(hist_win[, ec], spatial = spde_index$spatial),
                           tag = "hist")
      fit_win <- inla(formula_win, data = inla.stack.data(s_hist), family = "gaussian",
                      control.predictor = list(A = inla.stack.A(s_hist), compute = TRUE),
                      control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                      verbose = FALSE)
    } else {
      fit_win <- inla(formula_win, data = hist_win, family = "gaussian",
                      control.predictor = list(compute = TRUE),
                      control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                      verbose = FALSE)
    }
    forecast_rasters_severe    <- list()
    uncertainty_rasters_severe <- list()
    for (yr in forecast_years) {
      cat("Forecasting", yr, "\n")
      pred_df <- data.frame(
        pixel_id = seq_len(n_pix),
        x = coords[,1], y = coords[,2],
        year = yr, year_id = yr - min_year + 1,
        time = yr - min_year,
        Intercept = 1, severe_lag = current_lag)
      for (nm in names(covariate_defs)) pred_df[[nm]] <- read_cov_year(nm, yr)
      for (v  in selected_covs) {
        bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
        pred_df[[paste0(v, "_bin")]] <- vapply(pred_df[[v]],
                                               function(x) bv[which.min(abs(bv - x))], numeric(1))
      }
      if (best_model_name == "M1") {
        A_new <- inla.spde.make.A(mesh, loc = as.matrix(pred_df[, c("x","y")]))
        ec    <- c("Intercept", "severe_lag",
                   paste0(selected_covs, "_bin"), "year_id")
        s_new <- inla.stack(data = list(response = rep(NA_real_, n_pix)),
                            A = list(1, A_new),
                            effects = list(pred_df[, ec], spatial = spde_index$spatial),
                            tag = "pred")
        full <- inla.stack(s_hist, s_new)
        pr <- inla(formula_win, data = inla.stack.data(full), family = "gaussian",
                   control.predictor = list(A = inla.stack.A(full), compute = TRUE),
                   control.mode = list(theta = fit_win$mode$theta, restart = FALSE),
                   control.inla  = list(strategy = "gaussian", int.strategy = "eb"),
                   verbose = FALSE)
        pv <- pr$summary.fitted.values[inla.stack.index(full, "pred")$data, "mean"]
      } else {
        combined <- bind_rows(
          hist_win[, c("response","Intercept","severe_lag","year_id",
                       paste0(selected_covs,"_bin"))],
          pred_df[, c("Intercept","severe_lag","year_id",
                      paste0(selected_covs,"_bin"))] |> mutate(response = NA_real_))
        pr <- inla(formula_win, data = combined, family = "gaussian",
                   control.predictor = list(compute = TRUE),
                   control.mode = list(theta = fit_win$mode$theta, restart = FALSE),
                   control.inla  = list(strategy = "gaussian", int.strategy = "eb"),
                   verbose = FALSE)
        pv <- pr$summary.fitted.values[(nrow(hist_win)+1):(nrow(hist_win)+n_pix), "mean"]
      }
      pv <- pmax(pmin(pv, 1), 0)
      
      r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pv
      names(r_mean) <- paste0("ETH_Severe_wasting_", yr)
      forecast_rasters_severe[[as.character(yr)]] <- r_mean
      
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_Severe_wasting_sd_",    yr)
      names(r_lower) <- paste0("ETH_Severe_wasting_lower_", yr)
      names(r_upper) <- paste0("ETH_Severe_wasting_upper_", yr)
      uncertainty_rasters_severe[[as.character(yr)]] <- list(
        sd = r_sd, lower = r_lower, upper = r_upper)
      current_lag <- pv
    }
  }
  #   Branch 2: M3 (LightGBM) 
  if (best_model_name == "M3") {
    cat("Forecasting with M3 (LightGBM)...\n")
    hist_win <- panel[panel$year %in% severe_years_hist, ]
    if (!("x" %in% colnames(hist_win))) hist_win$x <- coords[hist_win$pixel_id, 1]
    if (!("y" %in% colnames(hist_win))) hist_win$y <- coords[hist_win$pixel_id, 2]
    fit_years <- years_train[1:(length(years_train)-2)]
    val_years <- tail(years_train, 2)
    lgb_final <- lgb.train(
      params = list(objective = "regression", metric = "rmse",
                    learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 50),
      data   = lgb.Dataset(as.matrix(hist_win[hist_win$year %in% fit_years, feature_cols]),
                           label = hist_win$severe[hist_win$year %in% fit_years]),
      valids = list(val = lgb.Dataset(as.matrix(hist_win[hist_win$year %in% val_years, feature_cols]),
                                      label = hist_win$severe[hist_win$year %in% val_years])),
      nrounds = 2000, early_stopping_rounds = 50, verbose = -1)
    forecast_rasters_severe    <- list()
    uncertainty_rasters_severe <- list()
    for (yr in forecast_years) {
      cat("Forecasting", yr, "\n")
      feat <- matrix(NA, n_pix, length(feature_cols),
                     dimnames = list(NULL, feature_cols))
      feat[, "x"] <- coords[,1]; feat[, "y"] <- coords[,2]
      feat[, "time"] <- yr - min_year
      feat[, "severe_lag"] <- current_lag
      for (v in selected_covs) feat[, v] <- read_cov_year(v, yr)
      pv <- predict(lgb_final, as.matrix(feat))
      pv <- pmax(pmin(pv, 1), 0)
      
      r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pv
      names(r_mean) <- paste0("ETH_Severe_wasting_", yr)
      forecast_rasters_severe[[as.character(yr)]] <- r_mean
      
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_Severe_wasting_sd_",    yr)
      names(r_lower) <- paste0("ETH_Severe_wasting_lower_", yr)
      names(r_upper) <- paste0("ETH_Severe_wasting_upper_", yr)
      uncertainty_rasters_severe[[as.character(yr)]] <- list(
        sd = r_sd, lower = r_lower, upper = r_upper)
      current_lag <- pv
    }
  }
  #  Branch 3: M6 (Random Forest)  
  if (best_model_name == "M6") {
    cat("Forecasting with M6 (Random Forest)...\n")
    hist_win <- panel[panel$year %in% severe_years_hist, ]
    if (!("x" %in% colnames(hist_win))) hist_win$x <- coords[hist_win$pixel_id, 1]
    if (!("y" %in% colnames(hist_win))) hist_win$y <- coords[hist_win$pixel_id, 2]
    rf_final <- ranger::ranger(
      as.formula(paste("severe ~", paste(feature_cols, collapse = " + "))),
      data = hist_win, num.trees = 1000, seed = 123)
    forecast_rasters_severe    <- list()
    uncertainty_rasters_severe <- list()
    for (yr in forecast_years) {
      feat <- data.frame(x = coords[,1], y = coords[,2],
                         time = yr - min_year, severe_lag = current_lag)
      for (v in selected_covs) feat[[v]] <- read_cov_year(v, yr)
      pv <- predict(rf_final, data = feat[, feature_cols])$predictions
      pv <- pmax(pmin(pv, 1), 0)
      
      r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pv
      names(r_mean) <- paste0("ETH_Severe_wasting_", yr)
      forecast_rasters_severe[[as.character(yr)]] <- r_mean
      
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_Severe_wasting_sd_",    yr)
      names(r_lower) <- paste0("ETH_Severe_wasting_lower_", yr)
      names(r_upper) <- paste0("ETH_Severe_wasting_upper_", yr)
      uncertainty_rasters_severe[[as.character(yr)]] <- list(
        sd = r_sd, lower = r_lower, upper = r_upper)
      current_lag <- pv
    }
  }
  #   Branch 4: M7 (Elastic Net)  
  if (best_model_name == "M7") {
    cat("Forecasting with M7 (Elastic Net)...\n")
    hist_win <- panel[panel$year %in% severe_years_hist, ]
    if (!("x" %in% colnames(hist_win))) hist_win$x <- coords[hist_win$pixel_id, 1]
    if (!("y" %in% colnames(hist_win))) hist_win$y <- coords[hist_win$pixel_id, 2]
    enet_final <- cv.glmnet(as.matrix(hist_win[, feature_cols]),
                            hist_win$severe, alpha = 0.5, nfolds = 5)
    forecast_rasters_severe    <- list()
    uncertainty_rasters_severe <- list()
    for (yr in forecast_years) {
      feat <- data.frame(x = coords[,1], y = coords[,2],
                         time = yr - min_year, severe_lag = current_lag)
      for (v in selected_covs) feat[[v]] <- read_cov_year(v, yr)
      pv <- as.numeric(predict(enet_final,
                               newx = as.matrix(feat[, feature_cols]),
                               s = "lambda.min"))
      pv <- pmax(pmin(pv, 1), 0)
      
      r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pv
      names(r_mean) <- paste0("ETH_Severe_wasting_", yr)
      forecast_rasters_severe[[as.character(yr)]] <- r_mean
      
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_Severe_wasting_sd_",    yr)
      names(r_lower) <- paste0("ETH_Severe_wasting_lower_", yr)
      names(r_upper) <- paste0("ETH_Severe_wasting_upper_", yr)
      uncertainty_rasters_severe[[as.character(yr)]] <- list(
        sd = r_sd, lower = r_lower, upper = r_upper)
      current_lag <- pv
    }
  }
   #  Branch 5: M8 (GAMM)  
  if (best_model_name == "M8") {
    cat("Forecasting with M8 (GAMM)...\n")
    hist_win <- panel[panel$year %in% severe_years_hist, ]
    if (!("x" %in% colnames(hist_win))) hist_win$x <- coords[hist_win$pixel_id, 1]
    if (!("y" %in% colnames(hist_win))) hist_win$y <- coords[hist_win$pixel_id, 2]
    gam_final <- bam(gam_formula, data = hist_win, discrete = TRUE, nthreads = 4)
    forecast_rasters_severe    <- list()
    uncertainty_rasters_severe <- list()
    for (yr in forecast_years) {
      feat <- data.frame(x = coords[,1], y = coords[,2],
                         year = yr, time = yr - min_year, severe_lag = current_lag)
      for (v in selected_covs) feat[[v]] <- read_cov_year(v, yr)
      pv <- as.numeric(predict(gam_final, newdata = feat))
      pv <- pmax(pmin(pv, 1), 0)
      
      r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pv
      names(r_mean) <- paste0("ETH_Severe_wasting_", yr)
      forecast_rasters_severe[[as.character(yr)]] <- r_mean
      
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_Severe_wasting_sd_",    yr)
      names(r_lower) <- paste0("ETH_Severe_wasting_lower_", yr)
      names(r_upper) <- paste0("ETH_Severe_wasting_upper_", yr)
      uncertainty_rasters_severe[[as.character(yr)]] <- list(
        sd = r_sd, lower = r_lower, upper = r_upper)
      current_lag <- pv
    }
  }
 #  Branch 6: M2 (Stacking ensemble)  
  if (best_model_name == "M2") {
    cat("Forecasting with M2 (Stacking ensemble)...\n")
    forecast_one_sub <- function(model_name) {
      sub_forecasts <- list(); lag <- current_lag
      if (model_name == "M1") {
        hist_win <- panel[panel$year %in% severe_years_hist, ]
        hist_win$Intercept <- 1; hist_win$response <- hist_win$severe
        for (v in selected_covs) {
          bv <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
          hist_win[[paste0(v, "_bin")]] <- vapply(hist_win[[v]],
                                                  function(x) bv[which.min(abs(bv - x))], numeric(1))
        }
        A_hist <- inla.spde.make.A(mesh, loc = as.matrix(hist_win[, c("x","y")]))
        ec <- c("Intercept", "severe_lag",
                paste0(selected_covs, "_bin"), "year_id")
        s_hist <- inla.stack(data = list(response = hist_win$response),
                             A = list(1, A_hist),
                             effects = list(hist_win[, ec], spatial = spde_index$spatial),
                             tag = "hist")
        fit_win <- inla(model_formulas$M1, data = inla.stack.data(s_hist),
                        family = "gaussian",
                        control.predictor = list(A = inla.stack.A(s_hist), compute = TRUE),
                        control.inla = list(strategy = "gaussian", int.strategy = "eb"),
                        verbose = FALSE)
        for (yr in forecast_years) {
          pred_df <- data.frame(Intercept = 1, severe_lag = lag,
                                year_id = yr - min_year + 1)
          for (v in selected_covs) {
            vals <- read_cov_year(v, yr)
            bv   <- sort(unique(panel_train_inla[[paste0(v, "_bin")]]))
            pred_df[[paste0(v, "_bin")]] <- vapply(vals,
                                                   function(x) bv[which.min(abs(bv - x))], numeric(1))
          }
          A_new <- inla.spde.make.A(mesh, loc = coords)
          s_new <- inla.stack(data = list(response = rep(NA_real_, n_pix)),
                              A = list(1, A_new),
                              effects = list(pred_df[, ec], spatial = spde_index$spatial),
                              tag = "pred")
          full <- inla.stack(s_hist, s_new)
          pr <- inla(model_formulas$M1, data = inla.stack.data(full), family = "gaussian",
                     control.predictor = list(A = inla.stack.A(full), compute = TRUE),
                     control.mode = list(theta = fit_win$mode$theta, restart = FALSE),
                     control.inla  = list(strategy = "gaussian", int.strategy = "eb"),
                     verbose = FALSE)
          pv <- pr$summary.fitted.values[inla.stack.index(full, "pred")$data, "mean"]
          sub_forecasts[[as.character(yr)]] <- pv; lag <- pv
        }
      } else if (model_name == "M3") {
        for (yr in forecast_years) {
          feat <- data.frame(x = coords[,1], y = coords[,2],
                             time = yr - min_year, severe_lag = lag)
          for (v in selected_covs) feat[[v]] <- read_cov_year(v, yr)
          pv <- predict(lgb_fit, as.matrix(feat[, feature_cols]))
          sub_forecasts[[as.character(yr)]] <- pv; lag <- pv
        }
      } else if (model_name == "M7") {
        for (yr in forecast_years) {
          feat <- data.frame(x = coords[,1], y = coords[,2],
                             time = yr - min_year, severe_lag = lag)
          for (v in selected_covs) feat[[v]] <- read_cov_year(v, yr)
          pv <- as.numeric(predict(enet_fit, newx = as.matrix(feat[, feature_cols]),
                                   s = "lambda.min"))
          sub_forecasts[[as.character(yr)]] <- pv; lag <- pv
        }
      } else if (model_name == "M8") {
        hist_win <- panel[panel$year %in% severe_years_hist, ]
        if (!("x" %in% colnames(hist_win))) hist_win$x <- coords[hist_win$pixel_id, 1]
        if (!("y" %in% colnames(hist_win))) hist_win$y <- coords[hist_win$pixel_id, 2]
        gam_final <- bam(gam_formula, data = hist_win, discrete = TRUE, nthreads = 4)
        for (yr in forecast_years) {
          feat <- data.frame(x = coords[,1], y = coords[,2],
                             year = yr, time = yr - min_year, severe_lag = lag)
          for (v in selected_covs) feat[[v]] <- read_cov_year(v, yr)
          pv <- as.numeric(predict(gam_final, newdata = feat))
          sub_forecasts[[as.character(yr)]] <- pv; lag <- pv
        }
      }
      sub_forecasts
    }
    
    fc_M1 <- forecast_one_sub("M1")
    fc_M3 <- forecast_one_sub("M3")
    fc_M7 <- forecast_one_sub("M7")
    fc_M8 <- forecast_one_sub("M8")
    
    forecast_rasters_severe    <- list()
    uncertainty_rasters_severe <- list()
    for (yr in forecast_years) {
      key <- as.character(yr)
      pv <- stack_weights["M1"] * fc_M1[[key]] +
        stack_weights["M3"] * fc_M3[[key]] +
        stack_weights["M7"] * fc_M7[[key]] +
        stack_weights["M8"] * fc_M8[[key]]
      pv <- pmax(pmin(pv, 1), 0)
      
      r_mean <- template; values(r_mean) <- NA
      values(r_mean)[valid_cells] <- pv
      names(r_mean) <- paste0("ETH_Severe_wasting_", yr)
      forecast_rasters_severe[[key]] <- r_mean
      
      r_sd    <- template; values(r_sd)    <- NA; values(r_sd)[valid_cells]    <- sigma_hat
      r_lower <- r_mean
      values(r_lower) <- pmax(values(r_mean) - 1.96 * sigma_hat, 0)
      r_upper <- r_mean
      values(r_upper) <- pmin(values(r_mean) + 1.96 * sigma_hat, 1)
      names(r_sd)    <- paste0("ETH_Severe_wasting_sd_",    yr)
      names(r_lower) <- paste0("ETH_Severe_wasting_lower_", yr)
      names(r_upper) <- paste0("ETH_Severe_wasting_upper_", yr)
      uncertainty_rasters_severe[[key]] <- list(sd = r_sd, lower = r_lower, upper = r_upper)
    }
  }
  
  cat("\nForecasts complete for", length(forecast_years), "years, using",
      best_model_name, ".\n")
 #  SEVERE WASTING STANDARDISATION
  scaling_method <- "standard"
  scaling_suffix <- if (scaling_method == "standard") "standardized" else "minmax"
  skew_threshold <- 1.0
  cap_lower      <- -5
  cap_upper      <-  5
  cap_flag       <- TRUE
  years          <- 2000:2030
  
  scale_vector <- function(x, method, params) {
    if (method == "standard")    (x - params$mean) / params$sd
    else if (method == "minmax") (x - params$min) / (params$max - params$min)
    else stop("Unknown scaling method")
  }
  cap_vector <- function(x, lower, upper) {
    x[x < lower] <- lower; x[x > upper] <- upper; x
  }
  
  severe_standardized <- list()
  
  for (yr in years) {
    r <- NULL
    if (yr %in% severe_years_hist) {
      r <- severe_stack[[match(yr, severe_years_hist)]]
    } else if (exists("forecast_rasters_severe") &&
               !is.null(forecast_rasters_severe[[as.character(yr)]])) {
      r <- forecast_rasters_severe[[as.character(yr)]]
    }
    if (is.null(r)) { warning("No raster for ", yr, " — skipping."); next }
    
    vals  <- values(r, mat = FALSE)
    valid <- !is.na(vals)
    if (!any(valid)) { warning("No valid pixels in ", yr, " — skipping."); next }
    orig_vals <- vals[valid]
    
    skew_val          <- skewness(orig_vals, na.rm = TRUE)
    transform_applied <- "none"
    if (abs(skew_val) > skew_threshold) {
      vals_trans        <- log1p(vals)
      transform_applied <- "log1p"
    } else {
      vals_trans <- vals
    }
    trans_vals <- vals_trans[valid]
    
    if (scaling_method == "standard") {
      scale_params <- list(mean = mean(trans_vals, na.rm = TRUE),
                           sd   = sd(trans_vals,   na.rm = TRUE))
    } else {
      scale_params <- list(min = min(trans_vals, na.rm = TRUE),
                           max = max(trans_vals, na.rm = TRUE))
    }
    vals_scaled        <- vals_trans
    vals_scaled[valid] <- scale_vector(vals_trans[valid], scaling_method, scale_params)
    
    vals_capped        <- vals_scaled
    cap_applied        <- cap_flag
    if (cap_flag)
      vals_capped[valid] <- cap_vector(vals_scaled[valid], cap_lower, cap_upper)
    
    r_out <- r
    values(r_out) <- vals_capped
    names(r_out)  <- paste0("ETH_Severe_wasting_", yr,
                            if (transform_applied != "none") "_log1p" else "",
                            "_", scaling_suffix,
                            if (cap_applied) "_capped" else "")
    severe_standardized[[as.character(yr)]] <- r_out
    
    rm(r, r_out, vals, vals_trans, vals_scaled, vals_capped,
       trans_vals, orig_vals); gc()
  }
  
  cat("\nStandardised rasters for", length(severe_standardized), "years.\n")
  #   SUMMARY (in memory)
  severe_summary <- bind_rows(lapply(names(severe_standardized), function(yr) {
    r <- severe_standardized[[yr]]
    v <- values(r)[valid_cells]; v <- v[is.finite(v)]
    if (!length(v)) return(NULL)
    data.frame(year = as.integer(yr), mean = mean(v), sd = sd(v),
               min = min(v), max = max(v), n_valid = length(v))
  }))
  cat("\nPer-year standardised summary:\n")
  print(severe_summary, row.names = FALSE)
  
  severe_forecast_summary <- bind_rows(lapply(names(forecast_rasters_severe), function(yr) {
    r <- forecast_rasters_severe[[yr]]
    v <- values(r)[valid_cells]; v <- v[is.finite(v)]
    if (!length(v)) return(NULL)
    data.frame(year = as.integer(yr), mean = mean(v), sd = sd(v),
               min = min(v), max = max(v))
  }))
  cat("\nForecast summary (mean / SD / min / max):\n")
  print(severe_forecast_summary, row.names = FALSE)
  
  severe_metadata <- list(
    variable             = "Severe Wasting",
    description          = "Standardised severe wasting covariate for Ethiopia, 2000-2030",
    source               = "GBD 5km resolution",
    historical_years     = severe_years_hist,
    forecast_years       = forecast_years,
    training_years       = years_train,
    test_years           = years_test,
    selected_covariates  = selected_covs,
    vif_values           = vif_vals,
    dropped_by_correlation = dropped_for_corr,
    best_model           = best_model_name,
    comparison_table     = comparison_table,
    stack_weights        = if (best_model_name == "M2") as.list(stack_weights) else NULL,
    sigma_hat            = sigma_hat,
    standardisation      = list(method    = scaling_method,
                                transform = "per-year skewness",
                                skew_threshold = skew_threshold,
                                cap_applied = cap_flag,
                                cap_lower = cap_lower,
                                cap_upper = cap_upper),
    summary              = severe_summary,
    forecast_summary     = severe_forecast_summary)
  #  FINAL STATE
  cat("\n=== SEVERE WASTING PIPELINE COMPLETE ===\n")
  cat("Objects in memory:\n")
  cat("  panel                  :", nrow(panel),            "rows\n")
  cat("  panel_train_inla       :", nrow(panel_train_inla), "rows\n")
  cat("  panel_test_inla        :", nrow(panel_test_inla),  "rows\n")
  cat("  results (M1..M8)       :", length(results),        "models\n")
  cat("  comparison_table       :", nrow(comparison_table), "rows\n")
  cat("  best_model_name        :", best_model_name,        "\n")
  cat("  selected_covs          :", paste(selected_covs, collapse = ", "), "\n")
  cat("  stack_weights (if M2)  :",
      if (exists("stack_weights")) paste(round(stack_weights, 3), collapse = ", ")
      else "n/a", "\n")
  cat("  sigma_hat              :", round(sigma_hat, 6), "\n")
  cat("  mesh / spde / spde_index / graph / pixel_to_car : available\n")
  cat("  lgb_fit, rf_fit, enet_fit, gam_fit : available\n")
  cat("  forecast_rasters_severe        :", length(forecast_rasters_severe),   "SpatRasters\n")
  cat("  uncertainty_rasters_severe     :", length(uncertainty_rasters_severe),"entries\n")
  cat("  severe_standardized            :", length(severe_standardized),      "SpatRasters\n")
  cat("  severe_summary                 :", nrow(severe_summary),             "rows\n")
  cat("  severe_forecast_summary        :", nrow(severe_forecast_summary),    "rows\n")
  cat("  severe_metadata                : 1 named list\n")
  gbd_lists <- c("education_standardized","wash_standardized",
                 "water_standardized","hiv_standardized",
                 "diarrhea_standardized","Anaemia_standardized",
                 "stunting_standardized","dpt1_standardized",
                 "dpt3_standardized","ebf_standardized",
                 "severe_standardized")
  stopifnot(all(vapply(gbd_lists, exists, logical(1))))
  cat("Phase C OK:", length(gbd_lists), "GBD lists\n")
  
 
#================================================
   # Survival covariate selection
#================================================
  
# A correlation–VIF–Cox pipeline on individual DHS records (2000–2024)
# Scans adjusted_covaraite for the 12 selected GBD covariates, parses year from filename, 
# verifies coverage, asserts all 12 are present.
  # DHS_unique<-DHS_unique_child_linked
  DHS_unique<-DHS_unique_child_linked
#  Loads DHS_unique_child_linked — one row per child with birth date, survival status, 
# and DHS sampling variables.
  table(DHS_unique$neonatal, useNA = "ifany")
#  Frequency table of neonatal as a sanity check (typically \~3–4% neonatal deaths).
 # SPLIT DHS_unique INTO DHS_data1 (analysis) AND DHS_data2 (residual)
 all_cols <- names(DHS_unique)
  
  vars_DHS1 <- c(
    "iid", "hw1",
    "b3", "b17", "b18", "event", "b5", "b6", "b7", "b19", "b8", "b4", "b0", "bord", "b11",
    "v006", "v007", "v008", "v008a", "v011", "v012", "v025", "v024", "v106", "v201", "gc_mother_birth_year", "v009", "DHS_year",  "m1", "m4", "m15", "m17", "m18", "m19",
    "v202", "v203", "v204", "v205", "v206", "v207", "caseid", "bidx", "v021", "v022",
    "b1", "b2", "v016", "v018", "dhsregna", "latnum", "longnum", "gc_birth_year", "neonatal"
  )
  vars_DHS1 <- unique(vars_DHS1)
  
  existing_vars <- intersect(vars_DHS1, all_cols)
  missing_vars  <- setdiff(vars_DHS1, existing_vars)
  if (length(missing_vars) > 0) {
    warning("These variables are missing: ",
            paste(missing_vars, collapse = ", "))
  }
  
  cols_DHS2 <- setdiff(all_cols, existing_vars)
  cols_DHS2 <- union("iid", cols_DHS2)
  
  DHS_data1 <- DHS_unique[, ..existing_vars]
  DHS_data2 <- DHS_unique[, ..cols_DHS2]
  
  # Preserve original survival status BEFORE recoding
  DHS_data1[, event_ori := event]
  
  cat("DHS_data1 columns:", ncol(DHS_data1), "\n")
  cat("DHS_data2 columns:", ncol(DHS_data2), "\n")
  print(table(DHS_data1$event_ori, useNA = "ifany"))
# Splits DHS_unique into DHS_data1 (analysis, \~54 columns) and DHS_data2 (residual). Preserves original 
# event as event_ori before recoding.
 
  table(DHS_data1$event_ori)
  table(DHS_data1$event)
  table(DHS_data1$neonatal)
 # Verifies event and neonatal counts after the split.
 
  DHS_data1$age_months<-DHS_data1$b19
  DHS_data1$month<-DHS_data1$v008-DHS_data1$b3
  DHS_data1$age_months[is.na(DHS_data1$age_months)] <- DHS_data1$month[is.na(DHS_data1$age_months)]
# Builds age_months from b19, falling back to v008 - b3 when b19 is missing.
  DHS_data1$age_in_days <- DHS_data1$v008a - DHS_data1$b18
 #  Strip all haven labels once - 
  DHS_data1 <- DHS_data1 %>%
    mutate(across(where(~ inherits(.x, "haven_labelled")),
                  ~ as.numeric(.x)))
  #   Build dates cleanly ----
  DHS_data1 <- DHS_data1 %>%
    mutate(
      # Clean DHS missing codes (98 = don't know, 99 = missing)
      v016_clean = ifelse(v016 %in% c(98, 99), NA_integer_, as.integer(v016)),
      b17_clean  = ifelse(b17  %in% c(98, 99), NA_integer_, as.integer(b17)),
        # Dates in Month-Day-Year order
      interview_date = mdy(paste(v006, v016_clean, v007, sep = "-")),
      birth_date     = mdy(paste(b1,   b17_clean,  b2,   sep = "-")),
       # Age in days between interview and birth
      age_in_days    = as.numeric(interview_date - birth_date)
    )
   #   Sanity checks  
  cat("Rows:", nrow(DHS_data1), "\n")
  cat("NA interview_date:", sum(is.na(DHS_data1$interview_date)), "\n")
  cat("NA birth_date    :", sum(is.na(DHS_data1$birth_date)), "\n")
  cat("NA age_in_days   :", sum(is.na(DHS_data1$age_in_days)), "\n")
  summary(DHS_data1$age_in_days)
 DHS_data1$age_days= as.numeric(DHS_data1$interview_date - DHS_data1$birth_date)
# Builds interview_date and birth_date from DHS year-month-day fields, cleans 98/99 missing codes, 
# computes age_in_days.
 DHS_data1[
    age_months == 0 & !is.na(age_days) & age_days < 0,
    age_days := 30 + age_days
  ]
 # The age in days of the neonatal child of the died child replace by age days of the death
  DHS_data1$death_day<-DHS_data1$b6-100
  DHS_data1$death_day[DHS_data1$death_day>27]<-NA

   DHS_data1$age_days[!is.na(DHS_data1$death_day)] <- 
    DHS_data1$death_day[!is.na(DHS_data1$death_day)]
 DHS_data1$b7[DHS_data1$b7>59]<-NA
 DHS_data1$age_months[!is.na(DHS_data1$b7)] <- 
    DHS_data1$b7[!is.na(DHS_data1$b7)]
 # negative age_days for children at age 0, reconstructing neonatal death day from b6, capping b7 \> 59, 
 # overwriting age_months with b7 where valid.
  DHS_data1$PostNEO <- DHS_data1$event
  # Dead + age above 11 months → not post-neonatal
  DHS_data1$PostNEO[DHS_data1$event == 1 & DHS_data1$age_months > 11] <- 0
  # Dead + age under 28 days → neonatal, set NA
  DHS_data1$PostNEO[DHS_data1$age_days < 28] <- NA
  table(DHS_data1$PostNEO, useNA = "ifany")
# Constructs post-neonatal indicator: deaths after 11 months 0, deaths at or before 28 days → NA.
  samples_table <- DHS_data1 %>%
    group_by(gc_birth_year) %>%
    summarise(
      n_samples            = n(),
      n_samples_postneo    = sum(!is.na(PostNEO)),        # denominator for PostNEO
      n_deaths_original    = sum(event_ori, na.rm = TRUE),
      n_deaths_U5          = sum(event, na.rm = TRUE),
      n_deaths_neonatal    = sum(neonatal == 1, na.rm = TRUE),
      n_deaths_postneo     = sum(PostNEO == 1, na.rm = TRUE),
      .groups = "drop"
    )
  
  print(samples_table)
# Reports NA counts per column, imputes b11 (first births 300, non-first births median of observed non-first births), then reprints NA counts to confirm b11 has zero NAs.
  # identify the missing 
  na_counts <- colSums(is.na(DHS_data1))
  print(na_counts[na_counts > 0])
  DHS_data1[!is.na(b11) & b11 <= 0, b11 := NA]
  # 1. First births: assign 300 (or NA — see note below)
  DHS_data1[bord == 1, b11 := 300]
   # 2. Compute median ONLY from non-first births with observed b11
  b11_median <- median(
    DHS_data1[bord != 1 & !is.na(b11)]$b11,
    na.rm = TRUE
  )
  # 3. Fill missing b11 for non-first births only
  DHS_data1[bord != 1 & is.na(b11), b11 := b11_median]
  # 4. Check
  sum(is.na(DHS_data1$b11))          # should be 0
  table(DHS_data1$b11 == 300, useNA = "ifany")  # only first births should be 300
  # identify the missing 
  na_counts <- colSums(is.na(DHS_data1))
  print(na_counts[na_counts > 0])
# Computes mother_age_birth (mother's age at the child's birth). Then builds Pre_cens — the 
# analysis-ready child table — keeping only the 15 columns needed for survival analysis, filtered to 
# birth years 2000–2024 with valid coordinates.
  DHS_data1[, mother_age_birth :=
              v012 - (DHS_year - gc_birth_year)]
# Pre_cens<-select(DHS_data1, iid, v025, b4, b0, event, bord, b11, mother_age_birth, longnum, latnum, 
# neonatal, age_days, age_months, gc_birth_year)
 #  KEEP VALID RECORDS
 Pre_cens <- Pre_cens[
    gc_birth_year >= 2000 &
      gc_birth_year <= 2024 &
      !is.na(longnum) &
      !is.na(latnum)
  ]
# Defines the covariate map for all covariates (source, key/stem, static flag) and prepares the
# child point layer from Pre_cens\$longnum\$latnum, reprojecting to the Zenodo reference CRS. 
# Verifies that every GBD standardised list is present in memory and stops with a clear error if 
# any is missing. Provides a helper that extracts each GBD covariate for each child from the matching 
# year's SpatRaster inside the corresponding \*\_standardized list. No disk access is performed for 
# GBD — the adjusted_covaraite folder is never touched. Runs the extraction loop: for every child, 
# reads all 35 covariates at their birth year and coordinates — Zenodo covariates from all_standardized 
# in memory, GBD covariates from the in-memory \*\_standardized lists produced by the eleven GBD blocks. 
# Static covariates are extracted once. Aliases (chirps, elev, t2m, diarrh) and time are added at the end. 
# Coverage per covariate is printed, sorted by non-NA percentage. The adjusted_covaraite folder is not
# read — the pipeline stays fully shareable with reviewers who only have the Zenodo ZIPs and the eleven 
# public GBD source datasets.
 get_year <- function(bnames) {
  x <- sub("\\.[Tt][Ii][Ff]$", "", bnames)
  m <- regmatches(x, gregexpr("(?<!\\d)\\d{4}(?!\\d)", x, perl = TRUE))
  sapply(m, function(v) if (length(v)) as.numeric(tail(v, 1)) else NA_real_)
}

align_to_ref <- function(r) {
  if (terra::compareGeom(r, ref, crs = TRUE, stopOnError = FALSE)) return(r)
  if (!terra::same.crs(r, ref)) r <- terra::project(r, ref, method = "bilinear")
  if (!terra::compareGeom(r, ref, stopOnError = FALSE))
    r <- terra::resample(r, ref, method = "bilinear")
  r
}
#---- COVARIATE MAP + GBD READER (in-memory, from GBD blocks)  ----
 # Zenodo covariates  -> all_standardized[[key]]  (in memory)
# GBD covariates     -> *_standardized[[year]]  (in memory, produced
#                       by the education/wash/water/HIV/diarrhea/anaemia/
#                       stunting/DPT1/DPT3/EBF/severe-wasting blocks above)
# here. That makes this pipeline fully shareable — a reviewer only needs the
# Zenodo ZIPs and the eleven GBD blocks to reproduce every number.
 suppressPackageStartupMessages({
  library(terra); library(data.table); library(tibble); library(sf)
})

#   Verify all 11 GBD lists exist in memory  
gbd_lookup <- list(
  educ    = "education_standardized",
  wash    = "wash_standardized",
  water   = "water_standardized",
  hiv     = "hiv_standardized",
  diarrhea = "diarrhea_standardized",
  anem    = "Anaemia_standardized",
  stunt   = "stunting_standardized",
  dpt1    = "dpt1_standardized",
  dpt3    = "dpt3_standardized",
  ebf     = "ebf_standardized",
  wast    = "severe_standardized"
)

missing_gbd <- names(gbd_lookup)[
  !vapply(gbd_lookup, function(nm) exists(nm, envir = .GlobalEnv), logical(1))
]
if (length(missing_gbd)) {
  stop("GBD blocks not yet run. Missing lists in memory:\n  ",
       paste(missing_gbd, collapse = ", "),
       "\nRun the education/wash/water/HIV/diarrhea/anaemia/stunting/",
       "DPT1/DPT3/EBF/severe-wasting blocks first.",
       call. = FALSE)
}
cat("[OK] All 11 GBD standardised lists found in memory\n")

#  Covariate map  
# GBD rows use SHORT stems that match gbd_lookup keys, NOT ETH_* filenames.
covariate_map <- data.table(
  cov         = c(
    "elevation", "slope", "ntl", "built", "smod",
    "rainfall", "spi3", "total_precipitation", "runoff",
    "total_evaporation", "potential_evaporation",
    "temperature_2m", "total_column_water_vapour",
    "soil_water_1", "soil_water_2", "soil_water_3", "soil_water_4",
    "ndvi", "pm25", "dust", "o3", "pfpr",
    "travel_time_city", "travel_time_health",
    "educ", "wash", "water", "hiv", "diarrhea", "anem",
    "stunt", "dpt1", "dpt3", "ebf", "wast"
  ),
  source      = c(rep("zenodo", 24), rep("gbd", 11)),
  key_or_stem = c(
    "elevation", "slope", "ntl", "built", "smod",
    "rainfall", "spi3", "total_precipitation", "runoff",
    "total_evaporation", "potential_evaporation",
    "temperature_2m", "total_column_water_vapour",
    "soil_water_1", "soil_water_2", "soil_water_3", "soil_water_4",
    "ndvi", "pm25", "dust", "o3", "pfpr",
    "travel_time_city", "travel_time_health",
    "educ", "wash", "water", "hiv", "diarrhea", "anem",
    "stunt", "dpt1", "dpt3", "ebf", "wast"
  ),
  is_static   = c(
    TRUE, TRUE, FALSE, FALSE, FALSE,
    FALSE, FALSE, FALSE, FALSE,
    FALSE, FALSE,
    FALSE, FALSE,
    FALSE, FALSE, FALSE, FALSE,
    FALSE, FALSE, FALSE, FALSE, FALSE,
    TRUE, TRUE,
    rep(FALSE, 11)
  )
)

cat("Covariate map:", nrow(covariate_map), "covariates\n")
print(covariate_map[, .N, by = source])

#   Prepare points  
Pre_cens <- as.data.table(Pre_cens)
Pre_cens[, dhs_row := .I]

ref <- all_standardized[[1]]
if (terra::nlyr(ref) > 1) ref <- ref[[1]]
cat("Reference CRS :", terra::crs(ref, proj = TRUE), "\n")

pts_sf <- sf::st_as_sf(
  data.frame(id = seq_len(nrow(Pre_cens)),
             lon = Pre_cens$longnum, lat = Pre_cens$latnum),
  coords = c("lon", "lat"), crs = 4326)

if (sf::st_crs(pts_sf) != sf::st_crs(terra::crs(ref))) {
  cat("[INFO] Reprojecting DHS points to reference CRS...\n")
  pts_sf <- sf::st_transform(pts_sf, terra::crs(ref))
}
pts_xy <- as.matrix(sf::st_coordinates(pts_sf))

# Sanity check: all points inside reference raster
inside   <- terra::extract(ref, pts_xy, cells = TRUE)
n_inside <- sum(!is.na(inside[[1]]))
cat(sprintf("Points inside reference extent: %d / %d\n",
            n_inside, nrow(pts_xy)))
stopifnot(n_inside > 0.9 * nrow(pts_xy))

birth_yr <- as.integer(Pre_cens$gc_birth_year)
n        <- nrow(Pre_cens)
cat("Children        :", n, "\n")
cat("Birth-year range:", min(birth_yr), "-", max(birth_yr), "\n")

#  GBD reader (in-memory) 
# For each child and each birth year, extract the value from the matching
# year's SpatRaster inside the *_standardized list.
read_gbd_cov <- function(cov_name, wanted_years) {
  list_name <- gbd_lookup[[cov_name]]
  if (is.null(list_name))
    stop("Unknown GBD covariate: ", cov_name, call. = FALSE)
  
  std_list <- get(list_name, envir = .GlobalEnv)
  if (is.null(std_list) || !is.list(std_list))
    stop("GBD list is empty: ", list_name, call. = FALSE)
  
  out       <- rep(NA_real_, n)
  year_set  <- sort(unique(wanted_years))
  
  for (yr in year_set) {
    key <- as.character(yr)
    r   <- std_list[[key]]
    if (is.null(r)) next
    
    # All rasters must be aligned to the reference grid
    r <- align_to_ref(r)
    
    rows <- which(wanted_years == yr)
    out[rows] <- terra::extract(r, pts_xy[rows, , drop = FALSE])[[1]]
  }
  out
}
 #----  EXTRACTION LOOP (Zenodo + GBD, both in memory) ---- 
 suppressPackageStartupMessages({
  library(terra); library(data.table); library(tibble); library(sf)
})
 #  Ensure covariate_map + gbd_lookup are already defined  
if (!exists("covariate_map"))
  stop("covariate_map not found — run Chunk 25 first.", call. = FALSE)
if (!exists("gbd_lookup"))
  stop("gbd_lookup not found — run Chunk 25 first.", call. = FALSE)
 #   Helpers  
align_to_ref <- function(r) {
  if (terra::compareGeom(r, ref, crs = TRUE, stopOnError = FALSE)) return(r)
  if (!terra::same.crs(r, ref)) r <- terra::project(r, ref, method = "bilinear")
  if (!terra::compareGeom(r, ref, stopOnError = FALSE))
    r <- terra::resample(r, ref, method = "bilinear")
  r
}
 #  Extractor (Zenodo or GBD)  
extract_covariate <- function(cov, source, key_or_stem, is_static) {
  vals <- rep(NA_real_, n)
 #   Zenodo (in memory: all_standardized[[key]])  
  if (source == "zenodo") {
    r <- all_standardized[[key_or_stem]]
    if (is.null(r)) {
      warning("Missing from all_standardized: ", key_or_stem)
      return(vals)
    }
    r <- align_to_ref(r)
    
    if (is_static || terra::nlyr(r) == 1L)
      return(terra::extract(r[[1]], pts_xy)[[1]])
    
    layer_yrs <- get_year(names(r))
    if (all(is.na(layer_yrs)))
      return(terra::extract(r[[1]], pts_xy)[[1]])
    
    for (yr in sort(unique(birth_yr))) {
      idx  <- match(yr, layer_yrs)
      if (is.na(idx)) next
      rows <- which(birth_yr == yr)
      vals[rows] <- terra::extract(r[[idx]],
                                   pts_xy[rows, , drop = FALSE])[[1]]
    }
    return(vals)
  }
 #  GBD (in memory: *_standardized[[year]])  
  if (source == "gbd") {
    vals <- read_gbd_cov(cov = key_or_stem, wanted_years = birth_yr)
    return(vals)
  }
   vals
}
 #  Run extraction over 35 covariates  
cat("\nExtracting covariates...\n")
for (i in seq_len(nrow(covariate_map))) {
  row  <- covariate_map[i]
  vals <- extract_covariate(row$cov, row$source,
                            row$key_or_stem, row$is_static)
  Pre_cens[[row$cov]] <- vals
  cat(sprintf("  %-22s [%-6s] %5.1f%% non-NA\n",
              row$cov, row$source, 100 * mean(!is.na(vals))))
}
 #   Aliases + time  
Pre_cens[, chirps := rainfall]
Pre_cens[, elev   := elevation]
Pre_cens[, t2m    := temperature_2m]
Pre_cens[, diarrh := diarrhea]       # alias for downstream catalogue
Pre_cens[, time   := birth_yr - 2000L]

cat("\nRows    :", nrow(Pre_cens), "\n")
cat("Columns :", ncol(Pre_cens), "\n")

covs_added <- c(covariate_map$cov, "chirps", "elev", "t2m", "diarrh", "time")
coverage <- data.table(
  covariate  = covs_added,
  pct_filled = round(100 * sapply(covs_added,
                                  function(v) mean(!is.na(Pre_cens[[v]]))), 1)
)
setorder(coverage, pct_filled)
cat("\nCoverage (sorted):\n")
print(coverage)
 
# ---- BUILD surv_df (input to every downstream module)  ---- 
# Must run AFTER {r 192} (covariate extraction) and BEFORE {r 193}.
 suppressPackageStartupMessages({ library(data.table); library(survival) })
 stopifnot(exists("analysis_df"), exists("Pre_cens"))
 surv_df <- as.data.table(analysis_df)
 # Event / censoring / exit time
surv_df[, censored := 1L - event_u5]
surv_df[, exit_age := pmin(as.numeric(surv_months), 60)]
 # Rename to the column names the downstream modules read
if ("died_neonatal" %in% names(surv_df))
  setnames(surv_df, "died_neonatal", "neonatal", skip_absent = TRUE)
if ("event_u5" %in% names(surv_df))
  setnames(surv_df, "event_u5", "event", skip_absent = TRUE)
 # age_days, age_months if not already present
if (!("age_days" %in% names(surv_df))) {
  surv_df <- merge(
    surv_df,
    Pre_cens[, .(iid, age_days)],
    by = "iid", all.x = TRUE)
}
if (!("age_months" %in% names(surv_df))) {
  surv_df[, age_months := pmin(as.numeric(v008 - b3), 60)]
}

# Attach the covariates produced in {r 192}
cov_cols <- c("water","san","dpt1","dpt3","hiv","ebf","educ","anem",
              "malaria","stunt","wast","diarrh",
              "t2m","chirps","spi3","ndvi","pm25","dust","o3",
              "ntl","built","slope","elevation","time")
cov_cols <- intersect(cov_cols, names(Pre_cens))

cov_from_pre <- Pre_cens[, c("iid", cov_cols), with = FALSE]
surv_df <- merge(surv_df, cov_from_pre, by = "iid", all.x = TRUE, sort = FALSE)

# Integrity
required <- c("longnum","latnum","gc_birth_year",
              "age_days","age_months","neonatal","event","censored",
              "exit_age", cov_cols)
missing  <- setdiff(required, names(surv_df))
if (length(missing))
  stop("surv_df is missing: ", paste(missing, collapse = ", "))

stopifnot(!anyNA(surv_df$event))
stopifnot(!anyNA(surv_df$censored))
stopifnot(!anyNA(surv_df$exit_age))

cat("surv_df:", nrow(surv_df), "rows,", ncol(surv_df), "columns\n")
cat("  deaths       :", sum(surv_df$event),    "\n")
cat("  censored     :", sum(surv_df$censored), "\n")
cat("  exit_age rng :", round(min(surv_df$exit_age), 1), "-",
    round(max(surv_df$exit_age), 1), "months\n")
 
# Reference table of each covariate's short name, label, causal layer, and source. 
# Used to interpret the selection results.
 #  Covariate catalogue  
covariate_catalog <- tribble(
  ~code,      ~label,                                         ~layer,                       ~source,
  "v025",     "Type of residence (urban/rural)",              "individual - context",       "DHS",
  "b4",       "Sex of child",                                 "individual - child",         "DHS",
  "b0",       "Twin status",                                  "individual - child",         "DHS",
  "bord",     "Birth order",                                  "individual - maternal",      "DHS",
  "b11",      "Preceding birth interval (months)",            "individual - maternal",      "DHS",
  "t2m",      "2m air temperature",                           "distal - climate",           "Zenodo",
  "chirps",   "CHIRPS rainfall",                              "distal - climate",           "Zenodo",
  "spi3",     "SPI-3 drought index",                          "distal - climate",           "Zenodo",
  "ndvi",     "NDVI anomaly",                                 "distal - climate",           "Zenodo",
  "pm25",     "PM2.5",                                        "distal - atmosphere",        "Zenodo",
  "dust",     "DUST",                                         "distal - atmosphere",        "Zenodo",
  "o3",       "Ozone (O3)",                                   "distal - atmosphere",        "Zenodo",
  "ntl",      "Night-time lights (NTL)",                      "distal - socioeconomic",     "Zenodo",
  "built",    "GHSL built-up surface",                        "distal - socioeconomic",     "Zenodo",
  "slope",    "Topographic slope",                            "distal - land surface",      "Zenodo",
  "elev",     "Elevation",                                    "distal - land surface",      "Zenodo",
  "water",    "Improved drinking-water access",               "intermediate - WASH",        "GBD",
  "san",      "Improved sanitation access",                   "intermediate - WASH",        "GBD",
  "dpt1",     "DPT1 coverage",                                "intermediate - health",      "GBD",
  "dpt3",     "DPT3 coverage",                                "intermediate - health",      "GBD",
  "hiv",      "HIV prevalence (15-49)",                       "intermediate - maternal",    "GBD",
  "ebf",      "Exclusive breastfeeding",                      "intermediate - maternal",    "GBD",
  "educ",     "Education attainment",                         "intermediate - maternal",    "GBD",
  "anem",     "All anaemia prevalence",                       "intermediate - nutrition",   "GBD",
  "malaria",  "Malaria PfPR",                                 "proximal - direct",          "GBD",
  "stunt",    "Stunting prevalence",                          "proximal - malnutrition",    "GBD",
  "wast",     "Severe wasting prevalence",                    "proximal - malnutrition",    "GBD",
  "diarrh",   "Diarrhoeal disease",                           "proximal - direct",          "GBD",
  "time",     "Year index (gc_birth_year - 2000)",            "temporal trend",             "derived"
)
# define the pruners and then runs them on Pre_cens. Correlation drops pairwise-redundant 
# covariates (r> 0.85); VIF drops multi-way redundant ones (VIF \> 5). Mandatory DHS variables 
# (v025, b4, b0, bord, b11) are protected throughout. Output: kept_corr and kept_vif.

#---- CORRELATION PRUNING (|r| > 0.85, iterative) ----
# Drops the variable with higher mean |r| against all survivors, one at a time.
# Applied to the numeric covariates only; mandatory individual variables are
# re-admitted after pruning.
 
prune_by_correlation <- function(df, covs, threshold = 0.85,
                                 mandatory = c("v025","b4","b0","bord","b11")) {
  covs <- intersect(covs, names(df))
  if (length(covs) < 2) return(covs)
  # Compute the correlation matrix once
  cm <- suppressWarnings(cor(df[, covs, drop = FALSE],
                             use = "pairwise.complete.obs"))
  cm[is.na(cm)] <- 0
  diag(cm) <- NA
  keep <- covs
  repeat {
    sub_cm <- cm[keep, keep, drop = FALSE]
    mx     <- max(abs(sub_cm), na.rm = TRUE)
    if (is.na(mx) || mx <= threshold) break

    ij <- which(abs(sub_cm) == mx, arr.ind = TRUE)[1, ]
    a  <- colnames(sub_cm)[ij[1]]
    b  <- colnames(sub_cm)[ij[2]]
 # Never drop a mandatory variable
    if (a %in% mandatory && b %in% mandatory) {
      # both mandatory: keep both, but avoid infinite loop
      cm[a, b] <- cm[b, a] <- 0
      next
    }
    if (a %in% mandatory) { drop <- b; keep_var <- a }
    else if (b %in% mandatory) { drop <- a; keep_var <- b }
    else {
      ma <- mean(abs(sub_cm[a, ]), na.rm = TRUE)
      mb <- mean(abs(sub_cm[b, ]), na.rm = TRUE)
      if (ma >= mb) { drop <- a; keep_var <- b } else { drop <- b; keep_var <- a }
    }
  cat(sprintf("  [corr] drop %-20s (r=%.2f with %s)\n", drop, mx, keep_var))
    keep <- setdiff(keep, drop)
  }
  keep
}
# VIF PRUNING (VIF > 10, iterative)
 # Catches multi-way collinearity that pairwise correlation misses.
 compute_vif <- function(df) {
  cc <- df[complete.cases(df), , drop = FALSE]
  if (ncol(cc) < 2 || nrow(cc) < 3)
    return(setNames(rep(1, ncol(df)), names(df)))

  cm  <- cor(cc) + diag(1e-8, ncol(cc))
  inv <- tryCatch(solve(cm), error = function(e) MASS::ginv(cm))
  setNames(pmax(diag(inv), 1), names(df))
}
 prune_by_vif <- function(df, covs, threshold = 10,
                         mandatory = c("v025","b4","b0","bord","b11")) {
  covs <- intersect(covs, names(df))
  keep <- covs
  repeat {
    if (length(keep) <= 2) break
    v  <- compute_vif(df[, keep, drop = FALSE])
    mx <- max(v, na.rm = TRUE)
    if (is.na(mx) || mx <= threshold) break

    # Never drop a mandatory variable
    drop <- names(v)[which.max(v)]
    if (drop %in% mandatory) {
      v[drop] <- 0
      next
    }

    cat(sprintf("  [vif]  drop %-20s (VIF=%.2f)\n", drop, mx))
    keep <- setdiff(keep, drop)
  }
  list(kept = keep, vif = compute_vif(df[, keep, drop = FALSE]))
}
 # RUN PRUNERS
 analysis_tbl <- as_tibble(Pre_cens)
 # Numeric covariate columns (exclude DHS categorical and event outcome)
mandatory_dhs <- c("v025", "b4", "b0", "bord", "b11")
numeric_covs <- c(
  "t2m", "chirps", "spi3", "ndvi",
  "pm25", "dust", "o3",
  "ntl", "built",
  "slope", "elevation",
  "water", "san",
  "dpt1", "dpt3", "hiv", "ebf", "educ", "anem",
  "malaria", "stunt", "wast", "diarrh"
)
numeric_covs <- intersect(numeric_covs, names(analysis_tbl))

cat("Starting numeric pool:", length(numeric_covs), "covariates\n")
 #  correlation
kept_corr <- prune_by_correlation(analysis_tbl, numeric_covs, threshold = 0.85)
cat("After correlation:", length(kept_corr), "covariates\n")
 #   VIF
vif_out   <- prune_by_vif(analysis_tbl, kept_corr, threshold = 5)
kept_vif  <- vif_out$kept
cat("After VIF        :", length(kept_vif), "covariates\n")
 # Combine with mandatory + time
selected_covs <- unique(c(mandatory_dhs, kept_vif, "time"))
selected_covs <- intersect(selected_covs, names(analysis_tbl))

cat("\n[FINAL WORKING SET]", length(selected_covs), "covariates:\n")
cat("  ", paste(selected_covs, collapse = ", "), "\n")
# Adds time and filters to children with valid event, coordinates, and birth year. 
# This is the panel every downstream selection step reads from.
 #   Build analysis_df from Pre_cens (not Pre_cens_cov)  
analysis_tbl <- as_tibble(Pre_cens) |>
  mutate(time = gc_birth_year - 2000L)
cov_codes    <- covariate_catalog$code
missing_covs <- setdiff(cov_codes, present_covs)
if (length(missing_covs))
  warning("Missing covariates: ", paste(missing_covs, collapse = ", "))

analysis_df <- analysis_tbl |>
  filter(!is.na(event),
         !is.na(longnum), !is.na(latnum),
         !(longnum == 0 & latnum == 0),
         !is.na(gc_birth_year))

cat("Analysis rows:", nrow(analysis_df), "\n")
cat("Event rate   :", round(mean(analysis_df$event), 4), "\n")
# Defines the five causal-layer lists (individual, distal, intermediate, proximal, temporal) and 
# the build_sets() helper that produces six candidate sets (A–F).
 
individual_covs   <- c("v025", "b4", "b0", "bord", "b11")
distal_covs       <- c("t2m", "chirps", "spi3", "ndvi",
                       "pm25", "dust", "o3", "ntl", "built", "slope")
intermediate_covs <- c("water", "san", "dpt3", "hiv", "ebf", "educ", "anem")
proximal_covs     <- c("malaria", "stunt", "wast", "diarrh")
temporal_covs     <- "time"

build_sets <- function(present) {
  sets <- list(
    A_full                = c(individual_covs, distal_covs, intermediate_covs,
                              proximal_covs, temporal_covs),
    B_individual_distal   = c(individual_covs, distal_covs, temporal_covs),
    C_individual_intermed = c(individual_covs, intermediate_covs, temporal_covs),
    D_individual_proximal = c(individual_covs, proximal_covs, temporal_covs),
    E_distal_only         = c(distal_covs, temporal_covs),
    F_individual_only     = c(individual_covs, temporal_covs)
  )
  lapply(sets, \(s) intersect(s, present))
}
 #---- CORRELATION + VIF PRUNING — produces `selected_covs`  ----
#   Run AFTER analysis_df exists and BEFORE any model selection.
 suppressPackageStartupMessages({
  library(dplyr); library(tibble); library(MASS)
})
 #   Mandatory DHS covariates (never dropped)  
mandatory_dhs <- c("v025", "b4", "b0", "bord", "b11")
 #  Numeric covariate pool  
numeric_covs <- c(
  "t2m", "chirps", "spi3", "ndvi",
  "pm25", "dust", "o3",
  "ntl", "built",
  "slope", "elevation",
  "water", "san",
  "dpt1", "dpt3", "hiv", "ebf", "educ", "anem",
  "malaria", "stunt", "wast", "diarrh"
)
numeric_covs <- intersect(numeric_covs, names(analysis_df))

cat("Starting numeric pool:", length(numeric_covs), "covariates\n\n")
 #  Correlation pruning (|r| > 0.85, iterative)  
prune_by_correlation <- function(df, covs, threshold = 0.85,
                                 mandatory = mandatory_dhs) {
  covs <- intersect(covs, names(df))
  if (length(covs) < 2) return(covs)
  cm <- suppressWarnings(cor(df[, covs, drop = FALSE],
                             use = "pairwise.complete.obs"))
  cm[is.na(cm)] <- 0
  diag(cm) <- NA
 keep <- covs
  repeat {
    sub_cm <- cm[keep, keep, drop = FALSE]
    mx     <- max(abs(sub_cm), na.rm = TRUE)
    if (is.na(mx) || mx <= threshold) break
 ij <- which(abs(sub_cm) == mx, arr.ind = TRUE)[1, ]
    a  <- colnames(sub_cm)[ij[1]]
    b  <- colnames(sub_cm)[ij[2]]

    if (a %in% mandatory && b %in% mandatory) {
      cm[a, b] <- cm[b, a] <- 0
      next
    }
    if (a %in% mandatory)      { drop <- b; kept_by <- a }
    else if (b %in% mandatory) { drop <- a; kept_by <- b }
    else {
      ma <- mean(abs(sub_cm[a, ]), na.rm = TRUE)
      mb <- mean(abs(sub_cm[b, ]), na.rm = TRUE)
      if (ma >= mb) { drop <- a; kept_by <- b } else { drop <- b; kept_by <- a }
    }

    cat(sprintf("  [corr] drop %-22s (r=%.2f with %s)\n", drop, mx, kept_by))
    keep <- setdiff(keep, drop)
  }
  keep
}
 kept_corr <- prune_by_correlation(analysis_df, numeric_covs, threshold = 0.85)
cat("\nAfter correlation:", length(kept_corr), "covariates\n\n")
 #   VIF pruning (VIF > 10, iterative)  
compute_vif <- function(df) {
  cc <- df[complete.cases(df), , drop = FALSE]
  if (ncol(cc) < 2 || nrow(cc) < 3)
    return(setNames(rep(1, ncol(df)), names(df)))
  cm  <- cor(cc) + diag(1e-8, ncol(cc))
  inv <- tryCatch(solve(cm), error = function(e) MASS::ginv(cm))
  setNames(pmax(diag(inv), 1), names(df))
}

prune_by_vif <- function(df, covs, threshold = 10,
                         mandatory = mandatory_dhs) {
  covs <- intersect(covs, names(df))
  keep <- covs
  repeat {
    if (length(keep) <= 2) break
    v  <- compute_vif(df[, keep, drop = FALSE])
    mx <- max(v, na.rm = TRUE)
    if (is.na(mx) || mx <= threshold) break

    drop <- names(v)[which.max(v)]
    if (drop %in% mandatory) {
      # Force this variable out of the loop; don't drop a mandatory one
keep_without <- setdiff(keep, drop)
v2 <- compute_vif(df[, keep_without, drop = FALSE])
if (max(v2, na.rm = TRUE) <= threshold) break
keep <- keep_without
next
}

cat(sprintf("  [vif]  drop %-22s (VIF=%.2f)\n", drop, mx))
keep <- setdiff(keep, drop)
}
list(kept = keep, vif = compute_vif(df[, keep, drop = FALSE]))
}

vif_out  <- prune_by_vif(analysis_df, kept_corr, threshold = 5)
kept_vif <- vif_out$kept
cat("\nAfter VIF        :", length(kept_vif), "covariates\n\n")
 #   Final selected set (mandatory + survivors + time)  
selected_covs <- unique(c(mandatory_dhs, kept_vif, "time"))
selected_covs <- intersect(selected_covs, names(analysis_df))

cat("============================================================\n")
cat("[FINAL WORKING SET]", length(selected_covs), "covariates\n")
cat("============================================================\n")
cat(paste(selected_covs, collapse = ", "), "\n")

# Also remember which were dropped, for the record
dropped_corr <- setdiff(numeric_covs, kept_corr)
dropped_vif  <- setdiff(kept_corr, kept_vif)

cat("\nDropped by correlation (", length(dropped_corr), "):",
    paste(dropped_corr, collapse = ", "), "\n")
cat("Dropped by VIF        (", length(dropped_vif),  "):",
    paste(dropped_vif,  collapse = ", "), "\n")
# Coerces both pruners to data.frame internally, so they work whether they get a tibble or a data.table.
#  patch compute_vif to accept data.table  
compute_vif <- function(df) {
  df <- as.data.frame(df)                          # ← coerce
  cc <- df[complete.cases(df), , drop = FALSE]
  if (ncol(cc) < 2 || nrow(cc) < 3)
    return(setNames(rep(1, ncol(df)), names(df)))
  cm  <- cor(cc) + diag(1e-8, ncol(cc))
  inv <- tryCatch(solve(cm), error = function(e) MASS::ginv(cm))
  setNames(pmax(diag(inv), 1), names(df))
}
 #   patch prune_by_vif to accept data.table  
prune_by_vif <- function(df, covs, threshold = 5,
                         mandatory = mandatory_dhs) {
  df   <- as.data.frame(df)                        # ← coerce
  covs <- intersect(covs, names(df))
  keep <- covs
  repeat {
    if (length(keep) <= 2) break
    v  <- compute_vif(df[, keep, drop = FALSE])
    mx <- max(v, na.rm = TRUE)
    if (is.na(mx) || mx <= threshold) break
    
    drop <- names(v)[which.max(v)]
    if (drop %in% mandatory) {
      keep <- setdiff(keep, drop)
      next
    }
    cat(sprintf("  [vif]  drop %-22s (VIF=%.2f)\n", drop, mx))
    keep <- setdiff(keep, drop)
  }
  list(kept = keep, vif = compute_vif(df[, keep, drop = FALSE]))
}
 # Also patch the correlation pruner the same way
prune_by_correlation <- function(df, covs, threshold = 0.85,
                                 mandatory = mandatory_dhs) {
  df   <- as.data.frame(df)                        # ← coerce
  covs <- intersect(covs, names(df))
  if (length(covs) < 2) return(covs)
  cm <- suppressWarnings(cor(df[, covs, drop = FALSE],
                             use = "pairwise.complete.obs"))
  cm[is.na(cm)] <- 0
  diag(cm) <- NA
  
  keep <- covs
  repeat {
    sub_cm <- cm[keep, keep, drop = FALSE]
    mx     <- max(abs(sub_cm), na.rm = TRUE)
    if (is.na(mx) || mx <= threshold) break
    
    ij <- which(abs(sub_cm) == mx, arr.ind = TRUE)[1, ]
    a  <- colnames(sub_cm)[ij[1]]; b <- colnames(sub_cm)[ij[2]]
    
    if (a %in% mandatory && b %in% mandatory) {
      cm[a, b] <- cm[b, a] <- 0; next
    }
    if (a %in% mandatory)      { drop <- b; kept_by <- a }
    else if (b %in% mandatory) { drop <- a; kept_by <- b }
    else {
      ma <- mean(abs(sub_cm[a, ]), na.rm = TRUE)
      mb <- mean(abs(sub_cm[b, ]), na.rm = TRUE)
      if (ma >= mb) { drop <- a; kept_by <- b } else { drop <- b; kept_by <- a }
    }
    cat(sprintf("  [corr] drop %-22s (r=%.2f with %s)\n", drop, mx, kept_by))
    keep <- setdiff(keep, drop)
  }
  keep
}
# builds the six candidate sets from kept_vif plus the mandatory DHS variables, each intersected 
# with names(surv_df). Chunk 35 verifies that dropped covariates (t2m, built, dpt3, chirps) are 
# absent from all sets.
#---- BUILD candidate_sets FROM kept_vif ----
mandatory_dhs     <- c("v025", "b4", "b0", "bord", "b11")
distal_covs       <- c("t2m", "chirps", "spi3", "ndvi",
                       "pm25", "dust", "o3",
                       "ntl", "built", "slope", "elevation")
intermediate_covs <- c("water", "san", "dpt1", "dpt3",
                       "hiv", "ebf", "educ", "anem")
proximal_covs     <- c("malaria", "stunt", "wast", "diarrh")
temporal_covs     <- "time"
 # Restrict each category to the VIF survivors
distal_covs       <- intersect(distal_covs,       kept_vif)
intermediate_covs <- intersect(intermediate_covs, kept_vif)
proximal_covs     <- intersect(proximal_covs,     kept_vif)

candidate_sets <- list(
  A_full                = unique(c(mandatory_dhs, kept_vif, temporal_covs)),
  B_individual_distal   = unique(c(mandatory_dhs, distal_covs,       temporal_covs)),
  C_individual_intermed = unique(c(mandatory_dhs, intermediate_covs, temporal_covs)),
  D_individual_proximal = unique(c(mandatory_dhs, proximal_covs,     temporal_covs)),
  E_distal_only         = unique(c(distal_covs,       temporal_covs)),
  F_individual_only     = unique(c(mandatory_dhs, temporal_covs))
)
 # Drop any empty sets
candidate_sets <- candidate_sets[lengths(candidate_sets) > 0]
 # Intersect with columns that actually exist in surv_df
candidate_sets <- lapply(candidate_sets, \(s) intersect(s, names(surv_df)))
 # Final check
cat("Candidate sets built:\n")
for (s in names(candidate_sets))
  cat(sprintf("  %-22s (%2d covs)\n", s, length(candidate_sets[[s]])))
 # Confirm the dropped covariates are NOT in any candidate set
all_in_sets <- unique(unlist(candidate_sets))

dropped <- c("t2m", "built", "dpt3", "chirps")   # chirps dropped by VIF

cat("Dropped covariates present in candidate_sets?\n")
for (v in dropped) {
  cat(sprintf("  %-8s : %s\n", v, if (v %in% all_in_sets) "YES ← BUG" else "no"))
}
# The terminal chunk. Assigns hex spatial units, restricts to complete cases, builds temporal and 
# spatial folds, then runs two ridge Cox cross-validations — one for the death hazard, one for the 
# censoring hazard. Picks the winner for each, composes the final covariate lists, and freezes them 
# into frozen_survival with a SHA-256 hash. Downstream survival modelling reads only from frozen_survival.

 #----  SURVIVAL COVARIATE SELECTION — Cox-ridge CV over six covariate sets ----
 suppressPackageStartupMessages({
  library(survival); library(glmnet); library(digest)
  library(dplyr); library(sf); library(tibble)
})
 # Silence glmnet 5.1 deprecation spam for the whole block
old_warn <- getOption("warn")
options(warn = -1)
on.exit(options(warn = old_warn), add = TRUE)
#   Assign hex spatial units AND convert to data.frame
pts   <- st_as_sf(surv_df, coords = c("longnum", "latnum"), crs = 4326)
grid  <- st_make_grid(pts, cellsize = 0.5, square = FALSE)
cells <- st_intersects(pts, grid)

surv_df$spatial_unit <- vapply(
  cells,
  function(x) if (length(x)) x[1] else NA_integer_,
  integer(1)
)
 # Convert to data.frame so all downstream `[ , cols]` slicing works
surv_df <- as.data.frame(surv_df)
cat("Hex cells assigned :", dplyr::n_distinct(surv_df$spatial_unit, na.rm = TRUE), "\n")
cat("Rows with NA cell  :", sum(is.na(surv_df$spatial_unit)), "\n")
cat("surv_df class      :", class(surv_df)[1], "\n")
 #   Restrict to complete cases
 all_used_covs <- unique(unlist(candidate_sets))
keep_rows     <- complete.cases(surv_df[, all_used_covs, drop = FALSE]) &
  !is.na(surv_df$spatial_unit)
 cat("Complete-case rows :", sum(keep_rows), "/", nrow(surv_df),
    "(", round(100 * sum(keep_rows) / nrow(surv_df), 1), "%)\n")

surv_df <- surv_df[keep_rows, ]

cat("After drop         :", nrow(surv_df), "rows\n")
cat("  deaths           :", sum(surv_df$event,    na.rm = TRUE), "\n")
cat("  censored         :", sum(surv_df$censored, na.rm = TRUE), "\n")
#   Folds — temporal (birth year) + spatial (hex cell)
#    Reduced to ~25 temporal + 50 spatial to keep runtime manageable.
set.seed(123)
birth_years <- sort(unique(surv_df$gc_birth_year))
hex_cells   <- sort(unique(surv_df$spatial_unit))
# Temporal folds: one per birth year (25 max)
temporal_years <- birth_years
if (length(temporal_years) > 25)
  temporal_years <- sort(sample(temporal_years, 25))

folds_temporal <- lapply(temporal_years, function(y) list(
  fold_id   = paste0("year_", y),
  scheme    = "temporal",
  train_idx = which(surv_df$gc_birth_year != y),
  test_idx  = which(surv_df$gc_birth_year == y)
))
# Spatial folds: sample at most 50 hex cells
spatial_cells <- hex_cells
if (length(spatial_cells) > 50)
  spatial_cells <- sort(sample(spatial_cells, 50))

folds_spatial <- lapply(spatial_cells, function(h) list(
  fold_id   = paste0("hex_", h),
  scheme    = "spatial",
  train_idx = which(surv_df$spatial_unit != h),
  test_idx  = which(surv_df$spatial_unit == h)
))

all_folds <- c(folds_temporal, folds_spatial)

cat(sprintf("Folds              : %d (%d temporal + %d spatial)\n",
            length(all_folds),
            length(folds_temporal),
            length(folds_spatial)))
#  Cox ridge fit
fit_cox_ridge <- function(tr, te, covs, target_event) {
  Xtr <- as.matrix(tr[, covs, drop = FALSE])
  Xte <- as.matrix(te[, covs, drop = FALSE])
  ytr <- tr$exit_age
  evt <- tr[[target_event]]
  
  if (sum(evt, na.rm = TRUE) < 20) return(NULL)
  if (sum(te[[target_event]], na.rm = TRUE) < 5) return(NULL)
y_surv <- survival::Surv(ytr, evt)
 cvfit <- tryCatch(
    cv.glmnet(
      Xtr, y_surv,
      family       = "cox",
      alpha        = 0,
      nfolds       = 3,
      cox.ties     = "breslow",
      type.measure = "C"
    ),
    error = function(e) NULL
  )
  if (is.null(cvfit)) return(NULL)
 lp <- as.numeric(predict(cvfit, Xte, s = "lambda.min", type = "link"))
  cc <- tryCatch(
    survival::concordance(
      survival::Surv(te$exit_age, te[[target_event]]) ~ lp,
      reverse = TRUE
    )$concordance,
    error = function(e) NA_real_
  )
 list(cindex = as.numeric(cc), n_train = nrow(tr), n_test = nrow(te))
}
 
# ---- CV loop -----
 run_cv <- function(target_event, sets, label) {
  cat("\n============================================================\n")
  cat("CV for:", label, "\n")
  cat("============================================================\n")
  
  res <- list()
  for (sname in names(sets)) {
    covs  <- sets[[sname]]
    cat(sprintf("  %-22s (%2d covs) ... ", sname, length(covs)))
    n_ok <- 0
    for (f in all_folds) {
      tr <- surv_df[f$train_idx, , drop = FALSE]
      te <- surv_df[f$test_idx,  , drop = FALSE]
      if (nrow(tr) < 500 || nrow(te) < 100) next
      r <- tryCatch(fit_cox_ridge(tr, te, covs, target_event),
                    error = function(e) NULL)
      if (is.null(r) || is.na(r$cindex)) next
      res[[length(res) + 1]] <- data.frame(
        set_name = sname, n_covs = length(covs),
        scheme   = f$scheme, fold_id = f$fold_id,
        cindex   = r$cindex,
        n_train  = r$n_train, n_test = r$n_test,
        stringsAsFactors = FALSE
      )
      n_ok <- n_ok + 1
    }
    cat(sprintf("%d/%d folds\n", n_ok, length(all_folds)))
  }
  
  if (!length(res)) {
    cat("[WARN] no successful folds for", label, "\n")
    return(list(
      results     = data.frame(),
      ranking     = data.frame(),
      winner      = NA,
      winner_covs = character(0)
    ))
  }
  results_df <- dplyr::bind_rows(res)
 ranking <- results_df %>%
    dplyr::group_by(set_name, n_covs) %>%
    dplyr::summarise(
      mean_cindex     = mean(cindex, na.rm = TRUE),
      temporal_cindex = mean(cindex[scheme == "temporal"], na.rm = TRUE),
      spatial_cindex  = mean(cindex[scheme == "spatial"],  na.rm = TRUE),
      n_folds         = dplyr::n(),
      .groups = "drop"
    ) %>%
    dplyr::arrange(dplyr::desc(mean_cindex)) %>%
    dplyr::mutate(rank = dplyr::row_number(), selected = rank == 1)
  
  list(
    results     = results_df,
    ranking     = ranking,
    winner      = ranking$set_name[ranking$selected][1],
    winner_covs = sets[[ranking$set_name[ranking$selected][1]]]
  )
}

 #---- Run both CVs ----
 cv_mortality <- run_cv("event",    candidate_sets, "death hazard")
cv_censor    <- run_cv("censored", candidate_sets, "censoring hazard")
 
#---- Report   ----
 if (nrow(cv_mortality$ranking)) {
  cat("\nDEATH HAZARD — ranking\n")
  print(cv_mortality$ranking)
  cat("\n[DEATH WINNER]", cv_mortality$winner,
      "(", length(cv_mortality$winner_covs), "covariates )\n")
}
if (nrow(cv_censor$ranking)) {
  cat("\nCENSORING HAZARD — ranking\n")
  print(cv_censor$ranking)
  cat("\n[CENSOR WINNER]", cv_censor$winner,
      "(", length(cv_censor$winner_covs), "covariates )\n")
}
 #----   Final sets  ----
selected_covs_mortality <- unique(cv_mortality$winner_covs)
selected_covs_censor    <- unique(cv_censor$winner_covs)
selected_covs_final     <- unique(c(selected_covs_mortality,
                                    selected_covs_censor,
                                    mandatory_dhs))

cat("\n============================================================\n")
cat("FINAL SELECTED COVARIATES\n")
cat("============================================================\n")
cat("Death  (", length(selected_covs_mortality), "):\n  ",
    paste(selected_covs_mortality, collapse = ", "), "\n\n")
cat("Censor (", length(selected_covs_censor), "):\n  ",
    paste(selected_covs_censor, collapse = ", "), "\n\n")
cat("Final  (", length(selected_covs_final), "):\n  ",
    paste(selected_covs_final, collapse = ", "), "\n")

 #---- Freeze with hash  -----
 hash_input <- paste(
  "mortality:", paste(sort(selected_covs_mortality), collapse = ","),
  "|censor:",  paste(sort(selected_covs_censor),    collapse = ","),
  "|final:",   paste(sort(selected_covs_final),     collapse = ","),
  sep = ""
)
 frozen_survival <- list(
  version              = "1.0",
  frozen_date          = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  analysis_unit        = "individual child",
  spatial_unit         = "0.5-degree hex grid",
  n_children           = nrow(surv_df),
  n_events_death       = sum(surv_df$event,    na.rm = TRUE),
  n_events_censor      = sum(surv_df$censored, na.rm = TRUE),
  exit_age_range       = c(min(surv_df$exit_age), max(surv_df$exit_age)),
  n_temporal_folds     = length(folds_temporal),
  n_spatial_folds      = length(folds_spatial),
  covariates_mortality = selected_covs_mortality,
  covariates_censor    = selected_covs_censor,
  covariates_final     = selected_covs_final,
  ranking_mortality    = cv_mortality$ranking,
  ranking_censor       = cv_censor$ranking,
  winner_set_mortality = cv_mortality$winner,
  winner_set_censor    = cv_censor$winner,
  content_hash         = digest::digest(hash_input, algo = "sha256")
)

cat("\n============================================================\n")
cat("FROZEN (in memory)\n")
cat("============================================================\n")
cat("Hash   :", frozen_survival$content_hash, "\n")
cat("Death  :", cv_mortality$winner,
    "(", length(selected_covs_mortality), "covariates )\n")
cat("Censor :", cv_censor$winner,
    "(", length(selected_covs_censor), "covariates )\n")
cat("Final  :", length(selected_covs_final), "covariates\n")
 
stopifnot(exists("surv_df"), exists("frozen_survival"))
stopifnot("covariates_final" %in% names(frozen_survival))
cat("Phase D OK\n")
cat("  surv_df rows:", nrow(surv_df), "\n")
cat("  frozen covariates:", length(frozen_survival$covariates_final), "\n")
cat("  hash:", frozen_survival$content_hash, "\n")
 

#=============================================
# Model comparison for survival
#=============================================

# Order Model Purpose 
## 1. Cox proportional hazards Classical benchmark 
## 2. Weibull AFT Parametric benchmark 
## 3. Random Survival Forest Nonlinear machine-learning benchmark 
## 4. XGBoost Cox Boosting benchmark 
## 5. Discrete-time cloglog without spatial effects Establish the contribution of spatial modelling 
## 6. Discrete-time cloglog with spatial IID effects Compare spatial specifications 
## 7.  Discrete-time cloglog + RW1 age + RW2 year + SPDE Your advanced model 
## 8. Bayesian piecewise exponential spatial model Alternative Bayesian spatial survival approach

# Builds the shared modelling frame: reads the 25 covariates from the frozen object, defines the 
# train/test split (hold out 2022–2024), builds the predictor matrices and survival objects, and 
# defines the C-index helper. Nothing is fitted here.


#  SETUP
# Reads covariates from frozen_survival, defines train/test split,
# builds design matrices, and defines the C-index helper.
suppressPackageStartupMessages({
  library(survival); library(glmnet); library(digest)
  library(dplyr); library(tibble); library(data.table)
})
# Optional: set a save directory (NULL = memory only) 
save_dir <- NULL
#  Covariates: read from the frozen object (no hard-coding) 
model_covs <- frozen_survival$covariates_final
stopifnot(all(model_covs %in% names(surv_df)))
cat("Covariates:", length(model_covs), "\n")
cat(paste(model_covs, collapse = ", "), "\n\n")
#  Shared train/test split 
test_years <- 2022:2024
train_idx  <- which(!surv_df$gc_birth_year %in% test_years)
test_idx   <- which( surv_df$gc_birth_year %in% test_years)

X_all <- as.matrix(surv_df[, model_covs, drop = FALSE])
X_tr  <- X_all[train_idx, , drop = FALSE]
X_te  <- X_all[test_idx,  , drop = FALSE]
y_tr  <- survival::Surv(surv_df$exit_age[train_idx], surv_df$event[train_idx])
y_te  <- survival::Surv(surv_df$exit_age[test_idx],  surv_df$event[test_idx])

cat("Train rows:", nrow(X_tr), " Test rows:", nrow(X_te), "\n")
cat("Train events:", sum(surv_df$event[train_idx]),
    " Test events:", sum(surv_df$event[test_idx]), "\n\n")

# ---- C-index helper -------
cindex_safe <- function(lp, y) {
  tryCatch(
    survival::concordance(y ~ lp, reverse = TRUE)$concordance,
    error = function(e) NA_real_)
}

# Fit the 8 models
# Each model is fitted on the same 25 covariates and the same train set, and evaluated by C-index 
# on the same test set. Each model's fitted object and C-index are stored in model_results. Models are 
# wrapped in tryCatch so a single failure (e.g. missing package) does not abort the rest.

# FIT 8 MODELS
# Every model uses the same 25 covariates and the same train/test split.
# Each model's result is stored in model_results$<name> = list(model, cindex).

model_results <- list()
#  Cox PH (ridge)
cat("=== 1. Cox PH (ridge) ===\n")
model_results$cox <- tryCatch({
  fit <- cv.glmnet(X_tr, y_tr, family = "cox", alpha = 0,
                   nfolds = 5, cox.ties = "breslow", type.measure = "C")
  lp  <- as.numeric(predict(fit, X_te, s = "lambda.min", type = "link"))
  ci  <- cindex_safe(lp, y_te)
  cat("C-index:", round(ci, 4), "\n\n")
  list(model = fit, cindex = ci)
}, error = function(e) { cat("FAILED:", conditionMessage(e), "\n\n"); NULL })
#  Weibull AFT
cat("=== 2. Weibull AFT ===\n")
model_results$weibull <- tryCatch({
  df <- as.data.frame(X_tr); df$time <- surv_df$exit_age[train_idx]; df$event <- surv_df$event[train_idx]
  fit <- survival::survreg(survival::Surv(time, event) ~ ., data = df, dist = "weibull")
  lp  <- -predict(fit, newdata = as.data.frame(X_te), type = "lp")
  ci  <- cindex_safe(lp, y_te)
  cat("C-index:", round(ci, 4), "\n\n")
  list(model = fit, cindex = ci)
}, error = function(e) { cat("FAILED:", conditionMessage(e), "\n\n"); NULL })
#  Random Survival Forest
cat("=== 3. Random Survival Forest ===\n")
model_results$rsf <- tryCatch({
  suppressPackageStartupMessages(library(randomForestSRC))
  df <- as.data.frame(X_tr); df$time <- surv_df$exit_age[train_idx]; df$event <- surv_df$event[train_idx]
  set.seed(42)
  fit <- rfsrc(survival::Surv(time, event) ~ ., data = df,
               ntree = 200, mtry = max(1, floor(sqrt(ncol(X_tr)))),
               nodesize = 15, splitrule = "logrank",
               importance = "none", forest = FALSE)
  lp  <- as.numeric(predict(fit, newdata = as.data.frame(X_te))$predicted)
  ci  <- cindex_safe(lp, y_te)
  cat("C-index:", round(ci, 4), "\n\n")
  list(model = fit, cindex = ci)
}, error = function(e) { cat("FAILED:", conditionMessage(e), "\n\n"); NULL })
#  XGBoost Cox
cat("=== 4. XGBoost Cox ===\n")
model_results$xgb <- tryCatch({
  suppressPackageStartupMessages(library(xgboost))
  lab <- ifelse(surv_df$event[train_idx] == 1,
                surv_df$exit_age[train_idx],
                -surv_df$exit_age[train_idx])
  dtr <- xgb.DMatrix(X_tr, label = lab)
  dte <- xgb.DMatrix(X_te)
  set.seed(42)
  fit <- xgb.train(
    params = list(objective = "survival:cox", eval_metric = "cox-nloglik",
                  eta = 0.05, max_depth = 4, subsample = 0.8,
                  colsample_bytree = 0.8, min_child_weight = 10,
                  lambda = 1, alpha = 0),
    data = dtr, nrounds = 300, verbose = 0)
  lp  <- as.numeric(predict(fit, dte))
  ci  <- cindex_safe(lp, y_te)
  cat("C-index:", round(ci, 4), "\n\n")
  list(model = fit, cindex = ci)
}, error = function(e) { cat("FAILED:", conditionMessage(e), "\n\n"); NULL })
#   Discrete-time cloglog (no spatial)
cat("=== 5. cloglog (no spatial) ===\n")
model_results$cloglog <- tryCatch({
  build_pp <- function(X, exit_age, event) {
    n  <- nrow(X)
    nm <- pmax(1L, ceiling(exit_age))
    pp <- data.frame(
      child = rep(seq_len(n), nm),
      month = sequence(nm),
      y     = as.integer(sequence(nm) == rep(nm, nm) & rep(event, nm) == 1L)
    )
    pp <- cbind(pp, X[pp$child, , drop = FALSE])
    pp$period <- factor(ceiling(pp$month / 3), levels = 1:20)
    pp
  }
  pp_tr <- build_pp(X_tr, surv_df$exit_age[train_idx], surv_df$event[train_idx])
  cat("  Person-period rows:", nrow(pp_tr), "\n")
  fit <- glm(y ~ . - child - month, data = pp_tr,
             family = binomial(link = "cloglog"))
  predict_lp <- function(fit, X, exit_age) {
    n <- nrow(X); lp <- numeric(n)
    for (i in seq_len(n)) {
      m <- max(1L, ceiling(exit_age[i]))
      nd <- cbind(as.data.frame(X[i, , drop = FALSE]),
                  data.frame(month = m, period = factor(ceiling(m / 3), levels = 1:20)))
      lp[i] <- predict(fit, newdata = nd, type = "link")
    }
    lp
  }
  lp <- predict_lp(fit, X_te, surv_df$exit_age[test_idx])
  ci <- cindex_safe(lp, y_te)
  cat("C-index:", round(ci, 4), "\n\n")
  list(model = fit, cindex = ci)
}, error = function(e) { cat("FAILED:", conditionMessage(e), "\n\n"); NULL })
#  Discrete-time cloglog + spatial IID
cat("=== 6. cloglog + spatial IID ===\n")
model_results$cloglog_iid <- tryCatch({
  suppressPackageStartupMessages(library(glmmTMB))
  build_pp <- function(X, exit_age, event, spatial) {
    n  <- nrow(X)
    nm <- pmax(1L, ceiling(exit_age))
    pp <- data.frame(
      child = rep(seq_len(n), nm),
      month = sequence(nm),
      y     = as.integer(sequence(nm) == rep(nm, nm) & rep(event, nm) == 1L)
    )
    pp <- cbind(pp, X[pp$child, , drop = FALSE])
    pp$period <- factor(ceiling(pp$month / 3), levels = 1:20)
    pp$spatial_unit <- factor(spatial[pp$child])
    pp
  }
  pp_tr <- build_pp(X_tr, surv_df$exit_age[train_idx],
                    surv_df$event[train_idx],
                    surv_df$spatial_unit[train_idx])
  fit <- glmmTMB(y ~ . - child - month + (1 | spatial_unit),
                 data = pp_tr, family = binomial(link = "cloglog"))
  levs <- levels(pp_tr$spatial_unit)
  predict_lp <- function(fit, X, exit_age, spatial) {
    n <- nrow(X); lp <- numeric(n)
    for (i in seq_len(n)) {
      m <- max(1L, ceiling(exit_age[i]))
      nd <- cbind(as.data.frame(X[i, , drop = FALSE]),
                  data.frame(month = m, period = factor(ceiling(m / 3), levels = 1:20)),
                  data.frame(spatial_unit = factor(spatial[i], levels = levs)))
      lp[i] <- predict(fit, newdata = nd, type = "link",
                       re.form = NA, allow.new.levels = TRUE)
    }
    lp
  }
  lp <- predict_lp(fit, X_te, surv_df$exit_age[test_idx], surv_df$spatial_unit[test_idx])
  ci <- cindex_safe(lp, y_te)
  cat("C-index:", round(ci, 4), "\n\n")
  list(model = fit, cindex = ci)
}, error = function(e) { cat("FAILED:", conditionMessage(e), "\n\n"); NULL })
#  cloglog + RW1(age) + RW2(year) + SPDE
cat("=== 7. cloglog + RW1(age) + RW2(year) + SPDE ===\n")
model_results$inla_spde <- tryCatch({
  suppressPackageStartupMessages({ library(INLA); library(fmesher) })
  # Cell centroids
  cent <- surv_df %>%
    group_by(spatial_unit) %>%
    summarise(lon = mean(longnum), lat = mean(latnum), .groups = "drop") %>%
    filter(!is.na(spatial_unit))
  mesh <- inla.mesh.2d(loc = cbind(cent$lon, cent$lat),
                       max.edge = c(1.5, 4), cutoff = 0.3, offset = c(1, 3))
  spde <- inla.spde2.pcmatern(mesh, alpha = 2,
                              prior.range = c(2, 0.5), prior.sigma = c(1, 0.5))
  A_cell <- inla.spde.make.A(mesh, loc = as.matrix(cent[, c("lon", "lat")]))
  
  build_pp <- function(X, exit_age, event, spatial, birth) {
    n  <- nrow(X)
    nm <- pmax(1L, ceiling(exit_age))
    pp <- data.frame(
      child = rep(seq_len(n), nm),
      month = sequence(nm),
      y     = as.integer(sequence(nm) == rep(nm, nm) & rep(event, nm) == 1L)
    )
    pp <- cbind(pp, X[pp$child, , drop = FALSE])
    pp$age_period  <- factor(ceiling(pp$month / 3), levels = 1:20)
    pp$year_period <- factor(birth[pp$child])
    pp$cell_index  <- match(spatial[pp$child], cent$spatial_unit)
    pp
  }
  pp_tr <- build_pp(X_tr, surv_df$exit_age[train_idx], surv_df$event[train_idx],
                    surv_df$spatial_unit[train_idx], surv_df$gc_birth_year[train_idx])
  keep  <- !is.na(pp_tr$cell_index)
  pp_tr <- pp_tr[keep, ]
  A_pp  <- A_cell[pp_tr$cell_index, ]
  
  form <- y ~ . - child - month - cell_index +
    f(age_period, model = "rw1", constr = TRUE, scale.model = TRUE,
      hyper = list(prec = list(prior = "pc.prec", param = c(1, 0.01)))) +
    f(year_period, model = "rw2", constr = TRUE, scale.model = TRUE,
      hyper = list(prec = list(prior = "pc.prec", param = c(1, 0.01)))) +
    f(cell_index, model = spde)
  
  fit <- inla(form, family = "binomial",
              data = pp_tr[, setdiff(names(pp_tr), "child")],
              control.family = list(link = "cloglog"),
              control.predictor = list(A = A_pp, compute = TRUE, link = 1),
              control.compute = list(dic = TRUE, waic = TRUE),
              control.inla = list(strategy = "adaptive", int.strategy = "eb"),
              verbose = FALSE)
  
  predict_lp <- function(fit, X, exit_age, spatial, birth) {
    n <- nrow(X); lp <- numeric(n)
    for (i in seq_len(n)) {
      m <- max(1L, ceiling(exit_age[i]))
      ci_i <- match(spatial[i], cent$spatial_unit)
      if (is.na(ci_i)) { lp[i] <- NA; next }
      nd <- cbind(as.data.frame(X[i, , drop = FALSE]),
                  data.frame(month = m,
                             age_period  = factor(ceiling(m / 3), levels = 1:20),
                             year_period = factor(birth[i], levels = levels(pp_tr$year_period)),
                             cell_index  = ci_i))
      A_new <- A_cell[ci_i, , drop = FALSE]
      pr <- inla.predict(fit, newdata = nd, A = A_new,
                         control.predictor = list(link = 1),
                         control.mode = list(theta = fit$mode$theta, restart = FALSE))
      lp[i] <- pr$summary.fitted.values$mean
    }
    lp
  }
  lp <- predict_lp(fit, X_te, surv_df$exit_age[test_idx],
                   surv_df$spatial_unit[test_idx], surv_df$gc_birth_year[test_idx])
  ci <- cindex_safe(lp, y_te)
  cat("C-index:", round(ci, 4), "\n\n")
  list(model = fit, cindex = ci)
}, error = function(e) { cat("FAILED:", conditionMessage(e), "\n\n"); NULL })
#  Bayesian piecewise-exponential + spatial
cat("=== 8. Bayesian piecewise-exponential + spatial ===\n")
model_results$pwe <- tryCatch({
  suppressPackageStartupMessages({ library(brms); library(rstan) })
  rstan_options(auto_write = TRUE)
  options(mc.cores = max(1L, parallel::detectCores() - 1L))
  
  breaks <- c(0, 1, 12, 36, 60)
  build_pwe <- function(X, exit_age, event, spatial) {
    out <- vector("list", length(breaks) - 1)
    for (k in seq_along(out)) {
      lo <- breaks[k]; hi <- breaks[k + 1]
      t_k <- pmax(0, pmin(exit_age, hi) - lo)
      y_k <- as.integer(event == 1L & exit_age > lo & exit_age <= hi)
      keep <- t_k > 0 | y_k == 1L
      df <- as.data.frame(X[keep, , drop = FALSE])
      df$y          <- y_k[keep]
      df$interval   <- factor(k, levels = seq_along(out))
      df$log_time   <- log(pmax(t_k[keep], 1e-3))
      df$spatial_unit <- factor(spatial[keep])
      out[[k]] <- df
    }
    do.call(rbind, out)
  }
  pwe_tr <- build_pwe(X_tr, surv_df$exit_age[train_idx],
                      surv_df$event[train_idx],
                      surv_df$spatial_unit[train_idx])
  
  form <- brmsformula(y | trials(1) ~ interval + . - spatial_unit + (1 | spatial_unit),
                      family = binomial(link = "cloglog"))
  fit <- brm(form, data = pwe_tr,
             prior = c(prior(normal(0, 2), class = "b"),
                       prior(exponential(1), class = "sd")),
             chains = 2, iter = 500, warmup = 250,
             control = list(adapt_delta = 0.9),
             seed = 42, silent = 2)
  
  levs <- levels(pwe_tr$spatial_unit)
  predict_lp <- function(fit, X, exit_age, spatial) {
    n <- nrow(X); lp <- numeric(n)
    for (i in seq_len(n)) {
      k <- max(1L, findInterval(exit_age[i], breaks, rightmost.closed = TRUE))
      k <- min(k, length(breaks) - 1)
      t_k <- pmax(0, pmin(exit_age[i], breaks[k + 1]) - breaks[k])
      nd <- cbind(as.data.frame(X[i, , drop = FALSE]),
                  data.frame(interval = factor(k, levels = seq_len(length(breaks) - 1)),
                             log_time = log(pmax(t_k, 1e-3)),
                             spatial_unit = factor(spatial[i], levels = levs)))
      lp[i] <- posterior_linpred(fit, newdata = nd, re_formula = NA)[1]
    }
    lp
  }
  lp <- predict_lp(fit, X_te, surv_df$exit_age[test_idx], surv_df$spatial_unit[test_idx])
  ci <- cindex_safe(lp, y_te)
  cat("C-index:", round(ci, 4), "\n\n")
  list(model = fit, cindex = ci)
}, error = function(e) { cat("FAILED:", conditionMessage(e), "\n\n"); NULL })

# Compare
# Collects the C-index from all 8 models into a single ranked table, prints it, and — only if 
# save_dir was set in Chunk 1 — writes the table and the modelling frame to disk.

# COMPARE 
# Ranks the 8 models by C-index, prints the comparison, and (optionally)
# writes the comparison table and modelling frame to save_dir.
results <- bind_rows(lapply(names(model_results), function(nm) {
  r <- model_results[[nm]]
  if (is.null(r)) return(tibble(model = nm, cindex = NA_real_))
  tibble(model = nm, cindex = r$cindex)
})) %>%
  arrange(desc(cindex)) %>%
  mutate(rank = row_number())
cat("\n============================================================\n")
cat("MODEL COMPARISON — test years", paste(test_years, collapse = "–"), "\n")
cat("Covariates:", length(model_covs), "\n")
cat("============================================================\n")
print(results, row.names = FALSE)

stopifnot(exists("results"), nrow(results) == 8)
cat("Phase E OK\n")
print(results)


#==================================================
# Under-five module
#==================================================

# Reads the 24 under-five covariates from frozen_survival (drops o3 by mechanism), verifies 
# surv_df contains every required column, builds the event/follow-up variables, assigns the 16 
# four-month age bins and the temporal year index, and produces the harmonisation log and variable 
# lineage as in-memory objects.

#  STARTUP, UNDER-FIVE COVARIATES, HARMONISATION (in memory)
suppressPackageStartupMessages({
  library(data.table); library(INLA); library(Matrix)
  library(ggplot2); library(scales); library(digest); library(parallel)
})

inla.setOption(fmesher.evolution.warn = FALSE)
inla.setOption(num.threads = "1:1")
inla.setOption(keep = FALSE)
set.seed(20260101)
global_seed <- 20260101

# ---- Covariates: 25 frozen, minus structurally irrelevant for under-five ----
# Under-five window is 0-59 months — much broader than neonatal. Only the
# weakest distal atmosphere covariate is dropped by mechanism.
# o3  : distal atmosphere, weak under-five mechanism
# Optional stricter drop (uncomment the second line):
# slope, dust, ntl : weakest distal covariates

model_covs_all <- frozen_survival$covariates_final          # 25
not_under5 <- c("o3")
# not_under5 <- c("o3", "slope", "dust", "ntl")             # optional

model_covs <- setdiff(model_covs_all, not_under5)
cat("Frozen covariates     :", length(model_covs_all), "\n")
cat("Dropped by mechanism  :", length(not_under5),
    "—", paste(not_under5, collapse = ", "), "\n")
cat("Under-five covariates :", length(model_covs), "\n")
cat(paste(model_covs, collapse = ", "), "\n\n")
covariates_cat  <- intersect(c("v025", "b4", "b0"), model_covs)
covariates_cont <- setdiff(model_covs, covariates_cat)
covariates      <- c(covariates_cont, covariates_cat)

#   Preconditions  
if (!exists("surv_df", inherits = FALSE))
  stop("surv_df not in memory.")
if (!all(model_covs %in% names(surv_df)))
  stop("Missing covariates in surv_df: ",
       paste(setdiff(model_covs, names(surv_df)), collapse = ", "))
required <- c("longnum", "latnum", "gc_birth_year",
              "age_months", "event")
if (!all(required %in% names(surv_df)))
  stop("Missing survival columns: ",
       paste(setdiff(required, names(surv_df)), collapse = ", "))

#   Copy to data.table  
Pre_cens <- as.data.table(surv_df)
Pre_cens[, row_id_orig := .I]
raw_n <- nrow(Pre_cens)

#   Year index  
Pre_cens[, year_idx := as.integer(factor(gc_birth_year))]
year_levels <- sort(unique(Pre_cens$gc_birth_year))
n_years     <- length(year_levels)

#   Under-five outcome and follow-up  
Pre_cens[, observed_under5     := as.integer(event)]
Pre_cens[, observed_age_months := as.numeric(age_months)]
Pre_cens[, under5_event        := as.integer(observed_under5 == 1)]

Pre_cens[, followup_months := pmin(observed_age_months, 60)]
Pre_cens[, event_month     := fifelse(under5_event == 1,
                                      observed_age_months, NA_real_)]
Pre_cens[, under5_complete := as.integer(observed_age_months >= 60)]
Pre_cens[, right_censored_under5 :=
           as.integer(observed_age_months < 60 & under5_event == 0)]

#   4-month age bins (16 bins: 0-3, 4-7, ..., 56-59, month 60)  
Pre_cens[, age_bin := fifelse(
  followup_months >= 60, 15L,
  as.integer(floor(followup_months / 4L)))]
Pre_cens[, age_bin_label := fifelse(
  age_bin == 15, "month 60",
  paste0("months ", age_bin * 4, "-", age_bin * 4 + 3))]
Pre_cens[, age_bin_idx := age_bin + 1L]

#   Censor status 
Pre_cens[, censor_status_u5 := fifelse(
  under5_event == 1 & observed_age_months <= 59, "death_month0_59",
  fifelse(under5_event == 1 & observed_age_months > 59, "invalid_death_after_59",
          fifelse(under5_event == 0 & observed_age_months >= 60, "survived_month60",
                  fifelse(under5_event == 0 & observed_age_months < 60,  "censored_month0_59",
                          "invalid"))))]

#   Harmonisation log  
harmonisation_log <- data.table(
  step = c("raw_rows","deaths_observed","survivors_observed",
           "right_censored_month0_59","n_temporal_levels",
           "year_min","year_max","n_age_bins",
           "n_covariates","dropped_by_mechanism"),
  value = c(raw_n,
            sum(Pre_cens$under5_event == 1),
            sum(Pre_cens$under5_event == 0),
            sum(Pre_cens$right_censored_under5 == 1),
            n_years, min(year_levels), max(year_levels),
            uniqueN(Pre_cens$age_bin_idx),
            length(model_covs),
            paste(not_under5, collapse = ", ")))

#   Variable lineage  
lineage <- data.table(
  variable = c("row_id_orig","event","age_months","gc_birth_year",
               "under5_event","followup_months","under5_complete",
               "right_censored_under5","censor_status_u5",
               "age_bin","year_idx", covariates),
  role = c("id","raw","raw","temporal",
           "outcome","time","flag","flag","status",
           "time_bin","temporal_index",
           rep("predictor", length(covariates))))

cat("Rows:", raw_n, "| years:", n_years,
    "| age bins used:", uniqueN(Pre_cens$age_bin_idx), "\n")
cat("Under-five covariates used:", length(model_covs), "\n")
  
# Verifies no negative age, no death after month 59, valid bins and year indices. 
# Then restricts to complete cases on the 24 covariates, characterises included vs excluded 
# children, and converts the categorical covariates to factors with explicit reference levels.

#  DATA INTEGRITY + MISSING DATA GATE (in memory only)
 
#  Integrity checks  
integrity <- list(
  no_negative_age   = sum(Pre_cens$observed_age_months < 0, na.rm = TRUE) == 0,
  no_death_after_59 = sum(Pre_cens$observed_age_months > 59 &
                            Pre_cens$under5_event == 1, na.rm = TRUE) == 0,
  unique_row_ids    = nrow(Pre_cens) == uniqueN(Pre_cens$row_id_orig),
  event_binary      = all(Pre_cens$under5_event %in% c(0L, 1L)),
  status_valid      = !any(Pre_cens$censor_status_u5 == "invalid"),
  age_capped_60     = all(Pre_cens$followup_months <= 60, na.rm = TRUE),
  bins_in_range     = all(Pre_cens$age_bin_idx >= 1L) &&
    all(Pre_cens$age_bin_idx <= 16L),
  year_idx_valid    = all(Pre_cens$year_idx >= 1L) &&
    all(Pre_cens$year_idx <= n_years) &&
    !anyNA(Pre_cens$year_idx))

integrity_dt <- data.table(test = names(integrity),
                           pass = unlist(integrity))
print(integrity_dt)
if (any(!unlist(integrity)))
  stop("Data-integrity failure: ",
       paste(names(integrity)[!unlist(integrity)], collapse = ", "))

#  Missingness before gate  
miss_before_gate <- rbindlist(lapply(covariates, function(v) {
  x <- Pre_cens[[v]]
  data.table(variable    = v,
             n_missing   = sum(is.na(x)),
             pct_missing = round(100 * sum(is.na(x)) / length(x), 3))
}))
miss_before_gate <- rbind(
  data.table(variable    = "__any_covariate__",
             n_missing   = sum(!complete.cases(Pre_cens[, ..covariates])),
             pct_missing = round(100 * mean(!complete.cases(Pre_cens[, ..covariates])), 3)),
  miss_before_gate)
print(miss_before_gate)

#   Complete-case gate  
n_before <- nrow(Pre_cens)
keep     <- complete.cases(Pre_cens[, ..covariates])
Pre_cens <- Pre_cens[keep]
Pre_cens[, analysis_row_id := .I]
n_after  <- nrow(Pre_cens)

missing_data_record <- data.table(
  n_before, n_after, n_excluded = n_before - n_after,
  pct_excluded = round(100 * (n_before - n_after) / n_before, 3))
print(missing_data_record)

#   Factor handling  
for (v in covariates_cat)  Pre_cens[[v]] <- factor(Pre_cens[[v]])
for (v in covariates_cont) Pre_cens[[v]] <- as.numeric(as.character(Pre_cens[[v]]))

ref_levels <- data.table(
  variable  = covariates_cat,
  reference = sapply(covariates_cat, function(v) levels(Pre_cens[[v]])[1]),
  n_levels  = sapply(covariates_cat, function(v) nlevels(Pre_cens[[v]])))
print(ref_levels)

cat("Chunk 2 complete. n_after =", n_after, "\n")

# SPDE mesh, person-bin expansion, INLA fit
# Builds the SPDE mesh, expands each child to person-bin rows (one row per 4-month age bin from 
# birth to their censor bin), attaches the 24 covariates and the year index, builds the INLA stack, 
# and fits the binomial cloglog model with f(age_bin_idx, rw1) + f(year_idx, rw2) + covariates + 
# f(spatial_id, Matern SPDE). Prints DIC and WAIC.
 
#---- SPDE MESH + PERSON-BIN EXPANSION + INLA FIT (in memory)  ----
data.table::setDTthreads(1)
inla.setOption(num.threads = "1:1")
inla.setOption(keep = FALSE)
# Mesh 
coords <- as.matrix(Pre_cens[, .(longnum, latnum)])
mesh_u5 <- inla.mesh.2d(
  loc = coords, max.edge = c(2.5, 10), cutoff = 0.6, offset = c(1, 4))
spde_u5 <- inla.spde2.pcmatern(mesh_u5,
                               prior.range = c(2, 0.5), prior.sigma = c(1, 0.5))
cat("Mesh vertices:", mesh_u5$n, "\n")
if (mesh_u5$n > 400) stop("Mesh too fine: ", mesh_u5$n, " vertices")
#   Person-bin expansion 
expand_person_bin <- function(dt) {
  d  <- dt[, .(row_id_orig, t = age_bin, e = under5_event)]
  d[, n := t + 1L]
  dx <- d[rep(seq_len(.N), n)]
  dx[, bin   := seq_len(.N) - 1L, by = row_id_orig]
  dx[, event := as.integer(e == 1 & bin == t)]
  dx[]
}
person_bin <- expand_person_bin(Pre_cens)
rm(expand_person_bin); invisible(gc())
attach_cols <- c("row_id_orig","longnum","latnum","year_idx", covariates)
person_bin <- merge(person_bin,
                    Pre_cens[, attach_cols, with = FALSE],
                    by = "row_id_orig", all.x = TRUE, sort = FALSE)
person_bin[, bin_idx := bin + 1L]
stopifnot(person_bin[event == 1L, .N] == sum(Pre_cens$under5_event))
stopifnot(person_bin[, .N, by = row_id_orig][N > 16L, .N] == 0L)
stopifnot(!anyNA(person_bin[, covariates, with = FALSE]))
stopifnot(!anyNA(person_bin$year_idx))
cat("Person-bin rows:", format(nrow(person_bin), big.mark = ","), "\n")

#  SPDE projection + stack  
A_pb <- inla.spde.make.A(mesh_u5,
                         loc = as.matrix(person_bin[, c("longnum","latnum")]))
eff_df <- data.frame(intercept = 1,
                     bin_idx   = person_bin$bin_idx,
                     year_idx  = person_bin$year_idx,
                     person_bin[, covariates, with = FALSE],
                     check.names = FALSE)
stack_u5 <- inla.stack(
  data    = list(event = person_bin$event),
  A       = list(A_pb, 1),
  effects = list(spatial_id = 1:mesh_u5$n, eff_df),
  tag     = "est")

#   Formula 
formula_u5 <- as.formula(paste(
  "event ~ -1 + intercept",
  "+ f(bin_idx,  model='rw1')",
  "+ f(year_idx, model='rw2')",
  "+", paste(covariates, collapse = " + "),
  "+ f(spatial_id, model = spde_u5)"))
print(formula_u5)

#   Fit  
cat("Starting INLA fit at", format(Sys.time()), "\n")
fit_u5 <- inla(
  formula_u5, family = "binomial", Ntrials = 1,
  data = inla.stack.data(stack_u5),
  control.predictor = list(A = inla.stack.A(stack_u5), compute = FALSE),
  control.compute   = list(dic = TRUE, waic = TRUE, cpo = TRUE, config = TRUE),
  control.family    = list(link = "cloglog"),
  control.inla      = list(strategy = "laplace", int.strategy = "eb"),
  safe = TRUE, verbose = TRUE, num.threads = "1:1")

cat("Finished at", format(Sys.time()), "\n")
cat("DIC :", fit_u5$dic$dic, "\n")
cat("WAIC:", fit_u5$waic$waic, "\n")

fixed_tab <- as.data.table(fit_u5$summary.fixed)
fixed_tab[, variable := rownames(fit_u5$summary.fixed)]
print(fixed_tab)

rm(stack_u5, A_pb, eff_df); invisible(gc())
 
#  Posterior sampling, conditional residual risk, calibration
# Draws 400 joint posterior samples in chunks, computes S(60) and the conditional residual 
# risk 1 − S(60)/S(t) for every child, builds the survival matrix and residual-risk matrix, 
# and computes calibration, AUC, and the O:E ratio. The conditional residual risk is the core 
# methodological innovation: a child censored at month t has probability 1 − S(60)/S(t) of dying 
# before month 60 given they survived to month t.

#---- POSTERIOR SAMPLING + CONDITIONAL RESIDUAL RISK (in memory) ----

set.seed(global_seed)
n_samples  <- 400
chunk_size <- 20

#   Latent index discovery  
ps_probe  <- inla.posterior.sample(1, fit_u5, intern = FALSE)
lat_names <- rownames(ps_probe[[1]]$latent)
rm(ps_probe); invisible(gc())

idx_intercept <- grep("^intercept(:1)?$", lat_names)
if (length(idx_intercept) != 1)
  stop("Intercept: expected 1, found ", length(idx_intercept))
idx_bin     <- grep("^bin_idx:",    lat_names)
idx_year    <- grep("^year_idx:",   lat_names)
idx_spatial <- grep("^spatial_id:", lat_names)
if (length(idx_bin)     == 0) stop("bin_idx block not found")
if (length(idx_year)    == 0) stop("year_idx block not found")
if (length(idx_spatial) == 0) stop("spatial_id block not found")

fixed_names <- setdiff(rownames(fit_u5$summary.fixed), "intercept")
idx_cov <- unlist(lapply(fixed_names, function(nm) {
  w <- which(lat_names == paste0(nm, ":1"))
  if (!length(w)) w <- which(lat_names == nm)
  if (!length(w)) stop("Coefficient not in latent: ", nm)
  w
}))
cov_names <- sub(":1$", "", lat_names[idx_cov])

keep_idx   <- c(idx_intercept, idx_bin, idx_year, idx_spatial, idx_cov)
keep_names <- c("intercept",
                lat_names[idx_bin],
                lat_names[idx_year],
                lat_names[idx_spatial],
                cov_names)

#   Chunked posterior sampling  
lat_kept <- vector("list", n_samples)
counter  <- 0L
for (i in seq(1, n_samples, chunk_size)) {
  k        <- min(chunk_size, n_samples - counter)
  ps_chunk <- inla.posterior.sample(k, fit_u5, intern = FALSE)
  for (j in seq_len(k)) {
    counter <- counter + 1L
    v        <- ps_chunk[[j]]$latent[keep_idx, 1]
    names(v) <- keep_names
    lat_kept[[counter]] <- v
  }
  rm(ps_chunk); invisible(gc())
  cat("  sampled", counter, "/", n_samples, "\n")
}
#   Design matrix + spatial projection  
X_pred <- model.matrix(
  as.formula(paste("~ -1 +", paste(covariates, collapse = " + "))),
  data = Pre_cens)
if (any(!cov_names %in% colnames(X_pred)))
  stop("Missing coefficients in X: ",
       paste(setdiff(cov_names, colnames(X_pred)), collapse = ", "))
X_num <- as.matrix(X_pred[, cov_names, drop = FALSE])

A_sp <- inla.spde.make.A(mesh_u5,
                         loc = as.matrix(Pre_cens[, c("longnum","latnum")]))
year_idx_child <- Pre_cens$year_idx
bin_idx_child  <- Pre_cens$age_bin_idx
#  Survival and residual-risk matrices 
n_children        <- nrow(Pre_cens)
surv_mat          <- matrix(NA_real_, n_children, n_samples)
residual_risk_mat <- matrix(NA_real_, n_children, n_samples)

cat("Building survival and residual-risk matrices...\n")
for (s in seq_len(n_samples)) {
  lat_s     <- lat_kept[[s]]
  b_int     <- lat_s["intercept"]
  b_bin     <- lat_s[grep("^bin_idx:",    names(lat_s))]
  b_year    <- lat_s[grep("^year_idx:",   names(lat_s))]
  b_spatial <- lat_s[grep("^spatial_id:", names(lat_s))]
  b_cov     <- lat_s[cov_names]
  eta_base <- b_int +
    b_year[year_idx_child] +
    as.numeric(X_num %*% b_cov) +
    as.numeric(A_sp  %*% b_spatial)
  h_bin       <- exp(as.numeric(b_bin))
  cum_haz_bin <- cumsum(h_bin)
  S60 <- exp(-exp(eta_base) * cum_haz_bin[16])
  surv_mat[, s] <- S60
  
  cum_haz_at_child <- cum_haz_bin[bin_idx_child]
  S_at_child       <- exp(-exp(eta_base) * cum_haz_at_child)
  residual_risk_mat[, s] <- 1 - S60 / S_at_child
  
  if (s %% 50 == 0) cat("  draw", s, "/", n_samples, "\n")
}
#  Predictions per child 
pred_u5 <- data.table(
  row_id_orig                  = Pre_cens$row_id_orig,
  predicted_survival_60        = rowMeans(surv_mat),
  predicted_under5_risk        = 1 - rowMeans(surv_mat),
  predicted_under5_risk_median = 1 - apply(surv_mat, 1, median),
  predicted_under5_risk_q025   = 1 - apply(surv_mat, 1, quantile, 0.975),
  predicted_under5_risk_q975   = 1 - apply(surv_mat, 1, quantile, 0.025),
  predicted_residual_risk      = rowMeans(residual_risk_mat),
  predicted_residual_risk_q025 = apply(residual_risk_mat, 1, quantile, 0.025),
  predicted_residual_risk_q975 = apply(residual_risk_mat, 1, quantile, 0.975))
#  Calibration + AUC 
obs_rate  <- mean(Pre_cens$under5_event)
pred_rate <- mean(pred_u5$predicted_under5_risk)
cal_tab <- data.table(pred = pred_u5$predicted_under5_risk,
                      obs  = Pre_cens$under5_event)
cal_tab[, decile := cut(pred, breaks = quantile(pred, seq(0,1,0.1)),
                        include.lowest = TRUE, labels = FALSE)]
cal_by_decile <- cal_tab[, .(n = .N,
                             pred_mean = mean(pred),
                             obs_mean  = mean(obs)), by = decile]
print(cal_by_decile)
auc_u5 <- {
  r  <- rank(pred_u5$predicted_under5_risk)
  n1 <- sum(Pre_cens$under5_event == 1)
  n0 <- sum(Pre_cens$under5_event == 0)
  (sum(r[Pre_cens$under5_event == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
cal_summary <- data.table(
  observed_rate    = obs_rate,
  predicted_rate   = pred_rate,
  O_E_ratio        = obs_rate / pred_rate,
  AUC              = auc_u5,
  mean_predicted   = mean(pred_u5$predicted_under5_risk),
  median_predicted = median(pred_u5$predicted_under5_risk))
print(cal_summary)

# Diagnostic: residual risk much smaller than unconditional 
censor_diag <- data.table(
  group = c("Survivors (bin 15)",
            "Censored (bins 0-14)",
            "Observed deaths"),
  n = c(sum(Pre_cens$age_bin == 15L),
        sum(Pre_cens$age_bin < 15L & Pre_cens$under5_event == 0L),
        sum(Pre_cens$under5_event == 1L)),
  mean_unconditional_risk = c(
    mean(pred_u5$predicted_under5_risk[Pre_cens$age_bin == 15L]),
    mean(pred_u5$predicted_under5_risk[Pre_cens$age_bin < 15L &
                                         Pre_cens$under5_event == 0L]),
    NA_real_),
  mean_residual_risk = c(
    mean(pred_u5$predicted_residual_risk[Pre_cens$age_bin == 15L]),
    mean(pred_u5$predicted_residual_risk[Pre_cens$age_bin < 15L &
                                           Pre_cens$under5_event == 0L]),
    NA_real_))
print(censor_diag)

rm(lat_kept); invisible(gc())
cat("\nAUC:", round(auc_u5, 4),
    "| O:E:", round(obs_rate / pred_rate, 3), "\n")
# Final censoring-adjusted dataset and national estimates
# Assembles the per-child posterior probability of dying before month 60 (1 for observed deaths,
# 0 for observed survivors, conditional residual risk for censored children), computes the national 
# U5MR posterior distribution, and prints the before/after censoring table. Nothing is written to disk.
# FINAL CENSORING-ADJUSTED DATASET + NATIONAL ESTIMATES
# Merge child-level data with posterior predictions 
child <- merge(
  Pre_cens[, .(row_id_orig, analysis_row_id,
               longnum, latnum,
               event, under5_event,
               observed_age_months, followup_months, event_month,
               under5_complete, right_censored_under5, censor_status_u5,
               age_bin, year_idx,
               v025, b4, b0, bord, b11,
               water, san, dpt1, hiv, ebf, educ, anem,
               malaria, stunt, wast, diarrh,
               spi3, ndvi, pm25, dust, ntl, slope, elevation, time)],
  pred_u5, by = "row_id_orig", all.x = TRUE, sort = FALSE)
setorder(child, row_id_orig)
n_total <- nrow(child)
child[, under5_original := as.integer(event)]
#  Posterior probability of dying before month 60 
child[, under5_prob_censored_adjusted := fcase(
  censor_status_u5 == "death_month0_59",    1,
  censor_status_u5 == "survived_month60",   0,
  censor_status_u5 == "censored_month0_59", predicted_residual_risk,
  default = NA_real_)]
#   Posterior distribution of national U5MR 
posterior_indicator <- matrix(0, nrow = n_total, ncol = n_samples)
posterior_indicator[child$censor_status_u5 == "death_month0_59", ]  <- 1
posterior_indicator[child$censor_status_u5 == "survived_month60", ] <- 0
cens_idx <- which(child$censor_status_u5 == "censored_month0_59")
posterior_indicator[cens_idx, ] <- residual_risk_mat[cens_idx, ]
u5mr_posterior <- 1000 * colMeans(posterior_indicator)
#  Expected counts  
n_before_die             <- sum(child$under5_original)
expected_deaths_censored <- sum(rowMeans(residual_risk_mat[cens_idx, , drop = FALSE]))
n_after_die              <- n_before_die + expected_deaths_censored

section9b_summary <- list(
  n_total                  = as.numeric(n_total),
  n_deaths_original        = as.numeric(n_before_die),
  expected_deaths_censored = as.numeric(expected_deaths_censored),
  n_deaths_adjusted        = as.numeric(n_after_die),
  n_survivors_original     = as.numeric(n_total - n_before_die),
  n_censored               = as.integer(length(cens_idx)),
  u5mr_before_per_1000     = as.numeric(1000 * n_before_die / n_total),
  u5mr_after_per_1000      = as.numeric(1000 * n_after_die / n_total),
  u5mr_change_per_1000     = as.numeric(1000 * expected_deaths_censored / n_total),
  u5mr_posterior_mean      = as.numeric(mean(u5mr_posterior)),
  u5mr_posterior_median    = as.numeric(median(u5mr_posterior)),
  u5mr_posterior_q025      = as.numeric(quantile(u5mr_posterior, 0.025)),
  u5mr_posterior_q975      = as.numeric(quantile(u5mr_posterior, 0.975)))
print(section9b_summary)
#   Summary tables 
u5mr_estimate <- data.table(
  metric = c("posterior_mean_per_1000","posterior_median_per_1000",
             "q025_per_1000","q975_per_1000"),
  value  = c(mean(u5mr_posterior), median(u5mr_posterior),
             quantile(u5mr_posterior, 0.025),
             quantile(u5mr_posterior, 0.975)))
print(u5mr_estimate)

before_after_table <- data.table(
  category = c("Total children",
               "Observed deaths (event = 1)",
               "Expected additional deaths among censored",
               "Adjusted total deaths",
               "Right-censored before month 60",
               "Crude U5MR per 1,000",
               "Adjusted U5MR per 1,000 (posterior mean)",
               "Adjusted U5MR 95% CrI lower",
               "Adjusted U5MR 95% CrI upper"),
  value = c(n_total, n_before_die,
            round(expected_deaths_censored, 2),
            round(n_after_die, 2),
            length(cens_idx),
            round(1000 * n_before_die / n_total, 2),
            round(mean(u5mr_posterior), 2),
            round(quantile(u5mr_posterior, 0.025), 2),
            round(quantile(u5mr_posterior, 0.975), 2)))
print(before_after_table)

censor_breakdown <- data.table(
  group = c("Died month 0-59 (observed)",
            "Survived to month 60 (observed)",
            "Right-censored before month 60",
            "  of which: expected deaths (posterior mean)",
            "TOTAL"),
  n = c(sum(child$censor_status_u5 == "death_month0_59"),
        sum(child$censor_status_u5 == "survived_month60"),
        length(cens_idx),
        round(expected_deaths_censored, 2),
        n_total))
censor_breakdown[, percent := round(100 * n / n_total, 3)]
print(censor_breakdown)
#   National posterior summary  
national_draws <- colMeans(1 - surv_mat)

national_summary <- data.table(
  metric = c("posterior_mean","posterior_median","q025","q975",
             "rate_per_1000_mean","rate_per_1000_q025","rate_per_1000_q975"),
  value  = c(mean(national_draws), median(national_draws),
             quantile(national_draws, 0.025),
             quantile(national_draws, 0.975),
             1000 * mean(national_draws),
             1000 * quantile(national_draws, 0.025),
             1000 * quantile(national_draws, 0.975)))
print(national_summary)
#   Final child-level dataset (in memory)  
under5_final <- child[, c(
  "row_id_orig", "analysis_row_id",
  "longnum", "latnum",
  "under5_original",
  "under5_prob_censored_adjusted",
  "predicted_under5_risk",
  "predicted_residual_risk",
  "predicted_residual_risk_q025",
  "predicted_residual_risk_q975",
  "predicted_survival_60",
  "censor_status_u5",
  "age_bin", "year_idx",
  "observed_age_months", "followup_months", "event_month",
  "under5_complete", "right_censored_under5",
  covariates), with = FALSE]
cat("\n=== UNDER-FIVE MODULE COMPLETE ===\n")
cat("Children analysed        :", n_total, "\n")
cat("Observed deaths          :", n_before_die, "\n")
cat("Expected censored deaths :", round(expected_deaths_censored, 2), "\n")
cat("Adjusted deaths          :", round(n_after_die, 2), "\n")
cat("Crude U5MR per 1,000     :", round(1000 * n_before_die / n_total, 2), "\n")
cat("Adjusted U5MR per 1,000  :", round(mean(u5mr_posterior), 2), "\n")
cat("95% CrI                  :",
    round(quantile(u5mr_posterior, 0.025), 2), "-",
    round(quantile(u5mr_posterior, 0.975), 2), "\n")
cat("AUC                      :", round(auc_u5, 4), "\n")
cat("O:E                      :", round(obs_rate / pred_rate, 3), "\n")

stopifnot(exists("under5_final"), exists("section9b_summary"))
cat("Under-five OK:", nrow(under5_final), "rows\n")
cat("  U5MR:", section9b_summary$u5mr_posterior_mean, "per 1,000\n")


#==========================
   # Post-neonatal module
#==========================

# Reads the 24 post-neonatal covariates from frozen_survival (drops o3 by mechanism), verifies surv_df, 
# applies the post-neonatal entry filter (age_days \>= 28), builds the event/follow-up variables, 
# assigns the 12 monthly bins and the temporal year index, and produces the harmonisation log and 
# variable lineage as in-memory objects.

#  STARTUP, POST-NEONATAL COVARIATES, HARMONISATION (in memory)

inla.setOption(fmesher.evolution.warn = FALSE)
inla.setOption(num.threads = "1:1")
inla.setOption(keep = FALSE)

set.seed(20260101)
global_seed <- 20260101

#   Covariates: 25 frozen, minus structurally irrelevant for post-neonatal
# Post-neonatal window is 28 days – 11 months. Most covariates are relevant.
# Only the weakest distal atmosphere covariate is dropped by mechanism.
#   o3  : distal atmosphere, weak post-neonatal mechanism
# Optional stricter drop (uncomment the second line):
#   slope, dust, ntl : weakest distal covariates
model_covs_all <- frozen_survival$covariates_final          # 25
not_postneo <- c("o3")
# not_postneo <- c("o3", "slope", "dust", "ntl")            # optional
model_covs <- setdiff(model_covs_all, not_postneo)
cat("Frozen covariates      :", length(model_covs_all), "\n")
cat("Dropped by mechanism   :", length(not_postneo),
    "—", paste(not_postneo, collapse = ", "), "\n")
cat("Post-neonatal covariates:", length(model_covs), "\n")
cat(paste(model_covs, collapse = ", "), "\n\n")
covariates_cat  <- intersect(c("v025", "b4", "b0"), model_covs)
covariates_cont <- setdiff(model_covs, covariates_cat)
covariates      <- c(covariates_cont, covariates_cat)
# Preconditions 
if (!exists("surv_df", inherits = FALSE))
  stop("surv_df not in memory.")
if (!all(model_covs %in% names(surv_df)))
  stop("Missing covariates in surv_df: ",
       paste(setdiff(model_covs, names(surv_df)), collapse = ", "))
required <- c("longnum", "latnum", "gc_birth_year",
              "age_days", "age_months", "event")
if (!all(required %in% names(surv_df)))
  stop("Missing survival columns: ",
       paste(setdiff(required, names(surv_df)), collapse = ", "))
# Copy to data.table 
Pre_cens <- as.data.table(surv_df)
Pre_cens[, row_id_orig := .I]
raw_n <- nrow(Pre_cens)
#  POST-NEONATAL ENTRY FILTER (age_days >= 28) 
n_raw_pre_filter <- nrow(Pre_cens)
Pre_cens <- Pre_cens[age_days >= 28]
n_post_entry       <- nrow(Pre_cens)
n_removed_neonatal <- n_raw_pre_filter - n_post_entry
#   AGE RECODING (cap at 12; 0 -> 1)  
n_capped_above12 <- Pre_cens[age_months > 12, .N]
Pre_cens[age_months > 12, age_months := 12]
n_recoded_zero <- Pre_cens[age_months == 0, .N]
Pre_cens[age_months == 0, age_months := 1]
#   Year index 
Pre_cens[, year_idx := as.integer(factor(gc_birth_year))]
year_levels <- sort(unique(Pre_cens$gc_birth_year))
n_years     <- length(year_levels)
#   Post-neonatal outcome and follow-up 
Pre_cens[, observed_postneo    := as.integer(event)]
Pre_cens[, observed_age_months := as.numeric(age_months)]
Pre_cens[, postneo_event       := as.integer(observed_postneo == 1 &
                                               observed_age_months >= 1 &
                                               observed_age_months <= 11)]
Pre_cens[, followup_months     := pmin(observed_age_months, 12)]
Pre_cens[, event_month         := fifelse(postneo_event == 1,
                                          observed_age_months, NA_real_)]
Pre_cens[, postneo_complete    := as.integer(observed_age_months >= 12)]
Pre_cens[, right_censored_postneo := as.integer(observed_age_months < 12 &
                                                  postneo_event == 0)]
#   monthly bins (months 1..12)  
Pre_cens[, month_idx := as.integer(age_months)]
stopifnot(all(Pre_cens$month_idx >= 1L), all(Pre_cens$month_idx <= 12L))
#  Censor status 
Pre_cens[, censor_status_pn := fifelse(
  postneo_event == 1, "death_month1_11",
  fifelse(observed_age_months >= 12, "survived_month12",
          fifelse(observed_age_months < 12,  "censored_month1_11",
                  "invalid")))]
#  Harmonisation log 
harmonisation_log <- data.table(
  step = c("raw_rows","removed_neonatal_entry","age_capped_above12",
           "age_zero_recoded_to_1","deaths_observed",
           "survivors_observed","right_censored_month1_11",
           "n_temporal_levels","year_min","year_max",
           "n_covariates","dropped_by_mechanism"),
  value = c(raw_n, n_removed_neonatal, n_capped_above12,
            n_recoded_zero,
            sum(Pre_cens$postneo_event == 1),
            sum(Pre_cens$postneo_complete == 1),
            sum(Pre_cens$right_censored_postneo == 1),
            n_years, min(year_levels), max(year_levels),
            length(model_covs),
            paste(not_postneo, collapse = ", ")))
#   Variable lineage 
lineage <- data.table(
  variable = c("row_id_orig","event","age_days","age_months","gc_birth_year",
               "postneo_event","followup_months","postneo_complete",
               "right_censored_postneo","censor_status_pn",
               "month_idx","year_idx", covariates),
  role = c("id","raw","raw","time","temporal",
           "outcome","time","flag","flag","status",
           "time_bin","temporal_index",
           rep("predictor", length(covariates))))
cat("Rows after filter:", n_post_entry,
    "| neonatal removed:", n_removed_neonatal,
    "| years:", n_years, "\n")
cat("Post-neonatal covariates used:", length(model_covs), "\n")
# erifies no death after month 11, valid month and year indices, no neonatal entry left. 
# Then restricts to complete cases on the 24 covariates, characterises included vs excluded children, 
# and converts the categorical covariates to factors with explicit reference levels.
#  DATA INTEGRITY + MISSING DATA GATE (in memory only)
#  Integrity checks  
integrity <- list(
  no_death_above_11 = sum(Pre_cens$observed_age_months > 11 &
                            Pre_cens$postneo_event == 1, na.rm = TRUE) == 0,
  unique_row_ids    = nrow(Pre_cens) == uniqueN(Pre_cens$row_id_orig),
  event_binary      = all(Pre_cens$postneo_event %in% c(0L, 1L)),
  status_valid      = !any(Pre_cens$censor_status_pn == "invalid"),
  age_in_range      = all(Pre_cens$followup_months >= 1 &
                            Pre_cens$followup_months <= 12, na.rm = TRUE),
  no_neonatal_left  = all(Pre_cens$age_days >= 28, na.rm = TRUE),
  month_idx_valid   = all(Pre_cens$month_idx >= 1L) &&
    all(Pre_cens$month_idx <= 12L),
  year_idx_valid    = all(Pre_cens$year_idx >= 1L) &&
    all(Pre_cens$year_idx <= n_years) &&
    !anyNA(Pre_cens$year_idx))
integrity_dt <- data.table(test = names(integrity),
                           pass = unlist(integrity))
print(integrity_dt)
if (any(!unlist(integrity)))
  stop("Data-integrity failure: ",
       paste(names(integrity)[!unlist(integrity)], collapse = ", "))
#   Missingness before gate  
miss_before_gate <- rbindlist(lapply(covariates, function(v) {
  x <- Pre_cens[[v]]
  data.table(variable    = v,
             n_missing   = sum(is.na(x)),
             pct_missing = round(100 * sum(is.na(x)) / length(x), 3))
}))
miss_before_gate <- rbind(
  data.table(variable    = "__any_covariate__",
             n_missing   = sum(!complete.cases(Pre_cens[, ..covariates])),
             pct_missing = round(100 * mean(!complete.cases(Pre_cens[, ..covariates])), 3)),
  miss_before_gate)
print(miss_before_gate)
#   Complete-case gate  
n_before <- nrow(Pre_cens)
keep     <- complete.cases(Pre_cens[, ..covariates])
Pre_cens <- Pre_cens[keep]
Pre_cens[, analysis_row_id := .I]
n_after  <- nrow(Pre_cens)

missing_data_record <- data.table(
  n_before, n_after, n_excluded = n_before - n_after,
  pct_excluded = round(100 * (n_before - n_after) / n_before, 3))
print(missing_data_record)
#   Factor handling  
for (v in covariates_cat)  Pre_cens[[v]] <- factor(Pre_cens[[v]])
for (v in covariates_cont) Pre_cens[[v]] <- as.numeric(as.character(Pre_cens[[v]]))

ref_levels <- data.table(
  variable  = covariates_cat,
  reference = sapply(covariates_cat, function(v) levels(Pre_cens[[v]])[1]),
  n_levels  = sapply(covariates_cat, function(v) nlevels(Pre_cens[[v]])))
print(ref_levels)
cat("Chunk 2 complete. n_after =", n_after, "\n")
 
# Builds the SPDE mesh, expands each child to person-month rows (one row per month from 1 to their 
# censor month), attaches the 24 covariates and the year index, builds the INLA stack, and fits the 
# binomial cloglog model with f(month_idx, rw1) + f(year_idx, rw2) + covariates + f(spatial_id, 
# Matern SPDE). Prints DIC and WAIC.
# SPDE MESH + PERSON-MONTH EXPANSION + INLA FIT (in memory)
data.table::setDTthreads(1)
inla.setOption(num.threads = "1:1")
inla.setOption(keep = FALSE)
#  Mesh 
coords <- as.matrix(Pre_cens[, .(longnum, latnum)])
mesh_pn <- inla.mesh.2d(
  loc = coords, max.edge = c(2.5, 10), cutoff = 0.6, offset = c(1, 4))
spde_pn <- inla.spde2.pcmatern(mesh_pn,
                               prior.range = c(2, 0.5), prior.sigma = c(1, 0.5))
cat("Mesh vertices:", mesh_pn$n, "\n")
if (mesh_pn$n > 400) stop("Mesh too fine: ", mesh_pn$n, " vertices")
#   Person-month expansion  
expand_person_month <- function(dt) {
  d  <- dt[, .(row_id_orig, t = month_idx, e = postneo_event)]
  d[, n := t]
  dx <- d[rep(seq_len(.N), n)]
  dx[, month := seq_len(.N), by = row_id_orig]
  dx[, event := as.integer(e == 1 & month == t)]
  dx[]
}
person_month <- expand_person_month(Pre_cens)
rm(expand_person_month); invisible(gc())
attach_cols <- c("row_id_orig","longnum","latnum","year_idx", covariates)
person_month <- merge(person_month,
                      Pre_cens[, attach_cols, with = FALSE],
                      by = "row_id_orig", all.x = TRUE, sort = FALSE)
stopifnot(person_month[event == 1L, .N] == sum(Pre_cens$postneo_event))
stopifnot(person_month[, .N, by = row_id_orig][N > 12L, .N] == 0L)
stopifnot(!anyNA(person_month[, covariates, with = FALSE]))
stopifnot(!anyNA(person_month$year_idx))
cat("Person-month rows:", format(nrow(person_month), big.mark = ","), "\n")
#   SPDE projection + stack  
A_pm <- inla.spde.make.A(mesh_pn,
                         loc = as.matrix(person_month[, c("longnum","latnum")]))
eff_df <- data.frame(intercept = 1,
                     month_idx = person_month$month,
                     year_idx  = person_month$year_idx,
                     person_month[, covariates, with = FALSE],
                     check.names = FALSE)

stack_pn <- inla.stack(
  data    = list(event = person_month$event),
  A       = list(A_pm, 1),
  effects = list(spatial_id = 1:mesh_pn$n, eff_df),
  tag     = "est")
#   Formula  
formula_pn <- as.formula(paste(
  "event ~ -1 + intercept",
  "+ f(month_idx, model='rw1')",
  "+ f(year_idx,  model='rw2')",
  "+", paste(covariates, collapse = " + "),
  "+ f(spatial_id, model = spde_pn)"))
print(formula_pn)

#   Fit  
cat("Starting INLA fit at", format(Sys.time()), "\n")
fit_pn <- inla(
  formula_pn, family = "binomial", Ntrials = 1,
  data = inla.stack.data(stack_pn),
  control.predictor = list(A = inla.stack.A(stack_pn), compute = FALSE),
  control.compute   = list(dic = TRUE, waic = TRUE, cpo = TRUE, config = TRUE),
  control.family    = list(link = "cloglog"),
  control.inla      = list(strategy = "laplace", int.strategy = "eb"),
  safe = TRUE, verbose = TRUE, num.threads = "1:1")
cat("Finished at", format(Sys.time()), "\n")
cat("DIC :", fit_pn$dic$dic, "\n")
cat("WAIC:", fit_pn$waic$waic, "\n")
fixed_tab <- as.data.table(fit_pn$summary.fixed)
fixed_tab[, variable := rownames(fit_pn$summary.fixed)]
print(fixed_tab)
rm(stack_pn, A_pm, eff_df); invisible(gc())

# Draws 400 joint posterior samples in chunks, computes S(12) and the conditional residual 
# risk 1 − S(12)/S(t) for every child, builds the survival matrix and residual-risk matrix,
# and computes calibration, AUC, and the O:E ratio. The conditional residual risk is the core 
# methodological innovation: a child censored at month t has probability 1 − S(12)/S(t) of dying 
#  month 12 given they survived to month t.
#   POSTERIOR SAMPLING + CONDITIONAL RESIDUAL RISK (in memory)
set.seed(global_seed)
n_samples  <- 400
chunk_size <- 20
#   Latent index discovery  
ps_probe  <- inla.posterior.sample(1, fit_pn, intern = FALSE)
lat_names <- rownames(ps_probe[[1]]$latent)
rm(ps_probe); invisible(gc())
idx_intercept <- grep("^intercept(:1)?$", lat_names)
if (length(idx_intercept) != 1)
  stop("Intercept: expected 1, found ", length(idx_intercept))
idx_month   <- grep("^month_idx:",  lat_names)
idx_year    <- grep("^year_idx:",   lat_names)
idx_spatial <- grep("^spatial_id:", lat_names)
if (length(idx_month)   == 0) stop("month_idx block not found")
if (length(idx_year)    == 0) stop("year_idx block not found")
if (length(idx_spatial) == 0) stop("spatial_id block not found")

fixed_names <- setdiff(rownames(fit_pn$summary.fixed), "intercept")
idx_cov <- unlist(lapply(fixed_names, function(nm) {
  w <- which(lat_names == paste0(nm, ":1"))
  if (!length(w)) w <- which(lat_names == nm)
  if (!length(w)) stop("Coefficient not in latent: ", nm)
  w
}))
cov_names <- sub(":1$", "", lat_names[idx_cov])

keep_idx   <- c(idx_intercept, idx_month, idx_year, idx_spatial, idx_cov)
keep_names <- c("intercept",
                lat_names[idx_month],
                lat_names[idx_year],
                lat_names[idx_spatial],
                cov_names)
#  Chunked posterior sampling  
lat_kept <- vector("list", n_samples)
counter  <- 0L
for (i in seq(1, n_samples, chunk_size)) {
  k        <- min(chunk_size, n_samples - counter)
  ps_chunk <- inla.posterior.sample(k, fit_pn, intern = FALSE)
  for (j in seq_len(k)) {
    counter <- counter + 1L
    v        <- ps_chunk[[j]]$latent[keep_idx, 1]
    names(v) <- keep_names
    lat_kept[[counter]] <- v
  }
  rm(ps_chunk); invisible(gc())
  cat("  sampled", counter, "/", n_samples, "\n")
}
#  Design matrix + spatial projection  
X_pred <- model.matrix(
  as.formula(paste("~ -1 +", paste(covariates, collapse = " + "))),
  data = Pre_cens)
if (any(!cov_names %in% colnames(X_pred)))
  stop("Missing coefficients in X: ",
       paste(setdiff(cov_names, colnames(X_pred)), collapse = ", "))
X_num <- as.matrix(X_pred[, cov_names, drop = FALSE])
A_sp <- inla.spde.make.A(mesh_pn,
                         loc = as.matrix(Pre_cens[, c("longnum","latnum")]))
year_idx_child  <- Pre_cens$year_idx
month_idx_child <- Pre_cens$month_idx
#   Survival and residual-risk matrices 
n_children        <- nrow(Pre_cens)
surv_mat          <- matrix(NA_real_, n_children, n_samples)
residual_risk_mat <- matrix(NA_real_, n_children, n_samples)

cat("Building survival and residual-risk matrices...\n")
for (s in seq_len(n_samples)) {
  lat_s     <- lat_kept[[s]]
  b_int     <- lat_s["intercept"]
  b_month   <- lat_s[grep("^month_idx:",  names(lat_s))]
  b_year    <- lat_s[grep("^year_idx:",   names(lat_s))]
  b_spatial <- lat_s[grep("^spatial_id:", names(lat_s))]
  b_cov     <- lat_s[cov_names]
  
  eta_base <- b_int +
    b_year[year_idx_child] +
    as.numeric(X_num %*% b_cov) +
    as.numeric(A_sp  %*% b_spatial)
  
  h_month       <- exp(as.numeric(b_month))
  cum_haz_month <- cumsum(h_month)
  
  S12 <- exp(-exp(eta_base) * cum_haz_month[12])
  surv_mat[, s] <- S12
  
  cum_haz_at_child <- cum_haz_month[month_idx_child]
  S_at_child       <- exp(-exp(eta_base) * cum_haz_at_child)
  residual_risk_mat[, s] <- 1 - S12 / S_at_child
  
  if (s %% 50 == 0) cat("  draw", s, "/", n_samples, "\n")
}
#   Predictions per child  
pred_pn <- data.table(
  row_id_orig                   = Pre_cens$row_id_orig,
  predicted_survival_12         = rowMeans(surv_mat),
  predicted_postneo_risk        = 1 - rowMeans(surv_mat),
  predicted_postneo_risk_median = 1 - apply(surv_mat, 1, median),
  predicted_postneo_risk_q025   = 1 - apply(surv_mat, 1, quantile, 0.975),
  predicted_postneo_risk_q975   = 1 - apply(surv_mat, 1, quantile, 0.025),
  predicted_residual_risk       = rowMeans(residual_risk_mat),
  predicted_residual_risk_q025  = apply(residual_risk_mat, 1, quantile, 0.025),
  predicted_residual_risk_q975  = apply(residual_risk_mat, 1, quantile, 0.975))
#   Calibration + AUC  
obs_rate  <- mean(Pre_cens$postneo_event)
pred_rate <- mean(pred_pn$predicted_postneo_risk)

cal_tab <- data.table(pred = pred_pn$predicted_postneo_risk,
                      obs  = Pre_cens$postneo_event)
cal_tab[, decile := cut(pred, breaks = quantile(pred, seq(0,1,0.1)),
                        include.lowest = TRUE, labels = FALSE)]
cal_by_decile <- cal_tab[, .(n = .N,
                             pred_mean = mean(pred),
                             obs_mean  = mean(obs)), by = decile]
print(cal_by_decile)

auc_pn <- {
  r  <- rank(pred_pn$predicted_postneo_risk)
  n1 <- sum(Pre_cens$postneo_event == 1)
  n0 <- sum(Pre_cens$postneo_event == 0)
  (sum(r[Pre_cens$postneo_event == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
cal_summary <- data.table(
  observed_rate    = obs_rate,
  predicted_rate   = pred_rate,
  O_E_ratio        = obs_rate / pred_rate,
  AUC              = auc_pn,
  mean_predicted   = mean(pred_pn$predicted_postneo_risk),
  median_predicted = median(pred_pn$predicted_postneo_risk))
print(cal_summary)
#   Diagnostic: residual risk much smaller than unconditional  
censor_diag <- data.table(
  group = c("Survivors (month 12)",
            "Censored (months 1-11)",
            "Observed post-neonatal deaths"),
  n = c(sum(Pre_cens$month_idx == 12L),
        sum(Pre_cens$month_idx < 12L & Pre_cens$postneo_event == 0L),
        sum(Pre_cens$postneo_event == 1L)),
  mean_unconditional_risk = c(
    mean(pred_pn$predicted_postneo_risk[Pre_cens$month_idx == 12L]),
    mean(pred_pn$predicted_postneo_risk[Pre_cens$month_idx < 12L &
                                          Pre_cens$postneo_event == 0L]),
    NA_real_),
  mean_residual_risk = c(
    mean(pred_pn$predicted_residual_risk[Pre_cens$month_idx == 12L]),
    mean(pred_pn$predicted_residual_risk[Pre_cens$month_idx < 12L &
                                           Pre_cens$postneo_event == 0L]),
    NA_real_))
print(censor_diag)

rm(lat_kept); invisible(gc())
cat("\nAUC:", round(auc_pn, 4),
    "| O:E:", round(obs_rate / pred_rate, 3), "\n")
# Assembles the per-child posterior probability of dying before month 12 (1 for observed post-neonatal 
# deaths, 0 for observed survivors to month 12, conditional residual risk for censored children), 
# computes the national PNMR posterior distribution, and prints the before/after censoring table. 
# Nothing is written to disk.

# FINAL CENSORING-ADJUSTED DATASET + NATIONAL ESTIMATES
#   Merge child-level data with posterior predictions  
child <- merge(
  Pre_cens[, .(row_id_orig, analysis_row_id,
               longnum, latnum,
               event, postneo_event,
               observed_age_months, followup_months, event_month,
               postneo_complete, right_censored_postneo, censor_status_pn,
               month_idx, year_idx,
               v025, b4, b0, bord, b11,
               water, san, dpt1, hiv, ebf, educ, anem,
               malaria, stunt, wast, diarrh,
               spi3, ndvi, pm25, dust, ntl, slope, elevation, time)],
  pred_pn, by = "row_id_orig", all.x = TRUE, sort = FALSE)
setorder(child, row_id_orig)
n_total <- nrow(child)
child[, postneo_original := as.integer(event)]
#  Posterior probability of dying before month 12  
child[, postneo_prob_censored_adjusted := fcase(
  censor_status_pn == "death_month1_11",    1,
  censor_status_pn == "survived_month12",   0,
  censor_status_pn == "censored_month1_11", predicted_residual_risk,
  default = NA_real_)]
#   Posterior distribution of national PNMR 
posterior_indicator <- matrix(0, nrow = n_total, ncol = n_samples)
posterior_indicator[child$censor_status_pn == "death_month1_11", ]  <- 1
posterior_indicator[child$censor_status_pn == "survived_month12", ] <- 0
cens_idx <- which(child$censor_status_pn == "censored_month1_11")
posterior_indicator[cens_idx, ] <- residual_risk_mat[cens_idx, ]
pnr_posterior <- 1000 * colMeans(posterior_indicator)

#   Expected counts  
n_before_die             <- sum(child$postneo_original)
expected_deaths_censored <- sum(rowMeans(residual_risk_mat[cens_idx, , drop = FALSE]))
n_after_die              <- n_before_die + expected_deaths_censored
section9b_summary <- list(
  n_total                  = as.numeric(n_total),
  n_deaths_original        = as.numeric(n_before_die),
  expected_deaths_censored = as.numeric(expected_deaths_censored),
  n_deaths_adjusted        = as.numeric(n_after_die),
  n_survivors_original     = as.numeric(n_total - n_before_die),
  n_censored               = as.integer(length(cens_idx)),
  pnmr_before_per_1000     = as.numeric(1000 * n_before_die / n_total),
  pnmr_after_per_1000      = as.numeric(1000 * n_after_die / n_total),
  pnmr_change_per_1000     = as.numeric(1000 * expected_deaths_censored / n_total),
  pnmr_posterior_mean      = as.numeric(mean(pnr_posterior)),
  pnmr_posterior_median    = as.numeric(median(pnr_posterior)),
  pnmr_posterior_q025      = as.numeric(quantile(pnr_posterior, 0.025)),
  pnmr_posterior_q975      = as.numeric(quantile(pnr_posterior, 0.975)))
print(section9b_summary)
#   Summary tables 
pnr_estimate <- data.table(
  metric = c("posterior_mean_per_1000","posterior_median_per_1000",
             "q025_per_1000","q975_per_1000"),
  value  = c(mean(pnr_posterior), median(pnr_posterior),
             quantile(pnr_posterior, 0.025),
             quantile(pnr_posterior, 0.975)))
print(pnr_estimate)
before_after_table <- data.table(
  category = c("Total children",
               "Observed post-neonatal deaths (event = 1, age 1-11 m)",
               "Expected additional deaths among censored",
               "Adjusted total deaths",
               "Right-censored before month 12",
               "Crude PNMR per 1,000",
               "Adjusted PNMR per 1,000 (posterior mean)",
               "Adjusted PNMR 95% CrI lower",
               "Adjusted PNMR 95% CrI upper"),
  value = c(n_total, n_before_die,
            round(expected_deaths_censored, 2),
            round(n_after_die, 2),
            length(cens_idx),
            round(1000 * n_before_die / n_total, 2),
            round(mean(pnr_posterior), 2),
            round(quantile(pnr_posterior, 0.025), 2),
            round(quantile(pnr_posterior, 0.975), 2)))
print(before_after_table)

censor_breakdown <- data.table(
  group = c("Died months 1-11 (observed)",
            "Survived to month 12 (observed)",
            "Right-censored before month 12",
            "  of which: expected deaths (posterior mean)",
            "TOTAL"),
  n = c(sum(child$censor_status_pn == "death_month1_11"),
        sum(child$censor_status_pn == "survived_month12"),
        length(cens_idx),
        round(expected_deaths_censored, 2),
        n_total))
censor_breakdown[, percent := round(100 * n / n_total, 3)]
print(censor_breakdown)
#   National posterior summary  
national_draws <- colMeans(1 - surv_mat)
national_summary <- data.table(
  metric = c("posterior_mean","posterior_median","q025","q975",
             "rate_per_1000_mean","rate_per_1000_q025","rate_per_1000_q975"),
  value  = c(mean(national_draws), median(national_draws),
             quantile(national_draws, 0.025),
             quantile(national_draws, 0.975),
             1000 * mean(national_draws),
             1000 * quantile(national_draws, 0.025),
             1000 * quantile(national_draws, 0.975)))
print(national_summary)
#  Final child-level dataset (in memory)  
postneo_final <- child[, c(
  "row_id_orig", "analysis_row_id",
  "longnum", "latnum",
  "postneo_original",
  "postneo_prob_censored_adjusted",
  "predicted_postneo_risk",
  "predicted_residual_risk",
  "predicted_residual_risk_q025",
  "predicted_residual_risk_q975",
  "predicted_survival_12",
  "censor_status_pn",
  "month_idx",
  "observed_age_months", "followup_months", "event_month",
  "postneo_complete", "right_censored_postneo",
  covariates), with = FALSE]
cat("\n=== POST-NEONATAL MODULE COMPLETE ===\n")
cat("Children analysed        :", n_total, "\n")
cat("Observed deaths          :", n_before_die, "\n")
cat("Expected censored deaths :", round(expected_deaths_censored, 2), "\n")
cat("Adjusted deaths          :", round(n_after_die, 2), "\n")
cat("Crude PNMR per 1,000     :", round(1000 * n_before_die / n_total, 2), "\n")
cat("Adjusted PNMR per 1,000  :", round(mean(pnr_posterior), 2), "\n")
cat("95% CrI                  :",bround(quantile(pnr_posterior, 0.025), 2), "-",
    round(quantile(pnr_posterior, 0.975), 2), "\n")
cat("AUC :", round(auc_pn, 4), "\n")
cat("O:E :", round(obs_rate / pred_rate, 3), "\n")
stopifnot(exists("postneo_final"), exists("section9b_summary"))
cat("Post-neonatal OK:", nrow(postneo_final), "rows\n")
cat("  PNMR:", section9b_summary$pnmr_posterior_mean, "per 1,000\n")
 

#====================================================
      # Neonatal censoring-adjustment pipeline
#====================================================

# surv_df (merged child-level file with longnum, latnum, gc_birth_year, age_days, neonatal, and the 24 
# covariates) and frozen_survival
# Reads the covariate list from frozen_survival, drops o3, verifies surv_df contains every required 
# column, builds the neonatal outcome and follow-up variables, assigns the 14 two-day bins and the 
# temporal year index, and produces the harmonisation log and variable lineage as in-memory objects.
# STARTUP, NEONATAL COVARIATES, HARMONISATION (in memory)

inla.setOption(fmesher.evolution.warn = FALSE)
inla.setOption(num.threads = "1:1")
inla.setOption(keep = FALSE)
set.seed(20260101)
global_seed <- 20260101

#  Covariates: 25 frozen, minus structurally irrelevant for neonatal 
# Drop by mechanism only (no correlation, no VIF re-pruning):
#   dpt1  : DPT1 vaccine is given at 6 weeks — no protection in 0-27 days
#   ebf   : exclusive breastfeeding is defined over 0-6 months — post-neonatal
#   san   : sanitation affects later childhood enteropathy — not neonatal
#   educ  : maternal education acts over months/years — slow distal pathway
#   o3    : distal atmosphere, weak neonatal mechanism
# Optional stricter drop (uncomment the second line):
#   ntl, slope, dust : weaker neonatal mechanisms
model_covs_all <- frozen_survival$covariates_final          # 25
not_neonatal <- c("dpt1", "ebf", "san", "educ", "o3")
# not_neonatal <- c("dpt1", "ebf", "san", "educ", "o3",
#                   "ntl", "slope", "dust")                   # optional
model_covs <- setdiff(model_covs_all, not_neonatal)
cat("Frozen covariates     :", length(model_covs_all), "\n")
cat("Dropped by mechanism  :", length(not_neonatal),
    "—", paste(not_neonatal, collapse = ", "), "\n")
cat("Neonatal covariates   :", length(model_covs), "\n")
cat(paste(model_covs, collapse = ", "), "\n\n")
covariates_cat  <- intersect(c("v025", "b4", "b0"), model_covs)
covariates_cont <- setdiff(model_covs, covariates_cat)
covariates      <- c(covariates_cont, covariates_cat)
#  Preconditions  
if (!exists("surv_df", inherits = FALSE))
  stop("surv_df not in memory.")
if (!all(model_covs %in% names(surv_df)))
  stop("Missing covariates in surv_df: ",
       paste(setdiff(model_covs, names(surv_df)), collapse = ", "))
required <- c("longnum", "latnum", "gc_birth_year",
              "age_days", "neonatal")
if (!all(required %in% names(surv_df)))
  stop("Missing survival columns: ",
       paste(setdiff(required, names(surv_df)), collapse = ", "))
#   Copy to data.table  
Pre_cens <- as.data.table(surv_df)
Pre_cens[, row_id_orig := .I]
raw_n <- nrow(Pre_cens)
#  Year index  
Pre_cens[, year_idx := as.integer(factor(gc_birth_year))]
year_levels <- sort(unique(Pre_cens$gc_birth_year))
n_years     <- length(year_levels)
#  Neonatal outcome and follow-up 
Pre_cens[, observed_neonatal  := as.integer(neonatal)]
Pre_cens[, observed_age_days  := as.numeric(age_days)]
Pre_cens[, neonatal_event     := as.integer(observed_neonatal == 1)]
Pre_cens[, followup_days      := pmin(observed_age_days, 28)]
Pre_cens[, event_day          := fifelse(neonatal_event == 1,
                                         observed_age_days, NA_real_)]
Pre_cens[, neonatal_complete  := as.integer(observed_age_days >= 28)]
Pre_cens[, right_censored_neonatal :=
           as.integer(observed_age_days < 28 & neonatal_event == 0)]
#  2-day bins (14 bins: 0-1, 2-3, ..., 26-27) 
Pre_cens[, day_bin     := pmin(as.integer(floor(followup_days / 2L)), 13L)]
Pre_cens[, day_bin_idx := day_bin + 1L]
#  Censor status 
Pre_cens[, censor_status := fifelse(
  neonatal_event == 1 & observed_age_days <= 27, "death_day0_27",
  fifelse(neonatal_event == 1 & observed_age_days > 27, "invalid_death_after_27",
          fifelse(neonatal_event == 0 & observed_age_days >= 28, "survived_day28",
                  fifelse(neonatal_event == 0 & observed_age_days < 28,  "censored_day0_27",
                          "invalid"))))]
#   Harmonisation log (in memory) 
harmonisation_log <- data.table(
  step = c("raw_rows","deaths_observed","survivors_observed",
           "right_censored_day0_27","n_temporal_levels",
           "year_min","year_max","n_covariates","dropped_by_mechanism"),
  value = c(raw_n,
            sum(Pre_cens$neonatal_event == 1),
            sum(Pre_cens$neonatal_event == 0),
            sum(Pre_cens$right_censored_neonatal == 1),
            n_years, min(year_levels), max(year_levels),
            length(model_covs),
            paste(not_neonatal, collapse = ", ")))
#  Variable lineage (in memory) 
lineage <- data.table(
  variable = c("row_id_orig","neonatal","age_days","gc_birth_year",
               "neonatal_event","followup_days","neonatal_complete",
               "right_censored_neonatal","censor_status",
               "day_bin","year_idx", covariates),
  role = c("id","raw","raw","temporal",
           "outcome","time","flag","flag","status",
           "time_bin","temporal_index",
           rep("predictor", length(covariates))))

cat("Rows:", raw_n, "| years:", n_years,
    "| bins used:", uniqueN(Pre_cens$day_bin_idx), "\n")
cat("Neonatal covariates used:", length(model_covs), "\n")

# Data-integrity check and missing-data gate
# Verifies that no age is negative, no death occurs after day 27, and the bin and year indices are 
# in range. Then restricts to complete cases on the covariates, characterises included vs excluded 
# children, converts the categorical covariates to factors with explicit reference levels.

#   DATA INTEGRITY + MISSING DATA GATE (in memory only)
#  Integrity checks  
integrity <- list(
  no_negative_age   = sum(Pre_cens$observed_age_days < 0, na.rm = TRUE) == 0,
  no_death_after_27 = sum(Pre_cens$observed_age_days > 27 &
                            Pre_cens$neonatal_event == 1, na.rm = TRUE) == 0,
  unique_row_ids    = nrow(Pre_cens) == uniqueN(Pre_cens$row_id_orig),
  event_binary      = all(Pre_cens$neonatal_event %in% c(0L, 1L)),
  status_valid      = !any(Pre_cens$censor_status == "invalid"),
  age_capped_28     = all(Pre_cens$followup_days <= 28, na.rm = TRUE),
  bins_in_range     = all(Pre_cens$day_bin_idx >= 1L) &&
    all(Pre_cens$day_bin_idx <= 14L),
  year_idx_valid    = all(Pre_cens$year_idx >= 1L) &&
    all(Pre_cens$year_idx <= n_years) &&
    !anyNA(Pre_cens$year_idx))
integrity_dt <- data.table(test = names(integrity),
                           pass = unlist(integrity))
print(integrity_dt)
if (any(!unlist(integrity)))
  stop("Data-integrity failure: ",
       paste(names(integrity)[!unlist(integrity)], collapse = ", "))
#   Missingness before gate 
miss_before_gate <- rbindlist(lapply(covariates, function(v) {
  x <- Pre_cens[[v]]
  data.table(variable    = v,
             n_missing   = sum(is.na(x)),
             pct_missing = round(100 * sum(is.na(x)) / length(x), 3))
}))
miss_before_gate <- rbind(
  data.table(variable    = "__any_covariate__",
             n_missing   = sum(!complete.cases(Pre_cens[, ..covariates])),
             pct_missing = round(100 * mean(!complete.cases(Pre_cens[, ..covariates])), 3)),
  miss_before_gate)
print(miss_before_gate)
#   Complete-case gate 
n_before <- nrow(Pre_cens)
keep     <- complete.cases(Pre_cens[, ..covariates])
Pre_cens <- Pre_cens[keep]
Pre_cens[, analysis_row_id := .I]
n_after  <- nrow(Pre_cens)

missing_data_record <- data.table(
  n_before, n_after, n_excluded = n_before - n_after,
  pct_excluded = round(100 * (n_before - n_after) / n_before, 3))
print(missing_data_record)
# Factor handling 
for (v in covariates_cat)  Pre_cens[[v]] <- factor(Pre_cens[[v]])
for (v in covariates_cont) Pre_cens[[v]] <- as.numeric(as.character(Pre_cens[[v]]))

ref_levels <- data.table(
  variable  = covariates_cat,
  reference = sapply(covariates_cat, function(v) levels(Pre_cens[[v]])[1]),
  n_levels  = sapply(covariates_cat, function(v) nlevels(Pre_cens[[v]])))
print(ref_levels)
cat("Chunk 2 complete. n_after =", n_after, "\n")

# SPDE mesh, person-bin expansion, INLA fit

# Builds the SPDE mesh over the child coordinates, expands each child to person-bin rows (one row 
# per 2-day bin from birth to their censor bin), attaches the 24 covariates and the year index, 
# builds the INLA stack, and fits the binomial cloglog model with f(bin_idx, rw1) + f(year_idx, 
# rw2) + covariates + f(spatial_id, Matern SPDE). Prints DIC and WAIC.
#  SPDE MESH + PERSON-BIN EXPANSION + INLA FIT (in memory)
data.table::setDTthreads(1)
inla.setOption(num.threads = "1:1")
inla.setOption(keep = FALSE)
#  Mesh 
coords <- as.matrix(Pre_cens[, .(longnum, latnum)])
mesh_neo <- inla.mesh.2d(
  loc = coords, max.edge = c(2.5, 10), cutoff = 0.6, offset = c(1, 4))
spde_neo <- inla.spde2.pcmatern(mesh_neo,
                                prior.range = c(2, 0.5), prior.sigma = c(1, 0.5))
cat("Mesh vertices:", mesh_neo$n, "\n")
if (mesh_neo$n > 400) stop("Mesh too fine: ", mesh_neo$n, " vertices")
#  Person-bin expansion 
expand_person_bin <- function(dt) {
  d  <- dt[, .(row_id_orig, t = day_bin, e = neonatal_event)]
  d[, n := t + 1L]
  dx <- d[rep(seq_len(.N), n)]
  dx[, bin   := seq_len(.N) - 1L, by = row_id_orig]
  dx[, event := as.integer(e == 1 & bin == t)]
  dx[]
}
person_bin <- expand_person_bin(Pre_cens)
rm(expand_person_bin); invisible(gc())
attach_cols <- c("row_id_orig","longnum","latnum","year_idx", covariates)
person_bin <- merge(person_bin,
                    Pre_cens[, attach_cols, with = FALSE],
                    by = "row_id_orig", all.x = TRUE, sort = FALSE)
person_bin[, bin_idx := bin + 1L]
stopifnot(person_bin[event == 1L, .N] == sum(Pre_cens$neonatal_event))
stopifnot(person_bin[, .N, by = row_id_orig][N > 14L, .N] == 0L)
stopifnot(!anyNA(person_bin[, covariates, with = FALSE]))
stopifnot(!anyNA(person_bin$year_idx))
cat("Person-bin rows:", format(nrow(person_bin), big.mark = ","), "\n")
#  SPDE projection + stack 
A_pb <- inla.spde.make.A(mesh_neo,
                         loc = as.matrix(person_bin[, c("longnum","latnum")]))
eff_df <- data.frame(intercept = 1,
                     bin_idx   = person_bin$bin_idx,
                     year_idx  = person_bin$year_idx,
                     person_bin[, covariates, with = FALSE],
                     check.names = FALSE)
stack_neo <- inla.stack(
  data    = list(event = person_bin$event),
  A       = list(A_pb, 1),
  effects = list(spatial_id = 1:mesh_neo$n, eff_df),
  tag     = "est")
#   Formula 
formula_neo <- as.formula(paste(
  "event ~ -1 + intercept",
  "+ f(bin_idx,  model='rw1')",
  "+ f(year_idx, model='rw2')",
  "+", paste(covariates, collapse = " + "),
  "+ f(spatial_id, model = spde_neo)"))
print(formula_neo)
#  Fit 
cat("Starting INLA fit at", format(Sys.time()), "\n")
fit_neo <- inla(
  formula_neo, family = "binomial", Ntrials = 1,
  data = inla.stack.data(stack_neo),
  control.predictor = list(A = inla.stack.A(stack_neo), compute = FALSE),
  control.compute   = list(dic = TRUE, waic = TRUE, cpo = TRUE, config = TRUE),
  control.family    = list(link = "cloglog"),
  control.inla      = list(strategy = "laplace", int.strategy = "eb"),
  safe = TRUE, verbose = TRUE, num.threads = "1:1")
cat("Finished at", format(Sys.time()), "\n")
cat("DIC :", fit_neo$dic$dic, "\n")
cat("WAIC:", fit_neo$waic$waic, "\n")
fixed_tab <- as.data.table(fit_neo$summary.fixed)
fixed_tab[, variable := rownames(fit_neo$summary.fixed)]
print(fixed_tab)
rm(stack_neo, A_pb, eff_df); invisible(gc())

# Posterior sampling, conditional residual risk, calibration

# Draws 400 joint posterior samples in chunks, computes S(28) and the conditional residual 
# 1 − S(28)/S(t) for every child, builds the survival matrix and residual-risk matrix, and 
# computes calibration, AUC, and the O:E ratio. The conditional residual risk is the core 
# methodological innovation: a child censored at day t has probability 1 − S(28)/S(t) of 
# dying before day 28 given they survived to day t.

#   POSTERIOR SAMPLING + CONDITIONAL RESIDUAL RISK (in memory)
set.seed(global_seed)
n_samples  <- 400
chunk_size <- 20
#  Latent index discovery 
ps_probe  <- inla.posterior.sample(1, fit_neo, intern = FALSE)
lat_names <- rownames(ps_probe[[1]]$latent)
rm(ps_probe); invisible(gc())

idx_intercept <- grep("^intercept(:1)?$", lat_names)
if (length(idx_intercept) != 1)
  stop("Intercept: expected 1, found ", length(idx_intercept))
idx_bin     <- grep("^bin_idx:",    lat_names)
idx_year    <- grep("^year_idx:",   lat_names)
idx_spatial <- grep("^spatial_id:", lat_names)
if (length(idx_bin)     == 0) stop("bin_idx block not found")
if (length(idx_year)    == 0) stop("year_idx block not found")
if (length(idx_spatial) == 0) stop("spatial_id block not found")

fixed_names <- setdiff(rownames(fit_neo$summary.fixed), "intercept")
idx_cov <- unlist(lapply(fixed_names, function(nm) {
  w <- which(lat_names == paste0(nm, ":1"))
  if (!length(w)) w <- which(lat_names == nm)
  if (!length(w)) stop("Coefficient not in latent: ", nm)
  w
}))
cov_names <- sub(":1$", "", lat_names[idx_cov])

keep_idx   <- c(idx_intercept, idx_bin, idx_year, idx_spatial, idx_cov)
keep_names <- c("intercept",
                lat_names[idx_bin],
                lat_names[idx_year],
                lat_names[idx_spatial],
                cov_names)
#   Chunked posterior sampling 
lat_kept <- vector("list", n_samples)
counter  <- 0L
for (i in seq(1, n_samples, chunk_size)) {
  k        <- min(chunk_size, n_samples - counter)
  ps_chunk <- inla.posterior.sample(k, fit_neo, intern = FALSE)
  for (j in seq_len(k)) {
    counter <- counter + 1L
    v        <- ps_chunk[[j]]$latent[keep_idx, 1]
    names(v) <- keep_names
    lat_kept[[counter]] <- v
  }
  rm(ps_chunk); invisible(gc())
  cat("  sampled", counter, "/", n_samples, "\n")
}
#  Design matrix + spatial projection 
X_pred <- model.matrix(
  as.formula(paste("~ -1 +", paste(covariates, collapse = " + "))),
  data = Pre_cens)
if (any(!cov_names %in% colnames(X_pred)))
  stop("Missing coefficients in X: ",
       paste(setdiff(cov_names, colnames(X_pred)), collapse = ", "))
X_num <- as.matrix(X_pred[, cov_names, drop = FALSE])

A_sp <- inla.spde.make.A(mesh_neo,
loc = as.matrix(Pre_cens[, c("longnum","latnum")]))
year_idx_child <- Pre_cens$year_idx
bin_idx_child  <- Pre_cens$day_bin_idx
#  Survival and residual-risk matrices  
n_children        <- nrow(Pre_cens)
surv_mat          <- matrix(NA_real_, n_children, n_samples)
residual_risk_mat <- matrix(NA_real_, n_children, n_samples)

cat("Building survival and residual-risk matrices...\n")
for (s in seq_len(n_samples)) {
  lat_s     <- lat_kept[[s]]
  b_int     <- lat_s["intercept"]
  b_bin     <- lat_s[grep("^bin_idx:",    names(lat_s))]
  b_year    <- lat_s[grep("^year_idx:",   names(lat_s))]
  b_spatial <- lat_s[grep("^spatial_id:", names(lat_s))]
  b_cov     <- lat_s[cov_names]
  
  eta_base <- b_int +
    b_year[year_idx_child] +
    as.numeric(X_num %*% b_cov) +
    as.numeric(A_sp  %*% b_spatial)
  h_bin       <- exp(as.numeric(b_bin))
  cum_haz_bin <- cumsum(h_bin)
  S28 <- exp(-exp(eta_base) * cum_haz_bin[14])
  surv_mat[, s] <- S28
  cum_haz_at_child <- cum_haz_bin[bin_idx_child]
  S_at_child       <- exp(-exp(eta_base) * cum_haz_at_child)
  residual_risk_mat[, s] <- 1 - S28 / S_at_child
  if (s %% 50 == 0) cat("  draw", s, "/", n_samples, "\n")
}
#   Predictions per child 
pred_neo <- data.table(
  row_id_orig                        = Pre_cens$row_id_orig,
  predicted_survival_28              = rowMeans(surv_mat),
  predicted_neonatal_risk_28         = 1 - rowMeans(surv_mat),
  predicted_neonatal_risk_28_median  = 1 - apply(surv_mat, 1, median),
  predicted_neonatal_risk_28_q025    = 1 - apply(surv_mat, 1, quantile, 0.975),
  predicted_neonatal_risk_28_q975    = 1 - apply(surv_mat, 1, quantile, 0.025),
  predicted_residual_risk            = rowMeans(residual_risk_mat),
  predicted_residual_risk_q025       = apply(residual_risk_mat, 1, quantile, 0.025),
  predicted_residual_risk_q975       = apply(residual_risk_mat, 1, quantile, 0.975))
#  Calibration + AUC 
obs_rate  <- mean(Pre_cens$neonatal_event)
pred_rate <- mean(pred_neo$predicted_neonatal_risk_28)
cal_tab <- data.table(pred = pred_neo$predicted_neonatal_risk_28,
                      obs  = Pre_cens$neonatal_event)
cal_tab[, decile := cut(pred, breaks = quantile(pred, seq(0,1,0.1)),
                        include.lowest = TRUE, labels = FALSE)]
cal_by_decile <- cal_tab[, .(n = .N,
                             pred_mean = mean(pred),
                             obs_mean  = mean(obs)), by = decile]
print(cal_by_decile)
auc_neo <- {
  r  <- rank(pred_neo$predicted_neonatal_risk_28)
  n1 <- sum(Pre_cens$neonatal_event == 1)
  n0 <- sum(Pre_cens$neonatal_event == 0)
  (sum(r[Pre_cens$neonatal_event == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
cal_summary <- data.table(
  observed_rate    = obs_rate,
  predicted_rate   = pred_rate,
  O_E_ratio        = obs_rate / pred_rate,
  AUC              = auc_neo,
  mean_predicted   = mean(pred_neo$predicted_neonatal_risk_28),
  median_predicted = median(pred_neo$predicted_neonatal_risk_28))
print(cal_summary)
#  Diagnostic: residual risk much smaller than unconditional 
censor_diag <- data.table(
  group = c("Survivors (bin 13)",
            "Censored (bins 0-12)",
            "Observed deaths"),
  n = c(sum(Pre_cens$day_bin == 13L),
        sum(Pre_cens$day_bin < 13L & Pre_cens$neonatal_event == 0L),
        sum(Pre_cens$neonatal_event == 1L)),
  mean_unconditional_risk = c(
    mean(pred_neo$predicted_neonatal_risk_28[Pre_cens$day_bin == 13L]),
    mean(pred_neo$predicted_neonatal_risk_28[Pre_cens$day_bin < 13L &
                                               Pre_cens$neonatal_event == 0L]),
    NA_real_),
  mean_residual_risk = c(
    mean(pred_neo$predicted_residual_risk[Pre_cens$day_bin == 13L]),
    mean(pred_neo$predicted_residual_risk[Pre_cens$day_bin < 13L &
                                            Pre_cens$neonatal_event == 0L]),
    NA_real_))
print(censor_diag)
rm(lat_kept); invisible(gc())
cat("\nAUC:", round(auc_neo, 4),
    "| O:E:", round(obs_rate / pred_rate, 3), "\n")

#  Final censoring-adjusted dataset and national estimates
#  Assembles the per-child posterior probability of dying before day 28 (1 for observed 
#  deaths, 0 for observed survivors, conditional residual risk for censored children), 
#  computes the national NMR posterior distribution, and prints the before/after censoring table. 
#  Nothing is written to disk.
# FINAL CENSORING-ADJUSTED DATASET + NATIONAL ESTIMATES
child <- merge(
  Pre_cens[, .(row_id_orig, analysis_row_id,
               longnum, latnum,
               neonatal, neonatal_event,
               observed_age_days, followup_days, event_day,
               neonatal_complete, right_censored_neonatal, censor_status,
               day_bin, year_idx,
               b4, b0, bord, b11, mother_age_birth,
               water, san, dpt1, hiv, ebf, educ, anem,
               malaria, stunt, wast, diarrh,
               spi3, ndvi, pm25, dust, ntl, slope, elevation,
               v025, time)],
  pred_neo, by = "row_id_orig", all.x = TRUE, sort = FALSE)
setorder(child, row_id_orig)
n_total <- nrow(child)
child[, neonatal_original := as.integer(neonatal)]
#   Posterior probability of dying before day 28 
child[, neonatal_prob_censored_adjusted := fcase(
  censor_status == "death_day0_27",    1,
  censor_status == "survived_day28",   0,
  censor_status == "censored_day0_27", predicted_residual_risk,
  default = NA_real_)]
#  Posterior distribution of national NMR  
posterior_indicator <- matrix(0, nrow = n_total, ncol = n_samples)
posterior_indicator[child$censor_status == "death_day0_27", ]  <- 1
posterior_indicator[child$censor_status == "survived_day28", ] <- 0
cens_idx <- which(child$censor_status == "censored_day0_27")
posterior_indicator[cens_idx, ] <- residual_risk_mat[cens_idx, ]
nmr_posterior <- 1000 * colMeans(posterior_indicator)
#   Expected counts  
n_before_die             <- sum(child$neonatal_original)
expected_deaths_censored <- sum(rowMeans(residual_risk_mat[cens_idx, , drop = FALSE]))
n_after_die              <- n_before_die + expected_deaths_censored
section9b_summary <- list(
  n_total                  = as.numeric(n_total),
  n_deaths_original        = as.numeric(n_before_die),
  expected_deaths_censored = as.numeric(expected_deaths_censored),
  n_deaths_adjusted        = as.numeric(n_after_die),
  n_survivors_original     = as.numeric(n_total - n_before_die),
  n_censored               = as.integer(length(cens_idx)),
  nmr_before_per_1000      = as.numeric(1000 * n_before_die / n_total),
  nmr_after_per_1000       = as.numeric(1000 * n_after_die / n_total),
  nmr_change_per_1000      = as.numeric(1000 * expected_deaths_censored / n_total),
  nmr_posterior_mean       = as.numeric(mean(nmr_posterior)),
  nmr_posterior_median     = as.numeric(median(nmr_posterior)),
  nmr_posterior_q025       = as.numeric(quantile(nmr_posterior, 0.025)),
  nmr_posterior_q975       = as.numeric(quantile(nmr_posterior, 0.975)))
print(section9b_summary)
#   Summary tables (in memory)  
nmr_estimate <- data.table(
  metric = c("posterior_mean_per_1000","posterior_median_per_1000",
             "q025_per_1000","q975_per_1000"),
  value  = c(mean(nmr_posterior), median(nmr_posterior),
             quantile(nmr_posterior, 0.025),
             quantile(nmr_posterior, 0.975)))
print(nmr_estimate)
before_after_table <- data.table(
  category = c("Total children",
               "Observed deaths (neonatal = 1)",
               "Expected additional deaths among censored",
               "Adjusted total deaths",
               "Right-censored before day 28",
               "Crude NMR per 1,000",
               "Adjusted NMR per 1,000 (posterior mean)",
               "Adjusted NMR 95% CrI lower",
               "Adjusted NMR 95% CrI upper"),
  value = c(n_total, n_before_die,
            round(expected_deaths_censored, 2),
            round(n_after_die, 2),
            length(cens_idx),
            round(1000 * n_before_die / n_total, 2),
            round(mean(nmr_posterior), 2),
            round(quantile(nmr_posterior, 0.025), 2),
            round(quantile(nmr_posterior, 0.975), 2)))
print(before_after_table)

censor_breakdown <- data.table(
  group = c("Died day 0-27 (observed)",
            "Survived to day 28 (observed)",
            "Right-censored before day 28",
            "  of which: expected deaths (posterior mean)",
            "TOTAL"),
  n = c(sum(child$censor_status == "death_day0_27"),
        sum(child$censor_status == "survived_day28"),
        length(cens_idx),
        round(expected_deaths_censored, 2),
        n_total))
censor_breakdown[, percent := round(100 * n / n_total, 3)]
print(censor_breakdown)
#   National posterior summary  
national_draws <- colMeans(1 - surv_mat)
national_summary <- data.table(
  metric = c("posterior_mean","posterior_median","q025","q975",
             "rate_per_1000_mean","rate_per_1000_q025","rate_per_1000_q975"),
  value  = c(mean(national_draws), median(national_draws),
             quantile(national_draws, 0.025),
             quantile(national_draws, 0.975),
             1000 * mean(national_draws),
             1000 * quantile(national_draws, 0.025),
             1000 * quantile(national_draws, 0.975)))
print(national_summary)
#   Final child-level dataset (in memory)  
neonatal_final <- child[, c(
  "row_id_orig", "analysis_row_id",
  "longnum", "latnum",
  "neonatal_original",
  "neonatal_prob_censored_adjusted",
  "predicted_neonatal_risk_28",
  "predicted_residual_risk",
  "predicted_residual_risk_q025",
  "predicted_residual_risk_q975",
  "predicted_survival_28",
  "censor_status",
  "day_bin", "year_idx",
  "observed_age_days", "followup_days", "event_day",
  "neonatal_complete", "right_censored_neonatal",
  covariates), with = FALSE]
cat("\n=== NEONATAL MODULE COMPLETE ===\n")
cat("Children analysed        :", n_total, "\n")
cat("Observed deaths          :", n_before_die, "\n")
cat("Expected censored deaths :", round(expected_deaths_censored, 2), "\n")
cat("Adjusted deaths          :", round(n_after_die, 2), "\n")
cat("Crude NMR per 1,000      :", round(1000 * n_before_die / n_total, 2), "\n")
cat("Adjusted NMR per 1,000   :", round(mean(nmr_posterior), 2), "\n")
cat("95% CrI :", round(quantile(nmr_posterior, 0.025), 2), "-", round(quantile(nmr_posterior, 0.975), 2), "\n")
cat("AUC  :", round(auc_neo, 4), "\n")
cat("O:E  :", round(obs_rate / pred_rate, 3), "\n")
stopifnot(exists("neonatal_final"), exists("section9b_summary"))
cat("Neonatal OK:", nrow(neonatal_final), "rows\n")
cat("  NMR:", section9b_summary$nmr_posterior_mean, "per 1,000\n")

# =============================================================================
#  FINAL CHILD-LEVEL OUTCOMES FOR 04 (in memory, nothing saved)
#  One row per child: neonatal and under-five for all children, post-neonatal
#  only for children who survived the first month (NA otherwise). Values 0/1.
# =============================================================================
Final_dhs <- merge(
  neonatal_final[, .(row_id_orig, longnum, latnum, year, neonatal = neonatal_original)],
  under5_final[,   .(row_id_orig, under5 = under5_original)], by = "row_id_orig")
Final_dhs <- merge(Final_dhs, postneo_final[, .(row_id_orig, post = postneo_original)],
                   by = "row_id_orig", all.x = TRUE)
stopifnot(!anyDuplicated(Final_dhs$row_id_orig),
          all(Final_dhs$neonatal %in% 0:1), all(Final_dhs$under5 %in% 0:1),
          all(Final_dhs$post %in% c(0, 1, NA)))
cat("Final_dhs:", nrow(Final_dhs), "children |",
    sum(!is.na(Final_dhs$post)), "in the post-neonatal risk set\n")

# =============================================================================
#  ADMIN-2 ZONES, ZONE-YEAR COVARIATE PANEL AND FROZEN COVARIATE LISTS (for 04)
#  Admin-2 zones are downloaded from GADM. Each child is assigned to its zone,
#  and every covariate in memory is averaged over each zone for 2000-2024.
#  Nothing is saved; 04 reads dhs_zone_year_panel, frozen_covariates and the
#  zone columns of surv_df from memory.
# =============================================================================
zones    <- terra::project(geodata::gadm(area, level = 2, path = tempdir()), terra::crs(template_5km))
zone_xy  <- terra::crds(terra::centroids(zones, inside = TRUE))
zone_tab <- data.table(zone_id = zones$GID_2, x = zone_xy[, 1], y = zone_xy[, 2])

#  Children -> zone (point in polygon; nearest zone for points just outside the border)
pts <- terra::project(terra::vect(as.data.frame(surv_df[, .(longnum, latnum)]),
                                  geom = c("longnum", "latnum"), crs = "EPSG:4326"), terra::crs(zones))
zid <- terra::extract(zones["GID_2"], pts)$GID_2
out <- is.na(zid)
if (any(out)) zid[out] <- zones$GID_2[terra::nearest(pts[out], zones)$to_id]
surv_df[, `:=`(zone_id = zid,
               zone_x  = zone_tab$x[match(zid, zone_tab$zone_id)],
               zone_y  = zone_tab$y[match(zid, zone_tab$zone_id)])]

#  Covariates in memory: 24 Zenodo layers, GBD layers, ITN use and IRS
gbd_obj <- c(educ = "education_standardized", san = "wash_standardized", water = "water_standardized",
             hiv = "hiv_standardized", diarrh = "diarrhea_standardized", anem = "Anaemia_standardized",
             stunt = "stunting_standardized", dpt1 = "dpt1_standardized", dpt3 = "dpt3_standardized",
             ebf = "ebf_standardized", wast = "severe_standardized")
cov_src <- c(as.list(all_standardized),
             lapply(gbd_obj, function(o) if (exists(o)) get(o)),
             list(itnuse = itn_irs_standardized$ITNuse, irs = itn_irs_standardized$IRS))
cov_src <- cov_src[!vapply(cov_src, is.null, logical(1))]

cov_layer_year <- function(x, yr) {        # one layer for one year (latest year if beyond the data)
  if (is.list(x)) x <- if (as.character(yr) %in% names(x)) x[[as.character(yr)]] else x[[length(x)]]
  if (terra::nlyr(x) > 1) {
    yrs <- suppressWarnings(as.integer(sub("^.*?((19|20)[0-9]{2}).*$", "\\1", names(x), perl = TRUE)))
    x <- x[[if (yr %in% yrs) which(yrs == yr)[1] else which.max(yrs)]]
  }
  if (!terra::compareGeom(x, template_5km, stopOnError = FALSE)) x <- terra::resample(x, template_5km)
  x
}

#  Zone means per year
dhs_zone_year_panel <- rbindlist(lapply(2000:2024, function(yr) {
  s <- terra::rast(lapply(cov_src, cov_layer_year, yr)); names(s) <- names(cov_src)
  data.table(zone_tab, year = yr, terra::extract(s, zones, fun = mean, na.rm = TRUE, ID = FALSE))
}))
cat("Zone-year panel:", nrow(dhs_zone_year_panel), "rows |", nrow(zone_tab), "zones | covariates:\n")
print(names(cov_src))

#  Frozen covariate lists: paste your three lists (names as printed above)
frozen_covariates <- list(covariate_lists = list(
  neonatal = c(),      # e.g. c("water", "san", "educ", "built", "dust", "pm25", ...)
  post     = c(),
  under5   = c()))
stopifnot(all(lengths(frozen_covariates$covariate_lists) > 0),
          all(unlist(frozen_covariates$covariate_lists) %in% names(dhs_zone_year_panel)))

# =============================================================================
#  ITN USE AND IRS COVERAGE (not part of the 24 covariates above)
#  The post-neonatal and under-five models in 04 use two malaria-intervention
#  covariates that the steps above do not load: insecticide-treated net use (ITNuse)
#  and indoor residual spraying coverage (IRS). Their 5-km layers for 2000-2030
#  (MAP observed years, then the forecast made in 01_covariates_5km.R) are on Zenodo
#  (record 24542787). This block downloads them and standardizes them as in 01:
#  raw or log1p, whichever is less skewed over the observed years, then one mean and
#  SD over all land cells and observed years. Result in memory: itn_irs_standardized
#  (04 reads it with the other *_standardized objects). Nothing is saved.
# =============================================================================
itn_irs_spec <- list(
  ITNuse = list(zip = "ITNuse_5km_v1.0.0.zip", base = 2000:2019),   # MAP observed years
  IRS    = list(zip = "IRS_5km_v1.0.0.zip",    base = 2000:2017))
years_itn_irs <- 2000:2030
itn_irs_standardized <- list()
skew <- function(v) { v <- v[is.finite(v)]; mean((v - mean(v))^3) / sd(v)^3 }

for (nm in names(itn_irs_spec)) {
  sp <- itn_irs_spec[[nm]]
  zf <- file.path(tempdir(), sp$zip)
  if (!file.exists(zf))
    curl::curl_download(sprintf("https://zenodo.org/records/24542787/files/%s?download=1", sp$zip), zf)
  
  tif <- grep("\\.tif$", unzip(zf, list = TRUE)$Name, value = TRUE)
  tif <- tif[!grepl("lower|upper|_sd|mask", tif, ignore.case = TRUE)]          # mean layers only
  yr  <- suppressWarnings(as.integer(sub("^.*?((19|20)[0-9]{2}).*$", "\\1", basename(tif), perl = TRUE)))
  tif <- tif[match(years_itn_irs, yr)]
  if (anyNA(tif[years_itn_irs <= 2024]))
    stop(nm, ": years missing in ", sp$zip, ": ",
         paste(years_itn_irs[is.na(tif) & years_itn_irs <= 2024], collapse = ", "))
  keep <- !is.na(tif)
  unzip(zf, files = tif[keep], exdir = tempdir())
  
  r <- terra::rast(file.path(tempdir(), tif[keep]))
  if (!terra::compareGeom(r, template_5km, stopOnError = FALSE))
    r <- terra::project(r, template_5km, method = "bilinear")
  r   <- terra::mask(r, template_5km)
  yrs <- years_itn_irs[keep]
  
  vb      <- terra::values(r[[which(yrs %in% sp$base)]], mat = FALSE)        # observed years
  use_log <- abs(skew(log1p(vb))) < abs(skew(vb))
  vt      <- if (use_log) log1p(vb) else vb
  z       <- ((if (use_log) log1p(r) else r) - mean(vt, na.rm = TRUE)) / sd(vt, na.rm = TRUE)
  names(z) <- sprintf("ETH_%s_%d%s_standardized", nm, yrs, if (use_log) "_log1p" else "")
  
  itn_irs_standardized[[nm]] <- terra::toMemory(z)
  cat(sprintf("%s: %d years | %s | baseline %d-%d\n", nm, terra::nlyr(z),
              if (use_log) "log1p" else "raw", min(sp$base), max(sp$base)))
  unlink(zf)
}






