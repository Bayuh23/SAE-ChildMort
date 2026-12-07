
# =============================================================================
#  04_mortality_5km.R - Ethiopia 5-km neonatal (NM), post-neonatal (PNM) and
#  under-five (U5M) mortality: estimates 2000-2024, forecasts 2025-2030
# =============================================================================
#
# Before you start: where the inputs come from
#
# This is the fourth script of this software. It continues from:
#   01_covariates_5km.R                      - 5-km covariates 2000-2030
#   02_births_5km.R                          - 5-km births and population layers
#   03_dhs_preparation_linkage_censoring.R   - DHS preparation, cross-survey linkage,
#                                              censoring adjustment, and the neonatal,
#                                              post-neonatal and under-five outcomes
# 
# 03_dhs_preparation_linkage_censoring.R runs in memory:
#   - DHS and GBD data stay in memory only. Their owners do not allow them to be shared,
#     so they are never written to Zenodo. Each user downloads them (see the notes at
#     the top of 03).
#   - All other covariates come from Zenodo (record 24542787, https://zenodo.org/records/24542787),
#     the published outputs of 01_covariates_5km.R. 01 is not re-run, because running
#     01 and 03 in one R session needs more memory than most computers have.
#
# Independent variables (covariates) in this file
#   - Non-GBD covariates (climate, air quality, night lights, built-up, slope, travel time,
#     malaria, ...): downloaded from Zenodo and transformed/standardized in 03; taken from
#     memory (all_standardized).
#   - GBD covariates (education, WASH, water, HIV, stunting, diarrhoea, DPT3, EBF, wasting):
#     prepared in 03 from the user's own GBD rasters; taken from memory (*_standardized).
#   - Continuous run: run 01_covariates_5km.R in the SAME R session and use its
#     standardized layers from memory (all_standardized). This needs much more RAM.
#
# Dependent variables (DHS outcomes)
#   - The child-level outcomes from 03, taken from memory: Final_dhs (one row per child:
#     row_id_orig, longnum, latnum, year, neonatal, post, under5), plus frozen_covariates
#     and dhs_zone_year_panel. Nothing with DHS data is written to disk.
#
# No path from one computer is used. Run 03 first in the SAME R session, then this file.
# All outputs go to the folder "mortality_outputs" inside the project (working) folder.
#
# Boundaries are downloaded automatically.
#
# Order of the parts in this file
#   Part 1  Zone-level INLA models (BYM2 + AR1),  and sensitivity analyses
#   Part 2  Model comparison (9 models) used to choose the forecast model
#   Part 3  Final prediction 2000-2030: NM (14 covariates), PNM (23), U5M (23)
#           stage 1 (binomial INLA on DHS pixel-years) -> stage 2 (forecast)
#           -> validation -> release
# =============================================================================

# Inputs from 03 (in memory) and the output folder (inside the project, no fixed path)
out_root <- file.path(getwd(), "mortality_outputs")
area     <- "ETH"
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
need <- c("Final_dhs", "frozen_covariates", "dhs_zone_year_panel", "template_5km", "all_standardized")
miss <- need[!vapply(need, exists, logical(1))]
if (length(miss)) stop("Not in memory: ", paste(miss, collapse = ", "),
                       " - run 03_dhs_preparation_linkage_censoring.R first in this R session.")
terra::writeRaster(template_5km, file.path(out_root, "template_5km.tif"), overwrite = TRUE)
# Covariates in memory (Zenodo + GBD, standardized in 03) -> one GeoTIFF per layer in a
# temporary folder (deleted when R closes), so the prediction chunks find them by name.
covariate_dir <- file.path(tempdir(), "covariates")
dir.create(covariate_dir, showWarnings = FALSE)
write_layers <- function(x) {
  if (inherits(x, "SpatRaster")) {
    for (i in seq_len(terra::nlyr(x)))
      terra::writeRaster(x[[i]], file.path(covariate_dir, paste0(names(x)[i], ".tif")), overwrite = TRUE)
  } else if (is.list(x) && !is.data.frame(x)) for (el in x) write_layers(el)
}
for (nm in ls(pattern = "_standardized$", envir = globalenv())) write_layers(get(nm))
cat("Covariate layers in memory written:", length(list.files(covariate_dir)), "\n")
suppressPackageStartupMessages({
  library(tidyverse)
  library(INLA)
  library(sf)
  library(spdep)
  library(terra)
  library(tidyr)
  library(dplyr)
  library(lightgbm)
  library(ranger)
  library(glmnet)
  library(mgcv)
  library(quadprog)
  library(Matrix)
  library(spdep)
})
#   Paths and settings
out_dir    <- file.path(getwd(), "mortality_outputs", "final_mortal")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(20260923)
cat("\n============================================================\n")
cat("CHUNK 1 — PREPARE INLA INPUTS\n")
cat("============================================================\n")

#   Load DHS and create the two child-level datasets
DHS <- Final_dhs %>% as_tibble()   # from 03 (03_dhs_preparation_linkage_censoring), in memory
required_dhs <- c("row_id_orig", "longnum", "latnum", "year",
                  "neonatal", "post", "under5")
missing_dhs <- setdiff(required_dhs, names(DHS))
if (length(missing_dhs) > 0) {
  stop("Missing DHS variables: ", paste(missing_dhs, collapse = ", "))
}
if (any(is.na(DHS$row_id_orig))) stop("Missing row_id_orig values.")
if (anyDuplicated(DHS$row_id_orig) > 0) stop("Duplicate row_id_orig values.")
for (v in c("neonatal", "post", "under5")) {
  x <- DHS[[v]]
  if (any(!is.na(x) & !x %in% c(0, 1))) {
    stop(v, " must contain only 0, 1 or NA.")
  }
}
if (any(is.na(DHS$neonatal))) stop("Neonatal outcome contains missing values.")
if (any(is.na(DHS$under5)))   stop("Under-five outcome contains missing values.")
DHS_data <- DHS %>%
  select(row_id_orig, longnum, latnum, year, neonatal, under5)
PostN <- DHS %>%
  select(row_id_orig, longnum, latnum, year, post) %>%
  filter(!is.na(post))
cat("\n--- DHS DATASET SUMMARY ---\n")
cat("Total DHS records:", nrow(DHS), "\n")
cat("DHS_data records:", nrow(DHS_data), "\n")
cat("PostN records:",   nrow(PostN),   "\n")
cat("Neonatal deaths:",     sum(DHS_data$neonatal == 1), "\n")
cat("Post-neonatal deaths:", sum(PostN$post == 1), "\n")
cat("Under-five deaths:",   sum(DHS_data$under5 == 1), "\n")

#  Load frozen covariates
frozen <- frozen_covariates                            # from 03, in memory
neonatal_covs <- frozen$covariate_lists$neonatal
post_covs     <- frozen$covariate_lists$post
under5_covs   <- frozen$covariate_lists$under5

#  Load zone-year covariate panel
cov_panel <- dhs_zone_year_panel %>%                   # from 03, in memory
  as_tibble() %>%
  filter(!is.na(zone_id), !is.na(year)) %>%
  mutate(zone_id = as.character(zone_id), year = as.integer(year))
if ("time" %in% names(cov_panel) && !"year_trend" %in% names(cov_panel)) {
  cov_panel <- cov_panel %>% rename(year_trend = time)
}
if (!"year_trend" %in% names(cov_panel)) {
  cov_panel <- cov_panel %>% mutate(year_trend = year - 2000)
}
cov_duplicates <- cov_panel %>% count(zone_id, year) %>% filter(n > 1)
if (nrow(cov_duplicates) > 0) {
  print(cov_duplicates)
  stop("Duplicate zone-year records in covariate panel.")
}

#  Zone reference points
required_xy <- c("zone_id", "x", "y")
missing_xy  <- setdiff(required_xy, names(cov_panel))
if (length(missing_xy) > 0) {
  stop("Missing zone coordinate variables: ", paste(missing_xy, collapse = ", "))
}
zone_points <- cov_panel %>%
  distinct(zone_id, x, y) %>%
  filter(!is.na(x), !is.na(y))
if (anyDuplicated(zone_points$zone_id) > 0) {
  stop("A zone has multiple distinct reference coordinates.")
}
zones_sf <- st_as_sf(zone_points, coords = c("x", "y"), crs = 32637)

#   Assign DHS children to zones (nearest-feature)
if (any(is.na(DHS_data$longnum)) || any(is.na(DHS_data$latnum))) {
  stop("Missing DHS coordinates.")
}
children_sf <- st_as_sf(DHS_data, coords = c("longnum", "latnum"),
                        crs = 4326, remove = FALSE)
children_projected <- st_transform(children_sf, st_crs(zones_sf))
nearest_zone <- st_nearest_feature(children_projected, zones_sf)
DHS_data$zone_id <- zones_sf$zone_id[nearest_zone]
PostN <- DHS %>%
  select(row_id_orig, longnum, latnum, year, post) %>%
  filter(!is.na(post)) %>%
  left_join(
    DHS_data %>% select(row_id_orig, zone_id),
    by = "row_id_orig"
  )

DHS_data <- DHS_data %>% mutate(year = as.integer(year))
PostN    <- PostN    %>% mutate(year = as.integer(year))
if (any(is.na(DHS_data$zone_id)) || any(is.na(PostN$zone_id)) ||
    any(is.na(DHS_data$year))    || any(is.na(PostN$year))) {
  stop("Missing zone assignment or year.")
}
cat("\n--- ZONE ASSIGNMENT ---\n")
cat("Children assigned:", nrow(DHS_data), "\n")
cat("PostN records assigned:", nrow(PostN), "\n")
cat("Number of zones:", n_distinct(DHS_data$zone_id), "\n")

#   Neonatal counts — DHS_data
neonatal_summary <- DHS_data %>%
  group_by(zone_id, year) %>%
  summarise(
    neonatal_n   = n(),                    # all children (died + lived)
    neonatal_pos = sum(neonatal == 1),
    .groups = "drop"
  )

#   Under-five counts — DHS_data
under5_summary <- DHS_data %>%
  group_by(zone_id, year) %>%
  summarise(
    under5_n   = n(),                      # all children (died + lived)
    under5_pos = sum(under5 == 1),
    .groups = "drop"
  )

#   Post-neonatal counts — PostN DIRECTLY, no subtraction
#    PostN is already the post-neonatal risk set (children who reached 1 month).
#    post_n = number of children in PostN in this zone-year.
post_summary <- PostN %>%
  group_by(zone_id, year) %>%
  summarise(
    post_n   = n(),                        # direct count, died + lived
    post_pos = sum(post == 1),
    .groups = "drop"
  )

#   Combine the three outcome count datasets
panel_counts <- neonatal_summary %>%
  full_join(post_summary,   by = c("zone_id", "year")) %>%
  full_join(under5_summary, by = c("zone_id", "year"))

if (any(panel_counts$neonatal_n != panel_counts$under5_n, na.rm = TRUE)) {
  stop("Neonatal and under-five denominators differ. Check DHS_data.")
}

#  Neonatal / under-five event consistency
#     The two outcomes are derived under DIFFERENT censoring rules:
#       neonatal  : censored in days
#       under5    : censored in months
#     Therefore a neonatal death is not guaranteed to also appear as an
#     under-five death, and vice versa. The mismatch is a coding artifact,
#     not a data error, and must NOT be "corrected" by overwriting under5.
 n_neonatal_only <- sum(panel_counts$neonatal_pos > 0 &
                         panel_counts$neonatal_pos > panel_counts$under5_pos,
                       na.rm = TRUE)
n_under5_only   <- sum(panel_counts$under5_pos > 0 &
                         panel_counts$under5_pos >= panel_counts$neonatal_pos,
                       na.rm = TRUE)

child_neonatal_only <- sum(DHS_data$neonatal == 1 & DHS_data$under5 == 0,
                           na.rm = TRUE)
child_under5_only   <- sum(DHS_data$under5 == 1 & DHS_data$neonatal == 0,
                           na.rm = TRUE)

cat("\n--- NEONATAL / UNDER-FIVE CENSORING ARTIFACT ---\n")
cat("Zone-years where neonatal deaths > under-five deaths:",
    n_neonatal_only, "\n")
cat("Zone-years where under-five deaths >= neonatal deaths:",
    n_under5_only, "\n")
cat("Children coded neonatal = 1 and under5 = 0:", child_neonatal_only, "\n")
cat("Children coded under5 = 1 and neonatal = 0:", child_under5_only, "\n")
cat("Reason: neonatal censored in days, under-five censored in months.\n")
cat("These outcomes are NOT nested; they are modelled on their own risk sets.\n")

# Report as a methods note, not as an error
artifact_note <- tibble(
  artifact = c("zone-years with neonatal > under5",
               "zone-years with under5 >= neonatal",
               "children neonatal=1 & under5=0",
               "children under5=1 & neonatal=0"),
  count = c(n_neonatal_only, n_under5_only,
            child_neonatal_only, child_under5_only)
)
write.csv(artifact_note,
          file.path(out_dir, "step1_censoring_artifact.csv"),
          row.names = FALSE)

#   Join counts to covariates
 unmatched_counts <- panel_counts %>%
  anti_join(cov_panel %>% distinct(zone_id, year), by = c("zone_id", "year"))

cat("\n--- DHS ZONE-YEAR COVERAGE CHECK ---\n")
cat("DHS zone-year groups:", nrow(panel_counts), "\n")
cat("Zone-year groups without covariates:", nrow(unmatched_counts), "\n")

panel <- full_join(cov_panel, panel_counts, by = c("zone_id", "year")) %>%
  mutate(
    zone_id = as.character(zone_id),
    year    = as.integer(year),
    neonatal = if_else(!is.na(neonatal_n) & neonatal_n > 0,
                       neonatal_pos / neonatal_n, NA_real_),
    post     = if_else(!is.na(post_n)     & post_n     > 0,
                       post_pos     / post_n,     NA_real_),
    under5   = if_else(!is.na(under5_n)   & under5_n   > 0,
                       under5_pos   / under5_n,   NA_real_)
  )

duplicates <- panel %>% count(zone_id, year) %>% filter(n > 1)
if (nrow(duplicates) > 0) {
  print(duplicates)
  stop("Duplicate zone-year rows after joining.")
}

# Validate binomial counts

validate_binomial <- function(data, event_var, denom_var, label) {
  d <- data %>% filter(!is.na(.data[[event_var]]), !is.na(.data[[denom_var]]))
  invalid <- d %>% filter(
    .data[[denom_var]] <= 0 |
      .data[[event_var]] <  0 |
      .data[[event_var]] >  .data[[denom_var]] |
      .data[[event_var]] != round(.data[[event_var]]) |
      .data[[denom_var]] != round(.data[[denom_var]])
  )
  if (nrow(invalid) > 0) { print(invalid); stop(label, ": invalid binomial counts.") }
  cat(label, "| rows:", nrow(d),
      "| events:", sum(d[[event_var]]),
      "| denominator:", sum(d[[denom_var]]), "\n")
}

cat("\n--- OUTCOME-SPECIFIC BINOMIAL VALIDATION ---\n")
validate_binomial(panel, "neonatal_pos", "neonatal_n", "NEONATAL")
validate_binomial(panel, "post_pos",     "post_n",     "POST-NEONATAL")
validate_binomial(panel, "under5_pos",   "under5_n",   "UNDER-FIVE")

#   Compare with original DHS totals
cat("\n--- ORIGINAL DHS vs ASSIGNED COUNTS ---\n")

original_totals <- tibble(
  outcome = c("neonatal", "post", "under5"),
  original_events = c(sum(DHS_data$neonatal == 1),
                      sum(PostN$post == 1),
                      sum(DHS_data$under5 == 1))
)
assigned_totals <- tibble(
  outcome = c("neonatal", "post", "under5"),
  assigned_events = c(sum(panel$neonatal_pos, na.rm = TRUE),
                      sum(panel$post_pos,     na.rm = TRUE),
                      sum(panel$under5_pos,   na.rm = TRUE))
)
print(left_join(original_totals, assigned_totals, by = "outcome") %>%
        mutate(difference = original_events - assigned_events))

#  Retain frozen covariates that exist in the panel
neonatal_covs <- intersect(neonatal_covs, names(panel))
post_covs     <- intersect(post_covs,     names(panel))
under5_covs   <- intersect(under5_covs,   names(panel))
if (length(neonatal_covs) == 0 || length(post_covs) == 0 ||
    length(under5_covs) == 0) {
  stop("One or more outcomes have no available frozen covariates.")
}
cat("\n--- FROZEN COVARIATES ---\n")
cat("Neonatal:", length(neonatal_covs), "\n")
cat("Post-neonatal:", length(post_covs), "\n")
cat("Under-five:", length(under5_covs), "\n")

#  Year indices
 panel_years <- sort(unique(cov_panel$year))
if (!identical(panel_years, seq(min(panel_years), max(panel_years)))) {
  stop("Covariate panel years are not continuous.")
}
panel <- panel %>% mutate(year_idx = match(year, panel_years))

#   Zone indices
 zone_levels <- sort(unique(cov_panel$zone_id))
panel <- panel %>% mutate(zone_idx = match(zone_id, zone_levels))
n_zones <- length(zone_levels)
n_years <- length(panel_years)

cat("\nNumber of zones:", n_zones, "\n")
cat("Number of years:", n_years, "\n")
cat("Total panel rows:", nrow(panel), "\n")

#  Calendar-year lags
 lag_source <- panel %>%
  filter(!is.na(year_idx)) %>%
  select(zone_id, year,
         neonatal_lag = neonatal,
         post_lag     = post,
         under5_lag   = under5) %>%
  mutate(year = year + 1L)

panel <- panel %>% left_join(lag_source, by = c("zone_id", "year"))

cat("\n--- CALENDAR-YEAR LAG AVAILABILITY ---\n")
print(tibble(
  outcome        = c("neonatal", "post", "under5"),
  available_lags = c(sum(!is.na(panel$neonatal_lag)),
                     sum(!is.na(panel$post_lag)),
                     sum(!is.na(panel$under5_lag))),
  missing_lags   = c(sum(is.na(panel$neonatal_lag)),
                     sum(is.na(panel$post_lag)),
                     sum(is.na(panel$under5_lag)))
))

#   Polygon adjacency graph
 admin <- st_as_sf(geodata::gadm(area, level = 2, path = tempdir()))   # GADM 4.1, downloaded
if (!"GID_2" %in% names(admin)) stop("GID_2 missing from admin-2 shapefile.")

admin$GID_2    <- as.character(admin$GID_2)
admin$zone_idx <- match(admin$GID_2, zone_levels)
admin <- admin %>% filter(!is.na(zone_idx)) %>% arrange(zone_idx)

if (nrow(admin) != n_zones ||
    anyDuplicated(admin$zone_idx) > 0 ||
    !identical(admin$zone_idx, seq_len(n_zones))) {
  stop("Panel zone IDs and shapefile zone IDs do not match one-to-one.")
}

nb <- spdep::poly2nb(admin, queen = TRUE)
if (any(spdep::card(nb) == 0)) warning("Some zones have no polygon neighbours.")

adj_file <- file.path(out_dir, "zone_graph.adj")
spdep::nb2INLA(adj_file, nb)
G <- INLA::inla.read.graph(adj_file)

cat("\nAdjacency graph zones:", n_zones, "\n")
cat("Mean neighbours:", round(mean(spdep::card(nb)), 2), "\n")

#   Separate outcome panels
 neonatal_panel <- panel %>% filter(!is.na(neonatal_pos),
                                   !is.na(neonatal_n), neonatal_n > 0)
post_panel     <- panel %>% filter(!is.na(post_pos),
                                   !is.na(post_n),     post_n     > 0)
under5_panel   <- panel %>% filter(!is.na(under5_pos),
                                   !is.na(under5_n),   under5_n   > 0)

cat("\n--- OUTCOME PANEL ROWS ---\n")
cat("Neonatal rows:",      nrow(neonatal_panel), "\n")
cat("Post-neonatal rows:", nrow(post_panel),     "\n")
cat("Under-five rows:",    nrow(under5_panel),   "\n")

#   Save prepared inputs
saveRDS(panel,          file.path(out_dir, "panel_inla_prepared.rds"))
saveRDS(neonatal_panel, file.path(out_dir, "neonatal_panel_inla_prepared.rds"))
saveRDS(post_panel,     file.path(out_dir, "post_panel_inla_prepared.rds"))
saveRDS(under5_panel,   file.path(out_dir, "under5_panel_inla_prepared.rds"))

saveRDS(
  list(neonatal = neonatal_covs, post = post_covs, under5 = under5_covs,
       n_years = n_years, panel_years = panel_years, zone_levels = zone_levels),
  file.path(out_dir, "frozen_inla_covariates.rds")
)
saveRDS(G, file.path(out_dir, "zone_graph.rds"))

#   Final summary
cat("\n============================================================\n")
cat("FINAL OUTCOME DENOMINATORS\n")
cat("============================================================\n")
print(tibble(
  outcome = c("Neonatal", "Post-neonatal", "Under-five"),
  events  = c(sum(panel$neonatal_pos, na.rm = TRUE),
              sum(panel$post_pos,     na.rm = TRUE),
              sum(panel$under5_pos,   na.rm = TRUE)),
  denominator = c(sum(panel$neonatal_n, na.rm = TRUE),
                  sum(panel$post_n,     na.rm = TRUE),
                  sum(panel$under5_n,   na.rm = TRUE)),
  zone_year_rows = c(nrow(neonatal_panel),
                     nrow(post_panel),
                     nrow(under5_panel))
))
cat("\n============================================================\n")
cat("CHUNK 1 COMPLETE\n")
cat("============================================================\n")
 
#----  PRIMARY INLA MODELS  ----
# Reads the three wide outcome panels saved by Chunk 1.
# Denominators are used exactly as saved:
#   neonatal_n = all children          (died + lived)
#   under5_n   = all children          (died + lived)
#   post_n     = children in PostN     (reached 1 month, died + lived)
# post_n is independent of neonatal_n. The cross-outcome check verifies only
# the constraints that must hold: 0 <= post_pos <= post_n and post_n <= neonatal_n.
 
suppressPackageStartupMessages({
  library(tidyverse)
  library(INLA)
})
out_dir <- file.path(getwd(), "mortality_outputs", "final_mortal")
cov_list <- readRDS(file.path(out_dir, "frozen_inla_covariates.rds"))
G        <- readRDS(file.path(out_dir, "zone_graph.rds"))
n_years  <- cov_list$n_years
#  Graph vs zone_levels
if (G$n != length(cov_list$zone_levels)) {
  stop(sprintf("Graph nodes (%d) != zone_levels (%d). Rebuild Chunk 1.",
               G$n, length(cov_list$zone_levels)))
}
cat("Graph OK: nodes =", G$n, "\n")
#   Denominator audit
audit_denominator <- function(panel_file, event_col, denom_col, covs, label) {
  full <- readRDS(file.path(out_dir, panel_file))
  
  cov_ok <- stats::complete.cases(
    full[, c("year_idx", "zone_idx", covs), drop = FALSE]
  )
  keep <- !is.na(full[[event_col]]) &
    !is.na(full[[denom_col]]) &
    full[[denom_col]] > 0 &
    cov_ok
  fit  <- full[keep,  , drop = FALSE]
  drop <- full[!keep, , drop = FALSE]
  
  cat("\n===== DENOMINATOR AUDIT:", label, "=====\n")
  cat(sprintf("Full panel   : %5d zone-years | %6d events | %7d children\n",
              nrow(full), sum(full[[event_col]], na.rm = TRUE),
              sum(full[[denom_col]], na.rm = TRUE)))
  cat(sprintf("Fitted panel : %5d zone-years | %6d events | %7d children\n",
              nrow(fit), sum(fit[[event_col]], na.rm = TRUE),
              sum(fit[[denom_col]], na.rm = TRUE)))
  cat(sprintf("Dropped      : %5d zone-years | %6d events | %7d children\n",
              nrow(drop), sum(drop[[event_col]], na.rm = TRUE),
              sum(drop[[denom_col]], na.rm = TRUE)))
  cat(sprintf("Inside fitted denominator -> deaths: %6d | survivors: %6d | total: %7d\n",
              sum(fit[[event_col]]),
              sum(fit[[denom_col]]) - sum(fit[[event_col]]),
              sum(fit[[denom_col]])))
  
  stopifnot(all(fit[[event_col]] >= 0),
            all(fit[[event_col]] <= fit[[denom_col]]))
  invisible(list(full = full, fit = fit, drop = drop))
}

audit_neonatal <- audit_denominator(
  "neonatal_panel_inla_prepared.rds", "neonatal_pos", "neonatal_n",
  cov_list$neonatal, "neonatal"
)
audit_post <- audit_denominator(
  "post_panel_inla_prepared.rds", "post_pos", "post_n",
  cov_list$post, "post"
)
audit_under5 <- audit_denominator(
  "under5_panel_inla_prepared.rds", "under5_pos", "under5_n",
  cov_list$under5, "under5"
)

#   Cross-outcome check — post is its own risk set, no subtraction
 cat("\n===== CROSS-OUTCOME DENOMINATOR CHECK =====\n")
check <- audit_neonatal$full %>%
  select(zone_id, year, neonatal_n) %>%
  inner_join(
    audit_post$full %>% select(zone_id, year, post_n, post_pos),
    by = c("zone_id", "year")
  )

stopifnot(
  all(check$post_pos >= 0, na.rm = TRUE),
  all(check$post_pos <= check$post_n, na.rm = TRUE)
)

larger_than_births <- check %>% filter(post_n > neonatal_n)
if (nrow(larger_than_births) > 0) {
  warning(sprintf(
    "%d zone-years have post_n > neonatal_n (impossible; check zone assignment).",
    nrow(larger_than_births)
  ))
  print(head(larger_than_births, 10))
} else {
  cat("post_n <= neonatal_n in every zone-year. OK.\n")
}

cat(sprintf(
  "Mean post_n / neonatal_n = %.3f (share of newborns surviving month 1).\n",
  mean(check$post_n / check$neonatal_n, na.rm = TRUE)
))
#  Generic fit function
fit_outcome <- function(panel_file, event_col, denom_col, covs, label) {
  full <- readRDS(file.path(out_dir, panel_file))
  
  cov_ok <- stats::complete.cases(
    full[, c("year_idx", "zone_idx", covs), drop = FALSE]
  )
  keep <- !is.na(full[[event_col]]) &
    !is.na(full[[denom_col]]) &
    full[[denom_col]] > 0 &
    cov_ok
  
  dt <- full[keep, , drop = FALSE]
  dt <- dt[order(dt$zone_idx, dt$year), , drop = FALSE]
  if (nrow(dt) == 0) stop("No observations for ", label)
  form <- as.formula(paste(
    event_col, "~ 1 +",
    paste(covs, collapse = " + "),
    "+ f(year_idx, model = 'ar1', values = 1:", n_years, ")",
    "+ f(zone_idx, model = 'bym2', graph = G,",
    "scale.model = TRUE, constr = TRUE)"
  ))
  
  INLA::inla(
    formula           = form,
    data              = dt,
    family            = "binomial",
    Ntrials           = dt[[denom_col]],
    control.compute   = list(dic = TRUE, waic = TRUE, cpo = TRUE),
    control.predictor = list(compute = TRUE, link = 1),
    control.inla      = list(strategy = "simplified.laplace",
                             int.strategy = "eb"),
    verbose           = FALSE
  )
}
#   Fit the three models
cat("\nFitting neonatal...\n")
fit_neonatal <- fit_outcome(
  "neonatal_panel_inla_prepared.rds",
  "neonatal_pos", "neonatal_n",
  cov_list$neonatal, "neonatal"
)
saveRDS(fit_neonatal, file.path(out_dir, "fit_neonatal_inla.rds"))
cat("\nFitting post-neonatal...\n")
fit_post <- fit_outcome(
  "post_panel_inla_prepared.rds",
  "post_pos", "post_n",
  cov_list$post, "post"
)
saveRDS(fit_post, file.path(out_dir, "fit_post_inla.rds"))

cat("\nFitting under-five...\n")
fit_under5 <- fit_outcome(
  "under5_panel_inla_prepared.rds",
  "under5_pos", "under5_n",
  cov_list$under5, "under5"
)
saveRDS(fit_under5, file.path(out_dir, "fit_under5_inla.rds"))
#   Fit criteria
 fit_criteria <- bind_rows(
  lapply(c("neonatal", "post", "under5"), function(nm) {
    f <- get(paste0("fit_", nm))
    data.frame(
      outcome  = nm,
      DIC      = round(f$dic$dic, 2),
      WAIC     = round(f$waic$waic, 2),
      mean_CPO = round(mean(f$cpo$cpo, na.rm = TRUE), 4),
      n_obs    = length(f$cpo$cpo)
    )
  })
)

write.csv(fit_criteria,
          file.path(out_dir, "step8_fit_criteria.csv"),
          row.names = FALSE)
cat("\nCHUNK 2 COMPLETE\n")
print(fit_criteria, row.names = FALSE)
 
#----  PRIMARY RESULTS SUMMARY  ----
# Fixed effects, hyperparameters, fit criteria, fitted values, Excel workbook
# Reads the three wide outcome panels and the three fitted models from Chunk 

out_dir <- file.path(getwd(), "mortality_outputs", "final_mortal")
cat("============================================================\n")
cat("CHUNK 3 — PRIMARY RESULTS SUMMARY\n")
cat("============================================================\n\n")

#   Load fits and panels
fit_neonatal <- readRDS(file.path(out_dir, "fit_neonatal_inla.rds"))
fit_post     <- readRDS(file.path(out_dir, "fit_post_inla.rds"))
fit_under5   <- readRDS(file.path(out_dir, "fit_under5_inla.rds"))
fits         <- list(neonatal = fit_neonatal, post = fit_post, under5 = fit_under5)
panel_neonatal <- readRDS(file.path(out_dir, "neonatal_panel_inla_prepared.rds"))
panel_post     <- readRDS(file.path(out_dir, "post_panel_inla_prepared.rds"))
panel_under5   <- readRDS(file.path(out_dir, "under5_panel_inla_prepared.rds"))
panels <- list(neonatal = panel_neonatal, post = panel_post, under5 = panel_under5)
cov_list <- readRDS(file.path(out_dir, "frozen_inla_covariates.rds"))

#  Fixed effects table
 fixed_tbl <- purrr::map_dfr(names(fits), function(nm) {
  fs <- fits[[nm]]$summary.fixed
  fs$parameter <- rownames(fs)
  fs %>%
    mutate(outcome = nm, .before = 1,
           excl_zero = (`0.025quant` > 0) | (`0.975quant` < 0),
           sig_95 = ifelse(excl_zero, "*", "")) %>%
    select(outcome, parameter, mean, sd,
           q025 = `0.025quant`, q500 = `0.5quant`, q975 = `0.975quant`,
           excl_zero, sig_95)
})
write.csv(fixed_tbl,
          file.path(out_dir, "step8_fixed_effects.csv"),
          row.names = FALSE)

#   Hyperparameters
hyper_tbl <- purrr::map_dfr(names(fits), function(nm) {
  hs <- fits[[nm]]$summary.hyperpar
  hs$hyperparameter <- rownames(hs)
  hs %>%
    mutate(outcome = nm, .before = 1) %>%
    select(outcome, hyperparameter, mean, sd,
           q025 = `0.025quant`, q500 = `0.5quant`, q975 = `0.975quant`)
})
write.csv(hyper_tbl,
          file.path(out_dir, "step8_hyperparameters.csv"),
          row.names = FALSE)
#  Fit criteria
 fit_criteria <- tibble(
  outcome  = names(fits),
  DIC      = sapply(fits, function(f) round(f$dic$dic, 2)),
  WAIC     = sapply(fits, function(f) round(f$waic$waic, 2)),
  mean_CPO = sapply(fits, function(f) round(mean(f$cpo$cpo, na.rm = TRUE), 4)),
  n_obs    = sapply(fits, function(f) length(f$cpo$cpo))
)
write.csv(fit_criteria,
          file.path(out_dir, "step8_fit_criteria.csv"),
          row.names = FALSE)

#  Fitted values (row-aligned to the model's own fitted data)
#    INLA fits on the rows after NA-filtering in Chunk 2, so we must
#    reproduce that filter here to align summary.fitted.values.
 event_vars <- c(neonatal = "neonatal_pos", post = "post_pos", under5 = "under5_pos")
denom_vars <- c(neonatal = "neonatal_n",   post = "post_n",   under5 = "under5_n")
fitted_all <- purrr::map_dfr(names(fits), function(nm) {
  full <- panels[[nm]]
  covs <- cov_list[[nm]]
  cov_ok <- stats::complete.cases(
    full[, c("year_idx", "zone_idx", covs), drop = FALSE]
  )
  keep <- !is.na(full[[event_vars[[nm]]]]) &
    !is.na(full[[denom_vars[[nm]]]]) &
    full[[denom_vars[[nm]]]] > 0 &
    cov_ok
  dt <- full[keep, , drop = FALSE]
  dt <- dt[order(dt$zone_idx, dt$year), , drop = FALSE]
  fv <- fits[[nm]]$summary.fitted.values
  
  if (nrow(fv) != nrow(dt)) {
    stop(sprintf("Fitted-value row mismatch for %s: fv %d vs dt %d.",
                 nm, nrow(fv), nrow(dt)))
  }
  bind_cols(
    dt %>%
      transmute(zone_id, year,
                denominator     = .data[[denom_vars[[nm]]]],
                observed_events = .data[[event_vars[[nm]]]]),
    fv %>%
      transmute(fitted_probability = mean,
                fitted_sd          = sd,
                q025               = `0.025quant`,
                q500               = `0.5quant`,
                q975               = `0.975quant`)
  ) %>%
    mutate(outcome = nm, .before = 1)
})
saveRDS(fitted_all, file.path(out_dir, "step8_fitted_values.rds"))
write.csv(fitted_all,
          file.path(out_dir, "step8_fitted_values.csv"),
          row.names = FALSE)

# INLA vs Ridge (per outcome, own denominator)
 ridge_compare <- purrr::map_dfr(names(fits), function(nm) {
  full <- panels[[nm]]
  covs <- cov_list[[nm]]
  cov_ok <- stats::complete.cases(
    full[, c(covs), drop = FALSE]
  )
  keep <- !is.na(full[[event_vars[[nm]]]]) &
    !is.na(full[[denom_vars[[nm]]]]) &
    full[[denom_vars[[nm]]]] > 0 &
    cov_ok
  
  dt <- full[keep, , drop = FALSE]
  if (nrow(dt) < 30) {
    return(tibble(outcome = character(0),
                  parameter = character(0),
                  ridge_coef = numeric(0)))
  }
  
  X <- as.matrix(dt[, covs, drop = FALSE])
  y <- dt[[event_vars[[nm]]]] / dt[[denom_vars[[nm]]]]
  w <- dt[[denom_vars[[nm]]]]
  m <- cv.glmnet(X, y, weights = w, alpha = 0, nfolds = 5)
  
  tibble(outcome    = nm,
         parameter  = covs,
         ridge_coef = as.numeric(coef(m, s = "lambda.min"))[-1])
})

comparison <- fixed_tbl %>%
  filter(parameter != "(Intercept)") %>%
  select(outcome, parameter,
         inla_mean = mean,
         inla_q025 = q025,
         inla_q975 = q975,
         excl_zero) %>%
  left_join(ridge_compare, by = c("outcome", "parameter")) %>%
  mutate(sign_match = sign(inla_mean) == sign(ridge_coef))

write.csv(comparison,
          file.path(out_dir, "step8_inla_vs_ridge.csv"),
          row.names = FALSE)

#  Covariates used
covariates_used <- bind_rows(
  tibble(outcome = "neonatal", covariate = cov_list$neonatal),
  tibble(outcome = "post",     covariate = cov_list$post),
  tibble(outcome = "under5",   covariate = cov_list$under5)
)
write.csv(covariates_used,
          file.path(out_dir, "step8_covariates_used.csv"),
          row.names = FALSE)

#  Excel workbook
wb <- createWorkbook()
addWorksheet(wb, "Fit_Criteria");    writeData(wb, "Fit_Criteria",    fit_criteria)
addWorksheet(wb, "Fixed_Effects");   writeData(wb, "Fixed_Effects",   fixed_tbl)
addWorksheet(wb, "Hyperparameters"); writeData(wb, "Hyperparameters", hyper_tbl)
addWorksheet(wb, "INLA_vs_Ridge");   writeData(wb, "INLA_vs_Ridge",   comparison)
addWorksheet(wb, "Covariates_Used"); writeData(wb, "Covariates_Used", covariates_used)
saveWorkbook(wb,
             file.path(out_dir, "step8_summary.xlsx"),
             overwrite = TRUE)
#   Report
cat("Fit criteria:\n")
print(fit_criteria, row.names = FALSE)

cat("\nSignificant fixed effects (95% CI excludes 0):\n")
print(
  fixed_tbl %>%
    filter(excl_zero, parameter != "(Intercept)") %>%
    select(outcome, parameter, mean, q025, q975),
  row.names = FALSE
)
cat("\n============================================================\n")
cat("CHUNK 3 COMPLETE — primary results saved\n")
cat("============================================================\n")

#---- SENSITIVITY 1: NUTRITION (stunt vs wast)  ----
# Uses post_panel_inla_prepared.rds and post_n (no n_children, no lag column
# required — the post-neonatal model does not include a lagged outcome).

out_dir <- file.path(getwd(), "mortality_outputs", "final_mortal")
cat("============================================================\n")
cat("CHUNK 4 — SENSITIVITY 1: NUTRITION\n")
cat("============================================================\n\n")

panel    <- readRDS(file.path(out_dir, "post_panel_inla_prepared.rds"))
cov_list <- readRDS(file.path(out_dir, "frozen_inla_covariates.rds"))
G        <- readRDS(file.path(out_dir, "zone_graph.rds"))
n_years  <- cov_list$n_years

fit_sens_post <- function(data, covs, label) {
  event_col <- "post_pos"
  denom_col <- "post_n"
  cov_ok <- stats::complete.cases(
    data[, c("year_idx", "zone_idx", covs), drop = FALSE]
  )
  keep <- !is.na(data[[event_col]]) &
    !is.na(data[[denom_col]]) &
    data[[denom_col]] > 0 &
    cov_ok
  dt <- data[keep, , drop = FALSE]
  dt <- dt[order(dt$zone_idx, dt$year), , drop = FALSE]
  if (nrow(dt) == 0) stop("No observations for ", label)
  
  form <- as.formula(paste(
    event_col, "~ 1 +",
    paste(covs, collapse = " + "),
    "+ f(year_idx, model = 'ar1', values = 1:", n_years, ")",
    "+ f(zone_idx, model = 'bym2', graph = G,",
    "scale.model = TRUE, constr = TRUE)"
  ))
  
  INLA::inla(
    formula           = form,
    data              = dt,
    family            = "binomial",
    Ntrials           = dt[[denom_col]],
    control.compute   = list(dic = TRUE, waic = TRUE, cpo = TRUE),
    control.predictor = list(compute = TRUE, link = 1),
    control.inla      = list(strategy = "simplified.laplace",
                             int.strategy = "eb"),
    verbose           = FALSE
  )
}
#  post without stunt
cat("Sens 1a: post-neonatal WITHOUT stunt\n")
post_no_stunt <- setdiff(cov_list$post, "stunt")
fit_b1 <- fit_sens_post(panel, post_no_stunt, "sens1a")
saveRDS(fit_b1, file.path(out_dir, "sens1a_post_no_stunt.rds"))
cat(sprintf("  DIC = %.2f | WAIC = %.2f\n\n",
            fit_b1$dic$dic, fit_b1$waic$waic))
#  post without wast
cat("Sens 1b: post-neonatal WITHOUT wast\n")
post_no_wast <- setdiff(cov_list$post, "wast")
fit_b2 <- fit_sens_post(panel, post_no_wast, "sens1b")
saveRDS(fit_b2, file.path(out_dir, "sens1b_post_no_wast.rds"))
cat(sprintf("  DIC = %.2f | WAIC = %.2f\n\n",
            fit_b2$dic$dic, fit_b2$waic$waic))

# Compare nutrition coefficients
primary_post <- readRDS(file.path(out_dir, "fit_post_inla.rds"))

nutrition_compare <- bind_rows(
  data.frame(model = "Primary (both)",
             parameter = c("stunt", "wast"),
             mean = c(primary_post$summary.fixed["stunt","mean"],
                      primary_post$summary.fixed["wast","mean"]),
             q025 = c(primary_post$summary.fixed["stunt","0.025quant"],
                      primary_post$summary.fixed["wast","0.025quant"]),
             q975 = c(primary_post$summary.fixed["stunt","0.975quant"],
                      primary_post$summary.fixed["wast","0.975quant"])),
  data.frame(model = "Sens 1a (no stunt)", parameter = "wast",
             mean = fit_b1$summary.fixed["wast","mean"],
             q025 = fit_b1$summary.fixed["wast","0.025quant"],
             q975 = fit_b1$summary.fixed["wast","0.975quant"]),
  data.frame(model = "Sens 1b (no wast)", parameter = "stunt",
             mean = fit_b2$summary.fixed["stunt","mean"],
             q025 = fit_b2$summary.fixed["stunt","0.025quant"],
             q975 = fit_b2$summary.fixed["stunt","0.975quant"])
)

write.csv(nutrition_compare,
          file.path(out_dir, "sens1_nutrition_comparison.csv"),
          row.names = FALSE)
cat("Nutrition coefficient comparison:\n")
print(nutrition_compare, row.names = FALSE)
cat("\n============================================================\n")
cat("CHUNK 4 COMPLETE — Sens 1 saved\n")
cat("============================================================\n")

#----  SENSITIVITY 2: PfPR WITHOUT IRS+ITNUSE  ----
#           + SENSITIVITY 3: neonatal WITHOUT sanitation
# Uses post_panel_inla_prepared.rds, under5_panel_inla_prepared.rds,
# neonatal_panel_inla_prepared.rds and their own denominators.

suppressPackageStartupMessages({
  library(tidyverse)
  library(INLA)
})

out_dir <- file.path(getwd(), "mortality_outputs", "final_mortal")
cat("============================================================\n")
cat(" SENSITIVITY 2: PfPR  +  Sens 3 neonatal\n")
cat("============================================================\n\n")
cov_list <- readRDS(file.path(out_dir, "frozen_inla_covariates.rds"))
G        <- readRDS(file.path(out_dir, "zone_graph.rds"))
n_years  <- cov_list$n_years

fit_any <- function(panel_file, event_col, denom_col, covs, label) {
  full <- readRDS(file.path(out_dir, panel_file))
  cov_ok <- stats::complete.cases(
    full[, c("year_idx", "zone_idx", covs), drop = FALSE]
  )
  keep <- !is.na(full[[event_col]]) &
    !is.na(full[[denom_col]]) &
    full[[denom_col]] > 0 &
    cov_ok
  
  dt <- full[keep, , drop = FALSE]
  dt <- dt[order(dt$zone_idx, dt$year), , drop = FALSE]
  if (nrow(dt) == 0) stop("No observations for ", label)
  form <- as.formula(paste(
    event_col, "~ 1 +",
    paste(covs, collapse = " + "),
    "+ f(year_idx, model = 'ar1', values = 1:", n_years, ")",
    "+ f(zone_idx, model = 'bym2', graph = G,",
    "scale.model = TRUE, constr = TRUE)"
  ))
  
  INLA::inla(
    formula           = form,
    data              = dt,
    family            = "binomial",
    Ntrials           = dt[[denom_col]],
    control.compute   = list(dic = TRUE, waic = TRUE, cpo = TRUE),
    control.predictor = list(compute = TRUE, link = 1),
    control.inla      = list(strategy = "simplified.laplace",
                             int.strategy = "eb"),
    verbose           = FALSE
  )
}
#  post without irs + itnuse 
cat("Sens 2a: post-neonatal WITHOUT irs, itnuse\n")
post_no_mal_int <- setdiff(cov_list$post, c("irs", "itnuse"))
fit_c1 <- fit_any("post_panel_inla_prepared.rds",  "post_pos", "post_n",
                  post_no_mal_int, "sens2a")
saveRDS(fit_c1, file.path(out_dir, "sens2a_post_no_malaria_interventions.rds"))
cat(sprintf("  DIC = %.2f | WAIC = %.2f\n\n",
            fit_c1$dic$dic, fit_c1$waic$waic))

#   under5 without irs + itnuse
cat("Sens 2b: under-five WITHOUT irs, itnuse\n")
under5_no_mal_int <- setdiff(cov_list$under5, c("irs", "itnuse"))
fit_c2 <- fit_any("under5_panel_inla_prepared.rds", "under5_pos", "under5_n",
                  under5_no_mal_int, "sens2b")
saveRDS(fit_c2,
        file.path(out_dir, "sens2b_under5_no_malaria_interventions.rds"))
cat(sprintf("  DIC = %.2f | WAIC = %.2f\n\n",
            fit_c2$dic$dic, fit_c2$waic$waic))

#  Compare pfpr coefficients 
primary_post   <- readRDS(file.path(out_dir, "fit_post_inla.rds"))
primary_under5 <- readRDS(file.path(out_dir, "fit_under5_inla.rds"))

pfpr_compare <- bind_rows(
  data.frame(model = "Primary post", parameter = "pfpr",
             mean = primary_post$summary.fixed["pfpr","mean"],
             q025 = primary_post$summary.fixed["pfpr","0.025quant"],
             q975 = primary_post$summary.fixed["pfpr","0.975quant"]),
  data.frame(model = "Sens 2a post (no irs/itnuse)", parameter = "pfpr",
             mean = fit_c1$summary.fixed["pfpr","mean"],
             q025 = fit_c1$summary.fixed["pfpr","0.025quant"],
             q975 = fit_c1$summary.fixed["pfpr","0.975quant"]),
  data.frame(model = "Primary under5", parameter = "pfpr",
             mean = primary_under5$summary.fixed["pfpr","mean"],
             q025 = primary_under5$summary.fixed["pfpr","0.025quant"],
             q975 = primary_under5$summary.fixed["pfpr","0.975quant"]),
  data.frame(model = "Sens 2b under5 (no irs/itnuse)", parameter = "pfpr",
             mean = fit_c2$summary.fixed["pfpr","mean"],
             q025 = fit_c2$summary.fixed["pfpr","0.025quant"],
             q975 = fit_c2$summary.fixed["pfpr","0.975quant"])
)

write.csv(pfpr_compare,
          file.path(out_dir, "sens2_pfpr_comparison.csv"),
          row.names = FALSE)
cat("PfPR coefficient comparison:\n")
print(pfpr_compare, row.names = FALSE)

#   neonatal without sanitation 
cat("\nSens 3: neonatal WITHOUT sanitation\n")
neonatal_no_san <- setdiff(cov_list$neonatal, "san")
fit_d <- fit_any("neonatal_panel_inla_prepared.rds",
                 "neonatal_pos", "neonatal_n",
                 neonatal_no_san, "sens3")
saveRDS(fit_d, file.path(out_dir, "sens3_neonatal_no_san.rds"))
cat(sprintf("  DIC = %.2f | WAIC = %.2f\n\n",
            fit_d$dic$dic, fit_d$waic$waic))
cat("\n============================================================\n")
cat("CHUNK 5 COMPLETE — Sens 2 and Sens 3 saved\n")
cat("============================================================\n")

# SENSITIVITY 3: WATER WITHOUT SANITATION
# Reads the pre-computed sens3 fit from Chunk 5, and builds the comparison.

out_dir <- file.path(getwd(), "mortality_outputs", "final_mortal")
cat("============================================================\n")
cat("CHUNK 6 — SENSITIVITY 3: WATER (no sanitation)\n")
cat("============================================================\n\n")
sens3_path <- file.path(out_dir, "sens3_neonatal_no_san.rds")
if (!file.exists(sens3_path)) {
  stop("sens3_neonatal_no_san.rds not found — run Chunk 5 first.")
}

fit_d <- readRDS(sens3_path)
primary_neonatal <- readRDS(file.path(out_dir, "fit_neonatal_inla.rds"))
water_compare <- bind_rows(
  data.frame(model = "Primary neonatal", parameter = "water",
             mean = primary_neonatal$summary.fixed["water","mean"],
             q025 = primary_neonatal$summary.fixed["water","0.025quant"],
             q975 = primary_neonatal$summary.fixed["water","0.975quant"]),
  data.frame(model = "Sens 3 neonatal (no san)", parameter = "water",
             mean = fit_d$summary.fixed["water","mean"],
             q025 = fit_d$summary.fixed["water","0.025quant"],
             q975 = fit_d$summary.fixed["water","0.975quant"])
)

write.csv(water_compare,
          file.path(out_dir, "sens3_water_comparison.csv"),
          row.names = FALSE)
cat("Water coefficient comparison:\n")
print(water_compare, row.names = FALSE)
cat("\n============================================================\n")
cat("CHUNK 6 COMPLETE — Sens 3 comparison saved\n")
cat("============================================================\n")

#  WATER SENSITIVITY ANALYSIS
# Compares water inclusion, five-calendar-year lagged water, and adjustment.
# Uses neonatal_panel_inla_prepared.rds (no n_children).

out_dir <- file.path(getwd(), "mortality_outputs", "final_mortal")
panel    <- readRDS(file.path(out_dir, "neonatal_panel_inla_prepared.rds"))
cov_list <- readRDS(file.path(out_dir, "frozen_inla_covariates.rds"))
G        <- readRDS(file.path(out_dir, "zone_graph.rds"))
n_years       <- cov_list$n_years
neonatal_covs <- cov_list$neonatal
primary_fit   <- readRDS(file.path(out_dir, "fit_neonatal_inla.rds"))

# Fitting function for the neonatal model (no outcome lag term;
# the AR1 on year_idx and BYM2 already absorb serial/spatial structure,
# matching the primary fit in Chunk 2).
fit_water_model <- function(data, covs, label) {
  cov_ok <- stats::complete.cases(
    data[, c("year_idx", "zone_idx", covs), drop = FALSE]
  )
  keep <- !is.na(data$neonatal_pos) &
    !is.na(data$neonatal_n) &
    data$neonatal_n > 0 &
    cov_ok
  
  dt <- data[keep, , drop = FALSE]
  dt <- dt[order(dt$zone_idx, dt$year), , drop = FALSE]
  if (nrow(dt) == 0) stop("No observations for ", label)
  form <- as.formula(paste(
    "neonatal_pos ~ 1 +",
    paste(covs, collapse = " + "),
    "+ f(year_idx, model = 'ar1', values = 1:", n_years, ")",
    "+ f(zone_idx, model = 'bym2', graph = G,",
    "scale.model = TRUE, constr = TRUE)"
  ))
  
  INLA::inla(
    formula           = form,
    data              = dt,
    family            = "binomial",
    Ntrials           = dt$neonatal_n,
    control.compute   = list(dic = TRUE, waic = TRUE, cpo = TRUE),
    control.predictor = list(compute = TRUE, link = 1),
    control.inla      = list(strategy = "simplified.laplace",
                             int.strategy = "eb"),
    verbose           = FALSE
  )
}

#   with vs without water, common observations
cat("\nTEST 1 — Water inclusion\n")
if (!"water" %in% neonatal_covs) stop("'water' not in neonatal covs.")
covs_no_water <- setdiff(neonatal_covs, "water")
common_vars <- c("neonatal_pos", "neonatal_n", "year_idx", "zone_idx",
                 neonatal_covs)
dt_common <- panel %>%
  filter(if_all(all_of(common_vars), ~ !is.na(.x))) %>%
  arrange(zone_idx, year)
fit_with_water    <- fit_water_model(dt_common, neonatal_covs,  "with_water")
fit_without_water <- fit_water_model(dt_common, covs_no_water,  "no_water")

delta_dic  <- fit_without_water$dic$dic  - fit_with_water$dic$dic
delta_waic <- fit_without_water$waic$waic - fit_with_water$waic$waic
cat("Common observations:", nrow(dt_common), "\n")
cat("DIC with water:",    round(fit_with_water$dic$dic, 2), "\n")
cat("DIC without water:", round(fit_without_water$dic$dic, 2), "\n")
cat("Delta DIC (without - with):",  round(delta_dic, 2), "\n")
cat("Delta WAIC (without - with):", round(delta_waic, 2), "\n")

#   five-calendar-year lagged water
cat("\nTEST 2 — Five-calendar-year lagged water\n")
water_lag_source <- readRDS(file.path(out_dir, "panel_inla_prepared.rds")) %>%   # full covariate panel
  select(zone_id, year, water_lag5 = water) %>%
  mutate(year = year + 5L)
panel_lag <- panel %>%
  left_join(water_lag_source, by = c("zone_id", "year"))

if (all(is.na(panel_lag$water_lag5))) stop("No 5-yr lagged water found.")
covs_lag     <- c(setdiff(neonatal_covs, "water"), "water_lag5")
fit_water_lag <- fit_water_model(panel_lag, covs_lag, "water_lag5")

wl_row  <- fit_water_lag$summary.fixed["water_lag5", ]
wl_mean <- wl_row[["mean"]]
wl_q025 <- wl_row[["0.025quant"]]
wl_q975 <- wl_row[["0.975quant"]]

cat(sprintf("water_lag5: beta = %+.4f (95%% CrI %+.4f to %+.4f)\n",
            wl_mean, wl_q025, wl_q975))
verdict_lag <- if (wl_q025 > 0 || wl_q975 < 0)
  "Lagged water association excludes zero." else
    "Lagged water association includes zero."
cat("Interpretation:", verdict_lag, "\n")

#  remove built + education
cat("\nTEST 3 — Adjustment sensitivity\n")
covs_no_conf <- setdiff(neonatal_covs, c("built", "educ"))
fit_no_conf  <- fit_water_model(dt_common, covs_no_conf, "no_built_educ")

if (!"water" %in% rownames(fit_no_conf$summary.fixed))
  stop("Water coefficient missing in adjusted sensitivity model.")
w_row   <- fit_no_conf$summary.fixed["water", ]
w_mean  <- w_row[["mean"]]
w_q025  <- w_row[["0.025quant"]]
w_q975  <- w_row[["0.975quant"]]
cat(sprintf("Water without built and education: beta = %+.4f (95%% CrI %+.4f to %+.4f)\n",
            w_mean, w_q025, w_q975))

# Summarise water coefficients
primary_water <- primary_fit$summary.fixed["water", ]

water_results <- bind_rows(
  tibble(model = "Primary neonatal", coefficient = "water",
         mean = primary_water[["mean"]],
         q025 = primary_water[["0.025quant"]],
         q975 = primary_water[["0.975quant"]]),
  tibble(model = "Without built and education", coefficient = "water",
         mean = w_mean, q025 = w_q025, q975 = w_q975),
  tibble(model = "Five-year calendar lag", coefficient = "water_lag5",
         mean = wl_mean, q025 = wl_q025, q975 = wl_q975)
)
write.csv(water_results,
          file.path(out_dir, "sens4_water_decision_report.csv"),
          row.names = FALSE)
saveRDS(
  list(
    fit_with_water         = fit_with_water,
    fit_without_water      = fit_without_water,
    fit_water_lag5         = fit_water_lag,
    fit_without_built_educ = fit_no_conf,
    delta_dic              = delta_dic,
    delta_waic             = delta_waic,
    water_results          = water_results
  ),
  file.path(out_dir, "water_decision_tests.rds")
)
cat("\nWater sensitivity results:\n")
print(water_results)
cat("\nCHUNK 7 COMPLETE — water sensitivity results saved.\n")
#  COMBINED SUMMARY
suppressPackageStartupMessages({
  library(tidyverse)
  library(openxlsx)
})
out_dir <- file.path(getwd(), "mortality_outputs", "final_mortal")
cat("============================================================\n")
cat("COMBINED SUMMARY\n")
cat("============================================================\n\n")
#   Load comparison tables
sens1        <- read.csv(file.path(out_dir, "sens1_nutrition_comparison.csv"))
sens2        <- read.csv(file.path(out_dir, "sens2_pfpr_comparison.csv"))
sens3        <- read.csv(file.path(out_dir, "sens3_water_comparison.csv"))
fit_criteria <- read.csv(file.path(out_dir, "step8_fit_criteria.csv"))
#  Criteria for sensitivity models
add_criteria <- function(rds, label) {
  path <- file.path(out_dir, rds)
  if (!file.exists(path)) {
    warning("Missing fit file, skipping: ", rds)
    return(NULL)
  }
  f <- readRDS(path)
  data.frame(
    outcome  = label,
    DIC      = round(f$dic$dic, 2),
    WAIC     = round(f$waic$waic, 2),
    mean_CPO = round(mean(f$cpo$cpo, na.rm = TRUE), 4),
    n_obs    = length(f$cpo$cpo)
  )
}

sens_criteria <- bind_rows(
  add_criteria("sens1a_post_no_stunt.rds",  "sens1a_post_no_stunt"),
  add_criteria("sens1b_post_no_wast.rds",   "sens1b_post_no_wast"),
  add_criteria("sens2a_post_no_malaria_interventions.rds",
               "sens2a_post_no_irs_itnuse"),
  add_criteria("sens2b_under5_no_malaria_interventions.rds",
               "sens2b_under5_no_irs_itnuse"),
  add_criteria("sens3_neonatal_no_san.rds", "sens3_neonatal_no_san")
)

all_criteria <- bind_rows(fit_criteria, sens_criteria)
write.csv(all_criteria,
          file.path(out_dir, "step8_sensitivity_fit_criteria.csv"),
          row.names = FALSE)
#   Water decision tests summary
water_decision_path <- file.path(out_dir, "water_decision_tests.rds")
if (file.exists(water_decision_path)) {
  wd <- readRDS(water_decision_path)
  
  safe_coef <- function(fit, coef_name) {
    if (is.null(fit) || is.null(fit$summary.fixed)) return(NA_real_)
    sf <- fit$summary.fixed
    if (!coef_name %in% rownames(sf)) return(NA_real_)
    as.numeric(sf[coef_name, "mean"])
  }
  safe_num <- function(x, fmt) {
    if (is.null(x) || length(x) == 0 || is.na(x)) return("NA")
    sprintf(fmt, as.numeric(x))
  }
  
  beta_lag5    <- safe_coef(wd$fit_water_lag5,         "water_lag5")
  beta_no_conf <- safe_coef(wd$fit_without_built_educ, "water")
  delta_dic_val  <- if (is.null(wd$delta_dic))  NA_real_ else as.numeric(wd$delta_dic)
  delta_waic_val <- if (is.null(wd$delta_waic)) NA_real_ else as.numeric(wd$delta_waic)
  
  water_tests_report <- data.frame(
    test  = c("Test 1: DIC without water (common cases)",
              "Test 1: WAIC without water (common cases)",
              "Test 2: 5-yr lag water coefficient",
              "Test 3: water coefficient without built/educ"),
    value = c(safe_num(delta_dic_val,  "%+.2f"),
              safe_num(delta_waic_val, "%+.2f"),
              safe_num(beta_lag5,      "%+.4f"),
              safe_num(beta_no_conf,   "%+.4f")),
    stringsAsFactors = FALSE
  )
  
  write.csv(water_tests_report,
            file.path(out_dir, "sens4_water_decision_tests.csv"),
            row.names = FALSE)
  cat("\nWater decision tests summary:\n")
  print(water_tests_report, row.names = FALSE)
} else {
  warning("water_decision_tests.rds not found — skipping water decision report.")
}
cat("\nCHUNK 8 COMPLETE — combined summary saved.\n")

out_dir <- file.path(getwd(), "mortality_outputs", "final_mortal")
cov_list <- readRDS(file.path(out_dir, "frozen_inla_covariates.rds"))
G        <- readRDS(file.path(out_dir, "zone_graph.rds"))
n_years  <- cov_list$n_years
fit_iid <- function(panel_file, event_col, denom_col, covs, label) {
  full <- readRDS(file.path(out_dir, panel_file))
  cov_ok <- stats::complete.cases(full[, c("year_idx","zone_idx", covs), drop = FALSE])
  keep <- !is.na(full[[event_col]]) & !is.na(full[[denom_col]]) &
    full[[denom_col]] > 0 & cov_ok
  dt <- full[keep, , drop = FALSE]
  dt$zone_year_idx <- as.integer(factor(paste(dt$zone_id, dt$year)))
  dt <- dt[order(dt$zone_idx, dt$year), , drop = FALSE]
  
  form <- as.formula(paste(
    event_col, "~ 1 +", paste(covs, collapse = " + "),
    "+ f(year_idx, model = 'ar1', values = 1:", n_years, ")",
    "+ f(zone_idx, model = 'bym2', graph = G, scale.model = TRUE, constr = TRUE)",
    "+ f(zone_year_idx, model = 'iid')"
  ))
  
  INLA::inla(formula = form, data = dt, family = "binomial",
             Ntrials = dt[[denom_col]],
             control.compute   = list(dic = TRUE, waic = TRUE, cpo = TRUE),
             control.predictor = list(compute = TRUE, link = 1),
             control.inla      = list(strategy = "simplified.laplace",
                                      int.strategy = "eb"),
             verbose = FALSE)
}

fit_neonatal_iid <- fit_iid("neonatal_panel_inla_prepared.rds",
                            "neonatal_pos","neonatal_n", cov_list$neonatal, "neonatal")
saveRDS(fit_neonatal_iid, file.path(out_dir, "fit_neonatal_iid_sensitivity.rds"))
fit_post_iid <- fit_iid("post_panel_inla_prepared.rds",
                     "post_pos","post_n", cov_list$post, "post")
saveRDS(fit_post_iid, file.path(out_dir, "fit_post_iid_sensitivity.rds"))
fit_under5_iid <- fit_iid("under5_panel_inla_prepared.rds",
                          "under5_pos","under5_n", cov_list$under5, "under5")
saveRDS(fit_under5_iid, file.path(out_dir, "fit_under5_iid_sensitivity.rds"))

cpo_compare <- bind_rows(
  data.frame(outcome = c("neonatal","post","under5"),
             model   = "primary",
             DIC     = c(fit_neonatal$dic$dic, fit_post$dic$dic, fit_under5$dic$dic),
             WAIC    = c(fit_neonatal$waic$waic, fit_post$waic$waic, fit_under5$waic$waic),
             mean_CPO= c(mean(fit_neonatal$cpo$cpo, na.rm=TRUE),
                         mean(fit_post$cpo$cpo, na.rm=TRUE),
                         mean(fit_under5$cpo$cpo, na.rm=TRUE))),
  data.frame(outcome = c("neonatal","post","under5"),
             model   = "with_zone_year_iid",
             DIC     = c(fit_neonatal_iid$dic$dic, fit_post_iid$dic$dic, fit_under5_iid$dic$dic),
             WAIC    = c(fit_neonatal_iid$waic$waic, fit_post_iid$waic$waic, fit_under5_iid$waic$waic),
             mean_CPO= c(mean(fit_neonatal_iid$cpo$cpo, na.rm=TRUE),
                         mean(fit_post_iid$cpo$cpo, na.rm=TRUE),
                         mean(fit_under5_iid$cpo$cpo, na.rm=TRUE)))
)
write.csv(cpo_compare, file.path(out_dir, "step9_cpo_comparison.csv"), row.names = FALSE)
print(cpo_compare, row.names = FALSE)

neonatal_covs <- cov_list$neonatal
covs_no_pm25  <- setdiff(neonatal_covs, "pm25")
panel_neon    <- readRDS(file.path(out_dir, "neonatal_panel_inla_prepared.rds"))
cov_ok <- stats::complete.cases(panel_neon[, c("year_idx","zone_idx", covs_no_pm25), drop = FALSE])
keep   <- !is.na(panel_neon$neonatal_pos) & !is.na(panel_neon$neonatal_n) &
  panel_neon$neonatal_n > 0 & cov_ok
dt <- panel_neon[keep, , drop = FALSE]
form <- as.formula(paste(
  "neonatal_pos ~ 1 +", paste(covs_no_pm25, collapse = " + "),
  "+ f(year_idx, model = 'ar1', values = 1:", n_years, ")",
  "+ f(zone_idx, model = 'bym2', graph = G, scale.model = TRUE, constr = TRUE)"))
fit_dust <- INLA::inla(formula = form, data = dt, family = "binomial",
                       Ntrials = dt$neonatal_n,
                       control.compute   = list(dic = TRUE, waic = TRUE, cpo = TRUE),
                       control.predictor = list(compute = TRUE, link = 1),
                       control.inla      = list(strategy = "simplified.laplace", int.strategy = "eb"),
                       verbose = FALSE)
saveRDS(fit_dust, file.path(out_dir, "sens5_neonatal_no_pm25.rds"))

dust_compare <- data.frame(
  model     = c("Primary neonatal","Sens 5 (no pm25)"),
  parameter = c("dust","dust"),
  mean      = c(fit_neonatal$summary.fixed["dust","mean"],
                fit_dust$summary.fixed["dust","mean"]),
  q025      = c(fit_neonatal$summary.fixed["dust","0.025quant"],
                fit_dust$summary.fixed["dust","0.025quant"]),
  q975      = c(fit_neonatal$summary.fixed["dust","0.975quant"],
                fit_dust$summary.fixed["dust","0.975quant"])
)
write.csv(dust_compare, file.path(out_dir, "sens5_dust_comparison.csv"), row.names = FALSE)

fitted_all <- readRDS(file.path(out_dir, "step8_fitted_values.rds"))
national <- fitted_all %>%
  mutate(pred_deaths = fitted_probability * denominator) %>%
  group_by(outcome, year) %>%
  summarise(denom = sum(denominator),
            obs   = sum(observed_events),
            pred  = sum(pred_deaths),
            rate_obs  = obs  / denom,
            rate_pred = pred / denom,
            .groups = "drop")
write.csv(national, file.path(out_dir, "step9_national_rates.csv"), row.names = FALSE)
# Requires fe_draws for each outcome; regenerate quickly from the fit summaries
fixed_or <- fixed_tbl %>% mutate(
  OR_median  = exp(q500),
  OR_lower95 = exp(q025),
  OR_upper95 = exp(q975)
)
write.csv(fixed_or, file.path(out_dir, "step9_fixed_effects_or.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))


#===================================
# model compration
#===================================

# 00_m1_fit.R — Build M1 first-stage objects for the 9-model comparison
stopifnot(exists("surv_df"), exists("frozen_covariates"))
inla.setOption(num.threads = "4:1")
#  Covariate extractor (Zenodo + GBD)  
get_cov_zone_year <- function(cov, yr, pts) {
  if (exists("all_standardized") && cov %in% names(all_standardized)) {
    r   <- all_standardized[[cov]]
    yrs <- as.integer(sub(".*_(\\d{4})$", "\\1", names(r)))
    idx <- match(yr, yrs); if (is.na(idx)) idx <- 1L
    return(terra::extract(r[[idx]], pts)[[1]])
  }
  gbd_map <- c(
    educ="education_standardized", san="wash_standardized",
    water="water_standardized",    hiv="hiv_standardized",
    diarrh="diarrhea_standardized",anem="Anaemia_standardized",
    stunt="stunting_standardized", dpt1="dpt1_standardized",
    dpt3="dpt3_standardized",      ebf="ebf_standardized",
    wast="severe_standardized")
  if (cov %in% names(gbd_map)) {
    ln <- gbd_map[[cov]]
    if (!exists(ln)) return(rep(NA_real_, nrow(pts)))
    lst <- get(ln)
    key <- as.character(yr)
    if (!key %in% names(lst)) key <- names(lst)[length(lst)]
    return(terra::extract(lst[[key]], pts)[[1]])
  }
  rep(NA_real_, nrow(pts))
}
#  M1 fit for one outcome 
fit_m1_one <- function(surv_df, frozen_covariates, outcome, cov_key) {
  cat("\n==== M1 fit:", outcome, "====\n")
  
  panel <- surv_df %>%
    mutate(year = as.integer(gc_birth_year)) %>%
    filter(year %in% 2000:2016, !is.na(zone_id)) %>%
    group_by(zone_id, year) %>%
    summarise(y = mean(.data[[outcome]], na.rm = TRUE),
              n = dplyr::n(), .groups = "drop") %>%
    filter(!is.na(y), n > 0)
  
  cent <- surv_df %>%
    distinct(zone_id, zone_x, zone_y) %>%
    rename(x = zone_x, y = zone_y)
  panel <- left_join(panel, cent, by = "zone_id")
  
  covs <- setdiff(frozen_covariates$covariate_lists[[cov_key]], "time")
  for (cv in covs) {
    panel[[cv]] <- NA_real_
    for (yr in sort(unique(panel$year))) {
      idx <- which(panel$year == yr)
      panel[[cv]][idx] <- get_cov_zone_year(
        cv, yr, as.matrix(panel[idx, c("x","y")]))
    }
  }
  
  panel <- panel %>%
    mutate(logit_rate  = qlogis(pmax(pmin(y, 1 - 1e-6), 1e-6)),
           median_rate = y,
           year_id     = as.integer(factor(year)),
           cell        = zone_id,
           Intercept   = 1) %>%
    filter(complete.cases(.[, covs]))
  year_index <- setNames(seq_len(length(unique(panel$year))),
                         sort(unique(panel$year)))
  n_years    <- length(year_index)
  mesh <- inla.mesh.2d(loc = as.matrix(panel[, c("x","y")]),
                       max.edge = c(0.5, 2), cutoff = 0.2,
                       offset = c(0.3, 1.5))
  spde <- inla.spde2.pcmatern(mesh, alpha = 2,
                              prior.range = c(1, 0.5),
                              prior.sigma = c(1, 0.5))
  A <- inla.spde.make.A(mesh, loc = as.matrix(panel[, c("x","y")]),
                        group = panel$year_id, n.group = n_years)
  fidx <- inla.spde.make.index("field", n.spde = spde$n.spde,
                               n.group = n_years)
  
  stack <- inla.stack(
    data    = list(Y = ifelse(panel$year == max(panel$year), NA, panel$logit_rate)),  # test year held out
    A       = list(A, 1),
    effects = list(field = fidx$field, field.group = fidx$field.group,
                   static = 1:mesh$n, year_id = panel$year_id,
                   data.frame(panel[, c("Intercept", covs), drop = FALSE])),
    tag     = "est")
  form <- as.formula(paste(
    "Y ~ -1 + Intercept +", paste(covs, collapse = " + "),
    "+ f(static,  model = spde)",
    "+ f(year_id, model = 'ar1')",
    "+ f(field,   model = spde, group = field.group,",
    "    control.group = list(model = 'ar1'))"))
  
  fit <- inla(form, data = inla.stack.data(stack),
              control.predictor = list(A = inla.stack.A(stack), compute = TRUE),
              control.compute   = list(dic = TRUE, waic = TRUE, config = TRUE),
              control.inla      = list(strategy = "gaussian", int.strategy = "eb"),
              verbose = FALSE)
  
  list(dat_fit = panel, mesh = mesh, fit_M1 = fit, year_index_all = year_index)
}

#   Run for all three outcomes 
u5m <- fit_m1_one(surv_df, frozen_covariates, "under5",   "under5")
nm  <- fit_m1_one(surv_df, frozen_covariates, "neonatal", "neonatal")
pnm <- fit_m1_one(surv_df, frozen_covariates, "post",     "post")

dat_fit_u5m <- u5m$dat_fit; mesh_u5m <- u5m$mesh
fit_M1_u5m  <- u5m$fit_M1;  year_index_u5m <- u5m$year_index_all
dat_fit_nm  <- nm$dat_fit;  mesh_nm  <- nm$mesh
fit_M1_nm   <- nm$fit_M1;   year_index_nm  <- nm$year_index_all
dat_fit_pnm <- pnm$dat_fit; mesh_pnm <- pnm$mesh
fit_M1_pnm  <- pnm$fit_M1;  year_index_pnm <- pnm$year_index_all

dir.create("m1_stage", showWarnings = FALSE)
saveRDS(list(
  dat_fit_u5m = dat_fit_u5m, mesh_u5m = mesh_u5m,
  fit_M1_u5m  = fit_M1_u5m,  year_index_u5m = year_index_u5m,
  dat_fit_nm  = dat_fit_nm,  mesh_nm  = mesh_nm,
  fit_M1_nm   = fit_M1_nm,   year_index_nm  = year_index_nm,
  dat_fit_pnm = dat_fit_pnm, mesh_pnm = mesh_pnm,
  fit_M1_pnm  = fit_M1_pnm,  year_index_pnm = year_index_pnm),
  "m1_stage/m1_objects.rds", compress = "xz")

cat("\nSaved m1_stage/m1_objects.rds\n")

# Load M1 objects for the 9-model comparison   
 if (!exists("dat_fit_u5m", inherits = FALSE)) {
  m1_path <- Sys.getenv("SAE_M1_RDS",
                        unset = "m1_stage/m1_objects.rds")
  if (!file.exists(m1_path))
    stop("M1 objects not found at: ", m1_path,
         "\nRun 00_m1_fit.R first, or set SAE_M1_RDS.")
  list2env(readRDS(m1_path), envir = .GlobalEnv)
  cat("[LOAD] M1 objects loaded from", m1_path, "\n")
} else {
  cat("[LOAD] M1 objects already in memory.\n")
}

required_m1 <- c("dat_fit_u5m","mesh_u5m","fit_M1_u5m","year_index_u5m",
                 "dat_fit_nm","mesh_nm","fit_M1_nm","year_index_nm",
                 "dat_fit_pnm","mesh_pnm","fit_M1_pnm","year_index_pnm")
missing_m1 <- required_m1[!vapply(required_m1, exists, logical(1),
                                  envir = .GlobalEnv)]
if (length(missing_m1) > 0)
  stop("Missing: ", paste(missing_m1, collapse = ", "))
cat("[LOAD] All 12 M1 objects present.\n")
 
#==============================================================================
# 9-model comparison driver (function definition only)
# Fits 9 models: M0 persistence, M1 INLA full, M2 stacking, M3 LightGBM,
# M4 BYM2 INLA, M5 linear trend, M6 random forest, M7 elastic net, M8 GAM.
# =============================================================================

inla.setOption(blas.num.threads = 1L)
inla.setOption(num.threads      = "1:1")
`%||%` <- function(a, b) if (is.null(a)) b else a
rmse_fun <- function(p, y) sqrt(mean((p - y)^2, na.rm = TRUE))
mae_fun  <- function(p, y) mean(abs(p - y), na.rm = TRUE)
run_model_comparison <- function(cfg) {
  prefix         <- cfg$prefix
  dat_fit        <- cfg$dat_fit
  mesh           <- cfg$mesh
  fit_M1         <- cfg$fit_M1
  year_index_all <- cfg$year_index_all
  selected_covs  <- cfg$selected_covs
  cat("\n============================================================\n")
  cat(" 9-MODEL COMPARISON:", prefix, "\n")
  cat("============================================================\n")
  
  n_sp        <- mesh$n
  n_years_all <- length(year_index_all)
  stopifnot(length(selected_covs) > 0)
  spde <- inla.spde2.pcmatern(mesh = mesh, alpha = 2,
                              prior.range = c(50000, 0.5),
                              prior.sigma = c(1, 0.5))
  stopifnot(spde$n.spde == n_sp)
  
  feats     <- c(selected_covs, "year", "x", "y")
  years_tr  <- sort(unique(dat_fit$year))
  val_year  <- tail(years_tr, 2)[1]
  test_year <- tail(years_tr, 1)
  test_all  <- dat_fit[dat_fit$year == test_year, ]
  train_all <- dat_fit[dat_fit$year <= val_year, ]
  train_core<- dat_fit[dat_fit$year <  val_year, ]
  
  set.seed(20260101)
  test_sub <- test_all[sample.int(nrow(test_all), min(2000, nrow(test_all))), ]
  val_sub  <- train_all[train_all$year == val_year, ]
  if (nrow(val_sub) > 20000)
    val_sub <- val_sub[sample.int(nrow(val_sub), 20000), ]
  truth_logit <- test_sub$logit_rate
  truth_prob  <- test_sub$median_rate
  store <- list()
  
  ## M0 persistence
  last_vals <- dat_fit[dat_fit$year == val_year, c("cell", "logit_rate")]
  m0 <- last_vals$logit_rate[match(test_sub$cell, last_vals$cell)]
  if (anyNA(m0)) m0[is.na(m0)] <- mean(last_vals$logit_rate, na.rm = TRUE)
  store$M0 <- list(pred = m0, truth = truth_logit,
                   rmse = rmse_fun(m0, truth_logit),
                   mae  = mae_fun(m0,  truth_logit))
  
  ## M1 INLA full
  predict_M1_logit <- function(df, n_draws = 200, seed = 777) {
    set.seed(seed)
    sel <- c(list(Intercept = 1),
             setNames(as.list(rep(1, length(selected_covs))), selected_covs),
             list(static  = 1:n_sp,
                  year_id = 1:n_years_all,
                  field   = 1:(n_sp * n_years_all)))
    post  <- inla.posterior.sample(n_draws, fit_M1, selection = sel)
    lat   <- rownames(post[[1]]$latent)
    lat_m <- vapply(post, function(d) as.numeric(d$latent[, 1]),
                    numeric(length(lat)))
    fe_nm <- c("Intercept", selected_covs)
    fe_i  <- vapply(fe_nm, function(b) {
      hit <- grep(paste0("^", b, "($|:[0-9]+$|\\.[0-9]+$|\\[[0-9]+\\]$)"), lat)
      if (!length(hit)) stop("Fixed effect not found: ", b)
      hit[1]
    }, integer(1))
    st_r <- grep("^static(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$",  lat)
    ye_r <- grep("^year_id(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$", lat)
    fl_r <- grep("^field(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$",   lat)
    stopifnot(length(st_r) == n_sp,
              length(ye_r) == n_years_all,
              length(fl_r) == n_sp * n_years_all)
    fe_d <- t(lat_m[fe_i, , drop = FALSE])
    st_d <- lat_m[st_r, , drop = FALSE]
    ye_d <- t(lat_m[ye_r, , drop = FALSE])
    fl_d <- lat_m[fl_r, , drop = FALSE]
    
    A    <- inla.spde.make.A(mesh, loc = as.matrix(df[, c("x", "y")]))
    yr_idx <- unname(year_index_all[as.character(df$year)])
    X    <- as.matrix(df[, c("Intercept", selected_covs)])
    eta  <- X %*% t(fe_d) + as.matrix(A %*% st_d)
    for (u in unique(yr_idx)) {
      r   <- which(yr_idx == u)
      blk <- ((u - 1) * n_sp + 1):(u * n_sp)
      eta[r, ] <- eta[r, , drop = FALSE] +
        as.matrix(A[r, , drop = FALSE] %*% fl_d[blk, , drop = FALSE]) +
        matrix(ye_d[, u], length(r), n_draws, byrow = TRUE)
    }
    rm(post, lat_m); gc(verbose = FALSE)
    rowMeans(eta)
  }
  test_m1 <- test_sub; test_m1$Intercept <- 1
  m1_pred <- predict_M1_logit(test_m1, n_draws = 200)
  store$M1 <- list(pred = m1_pred, truth = truth_logit,
                   rmse = rmse_fun(m1_pred, truth_logit),
                   mae  = mae_fun(m1_pred,  truth_logit))
  X_train <- as.matrix(train_core[, feats]); y_train <- train_core$logit_rate
  X_val   <- as.matrix(train_all[train_all$year == val_year, feats])
  y_val   <- train_all$logit_rate[train_all$year == val_year]
  X_test  <- as.matrix(test_sub[, feats])
  
  ## M3 LightGBM
  dtrain <- lgb.Dataset(X_train, label = y_train)
  dvalid <- lgb.Dataset(X_val,   label = y_val, reference = dtrain)
  m3 <- lgb.train(
    list(objective = "regression", metric = "rmse",
         learning_rate = 0.05, num_leaves = 63,
         min_data_in_leaf = 100, feature_fraction = 0.8,
         bagging_fraction = 0.8, bagging_freq = 5, verbose = -1),
    dtrain, nrounds = 800,
    valids = list(valid = dvalid), early_stopping_rounds = 40)
  m3_pred <- predict(m3, X_test)
  store$M3 <- list(pred = m3_pred, truth = truth_logit,
                   rmse = rmse_fun(m3_pred, truth_logit),
                   mae  = mae_fun(m3_pred,  truth_logit),
                   best_iter = m3$best_iter)
  ## M6 random forest
  set.seed(20260101)
  m6 <- ranger(x = X_train, y = y_train, num.trees = 500,
               mtry = max(1, floor(length(feats) / 3)),
               min.node.size = 20, sample.fraction = 0.7,
               verbose = FALSE, seed = 20260101)
  m6_pred <- predict(m6, X_test)$predictions
  store$M6 <- list(pred = m6_pred, truth = truth_logit,
                   rmse = rmse_fun(m6_pred, truth_logit),
                   mae  = mae_fun(m6_pred,  truth_logit))
  ## M7 elastic net
  set.seed(20260101)
  m7_cv <- cv.glmnet(X_train, y_train, alpha = 0.5,
                     lambda = exp(seq(log(1e-3), log(1e2), length.out = 40)),
                     nfolds = 5, standardize = TRUE)
  m7_pred <- predict(m7_cv, X_test, s = "lambda.min")[, 1]
  store$M7 <- list(pred = m7_pred, truth = truth_logit,
                   rmse = rmse_fun(m7_pred, truth_logit),
                   mae  = mae_fun(m7_pred,  truth_logit),
                   lambda = m7_cv$lambda.min)
  ## M8 GAM
  gam_covs <- selected_covs[vapply(selected_covs, function(nm) {
    v <- train_core[[nm]]; v <- v[!is.na(v)]
    length(unique(v)) >= 8
  }, logical(1))]
  dropped_m8 <- setdiff(selected_covs, gam_covs)
  gam_formula <- as.formula(
    paste("logit_rate ~",
          paste(sprintf("s(%s, k = 6)", gam_covs), collapse = " + "),
          "+ te(x, y, k = c(5, 5))"))
  m8 <- gam(gam_formula, data = train_core, method = "REML",
            family = gaussian())
  m8_pred <- predict(m8, newdata = test_sub, type = "response")
  store$M8 <- list(pred = m8_pred, truth = truth_logit,
                   rmse = rmse_fun(m8_pred, truth_logit),
                   mae  = mae_fun(m8_pred,  truth_logit),
                   dropped_covs = dropped_m8,
                   dev_expl = summary(m8)$dev.expl)
  ## M2 stacking
  nnls_weights <- function(A, b) {
    D <- t(A) %*% A + diag(1e-8, ncol(A))
    d <- t(A) %*% b
    solve.QP(D, d, diag(ncol(A)), rep(0, ncol(A)), meq = 0)$solution
  }
  val_m1 <- val_sub; val_m1$Intercept <- 1
  preds_val <- list(
    M1 = predict_M1_logit(val_m1, n_draws = 100),
    M3 = predict(m3, as.matrix(val_sub[, feats])),
    M6 = predict(m6, as.matrix(val_sub[, feats]))$predictions,
    M7 = predict(m7_cv, as.matrix(val_sub[, feats]), s = "lambda.min")[, 1],
    M8 = predict(m8, newdata = val_sub, type = "response"))
  A_val <- do.call(cbind, preds_val); b_val <- val_sub$logit_rate
  wt <- nnls_weights(A_val, b_val); wt <- wt / sum(wt)
  names(wt) <- names(preds_val)
  
  test_preds_mat <- do.call(cbind, lapply(names(preds_val),
                                          function(m) store[[m]]$pred))
  colnames(test_preds_mat) <- names(preds_val)
  m2_pred <- as.numeric(test_preds_mat %*% wt)
  store$M2 <- list(pred = m2_pred, truth = truth_logit,
                   rmse = rmse_fun(m2_pred, truth_logit),
                   mae  = mae_fun(m2_pred,  truth_logit),
                   weights = wt)
  ## M5 linear trend
  trend <- train_all %>%
    group_by(cell) %>% filter(n() >= 3) %>%
    summarise(ybar = mean(logit_rate), tbar = mean(year),
              slope = sum((year - tbar) * (logit_rate - ybar)) /
                sum((year - tbar)^2), .groups = "drop")
  m5 <- test_sub %>% select(cell, year) %>%
    left_join(trend, by = "cell") %>%
    mutate(p = ybar + slope * (year - tbar)) %>% pull(p)
  store$M5 <- list(pred = m5, truth = truth_logit,
                   rmse = rmse_fun(m5, truth_logit),
                   mae  = mae_fun(m5,  truth_logit))
  ## M4 BYM2 INLA
  m4 <- tryCatch({
    xy_unique <- dat_fit %>% distinct(cell, x, y)
    pts <- as.matrix(xy_unique[, c("x", "y")])
    cell_size <- mean(diff(range(pts[, 1])) / sqrt(nrow(pts)),
                      diff(range(pts[, 2])) / sqrt(nrow(pts)))
    nb <- spdep::dnearneigh(pts, d1 = 0, d2 = cell_size * 1.01,
                            longlat = FALSE)
    n_nodes <- length(nb); nb_len <- vapply(nb, length, integer(1))
    i_idx <- rep(seq_len(n_nodes), nb_len)
    j_idx <- unlist(nb, use.names = FALSE)
    keep  <- j_idx > 0L & i_idx != j_idx
    i_idx <- i_idx[keep]; j_idx <- j_idx[keep]
    graph <- Matrix::sparseMatrix(i = i_idx, j = j_idx, x = 1,
                                  dims = c(n_nodes, n_nodes), repr = "C")
    tr4 <- train_all[sample.int(nrow(train_all),
                                min(200000, nrow(train_all))), ]
    cols <- c("cell", "x", "y", "year_id", selected_covs)
    if (!"year_id" %in% names(tr4))
      tr4$year_id <- year_index_all[as.character(tr4$year)]
    if (!"year_id" %in% names(test_sub))
      test_sub$year_id <- year_index_all[as.character(test_sub$year)]
    tr4$node_id <- match(tr4$cell, xy_unique$cell)
    d_m4 <- bind_rows(
      cbind(tr4[, c("node_id", cols, selected_covs)], Y = tr4$logit_rate),
      cbind(test_sub[, cols],                          Y = NA_real_))
    n_tr4 <- nrow(tr4); n_te4 <- nrow(test_sub)
    form_M4 <- as.formula(paste(
      "Y ~", paste(selected_covs, collapse = " + "),
      "+ f(node_id, model = 'bym2', graph = graph, scale.model = TRUE,",
      "    constr = TRUE,",
      "    hyper = list(phi  = list(prior = 'pc', param = c(0.5, 2/3)),",
      "                 prec = list(prior = 'pc.prec', param = c(1, 0.01))))",
      "+ f(year_id, model = 'rw2', values = 1:", n_years_all, ",",
      "    constr = TRUE, scale.model = TRUE,",
      "    hyper = list(prec = list(prior = 'pc.prec', param = c(1, 0.01))))"))
    fit_M4 <- inla(form_M4, family = "gaussian", data = d_m4,
                   control.predictor = list(compute = TRUE),
                   control.compute   = list(config = FALSE),
                   control.inla      = list(strategy = "gaussian",
                                            int.strategy = "eb"),
                   num.threads = "2:1", verbose = FALSE)
    fit_M4$summary.fitted.values$mean[(n_tr4 + 1):(n_tr4 + n_te4)]
  }, error = function(e) {
    message("M4 failed: ", conditionMessage(e))
    rep(NA_real_, nrow(test_sub))
  })
  store$M4 <- list(pred = m4, truth = truth_logit,
                   rmse = rmse_fun(m4, truth_logit),
                   mae  = mae_fun(m4,  truth_logit))
  #  Summary table
  comp <- bind_rows(lapply(store, function(r) {
    p <- r$pred
    data.frame(
      n_valid    = sum(is.finite(p)),
      rmse_logit = rmse_fun(p, truth_logit),
      mae_logit  = mae_fun(p,  truth_logit),
      rmse_prob  = rmse_fun(plogis(p), truth_prob),
      mae_prob   = mae_fun(plogis(p),  truth_prob))
  }))
  comp$model <- names(store)
  comp <- comp[, c("model", "n_valid", "rmse_logit", "mae_logit",
                   "rmse_prob", "mae_prob")]
  comp <- comp[order(comp$rmse_logit), ]
  rownames(comp) <- NULL
  
  cat("\n=== Model comparison (test year =", test_year, ") ===\n")
  print(comp, row.names = FALSE)
  
  invisible(list(
    store = store, summary = comp,
    val_year = val_year, test_year = test_year,
    test_cells = test_sub[, c("cell", "x", "y", "year")],
    truth_logit = truth_logit,
    selected_covs = selected_covs,
    gam_covs = gam_covs, gam_dropped = dropped_m8,
    weights_M2 = store$M2$weights))
}

# U5M 9-model comparison

u5m_cfg <- list(
  prefix         = "U5M",
  dat_fit        = dat_fit_u5m,
  mesh           = mesh_u5m,
  fit_M1         = fit_M1_u5m,
  year_index_all = year_index_u5m,
  selected_covs  = setdiff(frozen_covariates$covariate_lists$under5, "time"))
u5m_result <- run_model_comparison(u5m_cfg)
# NM 9-model comparison
nm_cfg <- list(
  prefix         = "NM",
  dat_fit        = dat_fit_nm,
  mesh           = mesh_nm,
  fit_M1         = fit_M1_nm,
  year_index_all = year_index_nm,
  selected_covs  = setdiff(frozen_covariates$covariate_lists$neonatal, "time"))
nm_result <- run_model_comparison(nm_cfg)

# PNM 9-model comparison
pnm_cfg <- list(
  prefix         = "PNM",
  dat_fit        = dat_fit_pnm,
  mesh           = mesh_pnm,
  fit_M1         = fit_M1_pnm,
  year_index_all = year_index_pnm,
  selected_covs  = setdiff(frozen_covariates$covariate_lists$post, "time"))
pnm_result <- run_model_comparison(pnm_cfg)

# 9-model comparison summary
for (nm in c("u5m_result","nm_result","pnm_result")) {
  if (!exists(nm)) { cat("[MISSING]", nm, "\n"); next }
  r <- get(nm)
  cat("\n===", toupper(nm), "— test year", r$test_year, "===\n")
  print(r$summary)
}

#======================================================
# Final prediction
# Fit M1 INLA-SPDE + AR(1) + target lag model.
#======================================================

## Neonatal

# packages, paths, settings, 14 covariates, extraction helpers

RUN_STAGE1    <- FALSE   # stage 1 is already done; TRUE only to regenerate it
prefix        <- "NM"
base_dir      <- file.path(getwd(), "mortality_outputs")
template_path <- file.path(base_dir, "template_5km.tif")
output_dir    <- file.path(base_dir, "SAE_neonatal_2000_2030")
raster_dir    <- file.path(output_dir, "model", "rasters")   # stage-1 rasters (no prefix)
forecast_dir  <- file.path(output_dir, "forecast")

stopifnot(exists("Final_dhs"), dir.exists(covariate_dir), file.exists(template_path))
for (d in c("validation", "model", "model/rasters", "forecast"))
  dir.create(file.path(output_dir, d), recursive = TRUE, showWarnings = FALSE)

# settings  

years      <- 2000:2024
n_years    <- length(years)
split_seed <- 123
posterior_seed <- 456
CrI_level  <- 0.95
CrI_probs  <- c((1 - CrI_level) / 2, 1 - (1 - CrI_level) / 2)
min_pixels_to_split     <- 10
n_posterior_draws_cv    <- 200
n_posterior_draws_final <- 500

outcome_col <- "neonatal"      # 0/1/NA in Final_dhs.rds

# the 14 covariates 
A <- function(stem) list(stem = stem, static = FALSE)
S <- function(stem) list(stem = stem, static = TRUE)
cov_spec <- list(
  dust   = A("ETH_DUST_%d_log1p_standardized"),
  pm25   = A("ETH_PM25_%d_log1p_standardized"),
  chirps = A("ETH_rainfall_annual_%d_sqrt_standardized"),
  ndvi   = A("ETH_NDVI_5km_%d_raw_standardized"),
  spi3   = A("ETH_SPI3_annual_%d_raw_standardized"),
  t2m    = A("ETH_2m_temperature_%d_standardized"),
  slope  = S("eth_slope_log1p_standardized"),
  built  = A(c("ETH_BUILT_%d_sqrt_standardized", "ETH_GHSL_BUILT_%d")),
  educ   = A("ETH_education_%d_log1p_standardized"),
  ntl    = A("ETH_ntl_%d_log1p_standardized"),
  san    = A("ETH_Wash_%d_log1p_standardized"),
  water  = A("ETH_water_%d_standardized"),
  hiv    = A("ETH_HIV_%d_log1p_standardized_capped"),
  TravelTimeHealthcare = S(c("ETH_TravelTimeHealthcare_2020_mean_standardized",
                             "ETH_TravelTimeHealthcare_2020_mean_log1p_standardized",
                             "ETH_TravelTimeHealthcare", "eth_TravelTimeHealthcare"))
)
cov_names   <- names(cov_spec)
stopifnot(length(cov_names) == 14)
fe_names    <- c("Intercept", cov_names)
static_vars <- names(Filter(function(s) isTRUE(s$static), cov_spec))
annual_vars <- setdiff(cov_names, static_vars)

# template + grid 
template     <- rast(template_path)
n_grid_cells <- ncell(template)
grid_cells   <- seq_len(n_grid_cells)
grid_xy      <- xyFromCell(template, grid_cells); colnames(grid_xy) <- c("x", "y")
# raster lookup + extraction 
all_cov_files <- list.files(covariate_dir, full.names = TRUE, recursive = FALSE)
find_cov_file <- function(variable, year_value = NA_integer_) {
  spec  <- cov_spec[[variable]]
  stems <- if (isTRUE(spec$static)) spec$stem else sprintf(spec$stem, year_value)
  bn <- basename(all_cov_files)
  for (s in stems) {
    hit <- all_cov_files[grepl(paste0("^", s, "\\.tif$"), bn)]
    if (!length(hit))                                   # layer names from 03 (no transform suffix)
      hit <- all_cov_files[grepl(paste0("^", sub("_(raw_|log1p_|sqrt_)?standardized.*$", "", s), "(_|\\.)"), bn)]
    if (!length(hit))
      hit <- all_cov_files[grepl(paste0("^", s), bn) & grepl("\\.tiff?$", bn, ignore.case = TRUE)]
    if (length(hit)) return(hit[1])
  }
  stop("Raster not found: ", variable, " ", year_value, " | tried: ", paste(stems, collapse = " | "))
}

static_cache <- new.env()
aligned_log  <- character(0)

get_cov_values <- function(variable, year_value) {
  spec <- cov_spec[[variable]]
  if (isTRUE(spec$static) && !is.null(static_cache[[variable]])) return(static_cache[[variable]])
  r <- rast(find_cov_file(variable, year_value))
  if (!compareGeom(template, r, stopOnError = FALSE)) {
    if (!(variable %in% aligned_log)) {
      message("Aligning '", variable, "' to the template")
      aligned_log <<- c(aligned_log, variable)
    }
    meth <- if (res(r)[1] < res(template)[1]) "average" else "bilinear"
    r <- project(r, template, method = meth)
    if (!compareGeom(template, r, stopOnError = FALSE))
      stop("Could not align ", variable, " ", year_value, " to the template")
  }
  v <- values(r, mat = FALSE); if (is.matrix(v)) v <- v[, 1]
  rm(r)
  if (isTRUE(spec$static)) static_cache[[variable]] <- v
  v
}

forecast_years <- 2025:2030
all_years      <- c(years, forecast_years)
# forecast years: a missing annual raster is held at its 2024 value (logged below)
extract_covariates_year <- function(year_value, cells) {
  cells <- unique(as.integer(cells))
  out <- data.frame(cell = cells)
  for (v in cov_names) {
    vals <- tryCatch(get_cov_values(v, year_value),
                     error = function(e) {
                       if (year_value > max(years) && !isTRUE(cov_spec[[v]]$static))
                         get_cov_values(v, max(years)) else stop(e)
                     })
    out[[v]] <- vals[cells]
  }
  stopifnot(nrow(out) == length(cells), identical(out$cell, cells))
  out
}

find_latent_name <- function(base_name, all_names) {
  hits <- grep(paste0("^", base_name, "($|:[0-9]+$|\\.[0-9]+$)"), all_names, value = TRUE)
  if (!length(hits)) NA_character_ else hits[1]
}

make_selection <- function(fe_names, n_field, extra = list())
  c(setNames(rep(list(1), length(fe_names)), fe_names), list(field = 1:n_field), extra)

extract_draws <- function(post, fe_names, n_field) {
  lat <- rownames(post[[1]]$latent)
  fe_match <- vapply(fe_names, find_latent_name, character(1), all_names = lat)
  if (anyNA(fe_match)) stop("Unmatched fixed effects: ", paste(fe_names[is.na(fe_match)], collapse = ", "))
  fe <- sapply(post, function(p) as.numeric(p$latent[fe_match, 1]))
  rownames(fe) <- fe_names
  field_rows <- grep("^field(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$", lat)
  if (length(field_rows) != n_field) stop("Unexpected number of field nodes: ", length(field_rows))
  fm <- sapply(post, function(p) as.numeric(p$latent[field_rows, 1]))
  list(fe = fe, field = fm, lat = lat)
}

pardiso_ok <- FALSE

# raster check: historical must exist; forecast gaps are logged 
chk_hist <- rbind(
  expand.grid(variable = annual_vars, year = years, stringsAsFactors = FALSE),
  data.frame(variable = static_vars, year = years[1], stringsAsFactors = FALSE))
chk_hist$path <- mapply(function(v, y) tryCatch(find_cov_file(v, y), error = function(e) NA_character_),
                        chk_hist$variable, chk_hist$year, USE.NAMES = FALSE)
if (anyNA(chk_hist$path)) {
  print(chk_hist[is.na(chk_hist$path), c("variable", "year")])
  stop(sum(is.na(chk_hist$path)), " historical covariate rasters are missing (listed above).")
}
cat("All", nrow(chk_hist), "historical covariate rasters found\n")

forecast_cov_log <- expand.grid(variable = annual_vars, year = forecast_years, stringsAsFactors = FALSE)
forecast_cov_log$source <- mapply(function(v, y)
  if (is.na(tryCatch(find_cov_file(v, y), error = function(e) NA_character_))) "held_2024" else "raster",
  forecast_cov_log$variable, forecast_cov_log$year)
forecast_cov_log <- forecast_cov_log[, c("year", "variable", "source")]
print(table(forecast_cov_log$variable, forecast_cov_log$source))
cat("Setup OK | covariates:", length(cov_names), "\n")

#  STAGE 1: DHS -> PIXEL x YEAR BINOMIAL DATA   (skipped when RUN_STAGE1 = FALSE)
DHS_data <- Final_dhs
stopifnot(outcome_col %in% names(DHS_data))
DHS_data <- DHS_data[, c("longnum", "latnum", "year", outcome_col)]
names(DHS_data)[names(DHS_data) == outcome_col] <- "nm"

n_all <- nrow(DHS_data)
DHS_data <- DHS_data %>%
  mutate(longnum = as.numeric(longnum), latnum = as.numeric(latnum),
         year = as.integer(year), nm = as.numeric(nm)) %>%
  filter(!is.na(nm), year %in% years, is.finite(longnum), is.finite(latnum),
         longnum >= -180, longnum <= 180, latnum >= -90, latnum <= 90)
cat("Removed", n_all - nrow(DHS_data), "rows; kept", nrow(DHS_data), "\n")
print(table(DHS_data$nm, useNA = "ifany"))
if (any(!DHS_data$nm %in% c(0, 1))) stop("Outcome must be coded 0/1.")

DHS_sf <- st_transform(st_as_sf(DHS_data, coords = c("longnum", "latnum"), crs = 4326, remove = FALSE),
                       crs(template))
DHS_data$cell <- cellFromXY(template, crds(vect(DHS_sf)))
DHS_data <- DHS_data %>%
  left_join(data.frame(cell = grid_cells, x = grid_xy[, 1], y = grid_xy[, 2]), by = "cell")
n0 <- nrow(DHS_data)
DHS_data <- DHS_data %>% filter(!is.na(cell), !is.na(x), !is.na(y))
cat("Dropped", n0 - nrow(DHS_data), "observations outside the template; kept", nrow(DHS_data), "\n")

dhs_pix <- DHS_data %>%
  group_by(cell, x, y, year) %>%
  summarise(births = sum(!is.na(nm)), deaths = sum(nm, na.rm = TRUE), .groups = "drop") %>%
  filter(births > 0)
stopifnot(!any(dhs_pix$deaths > dhs_pix$births))
cat("Measured pixel-years:", nrow(dhs_pix), "| unique pixels:", n_distinct(dhs_pix$cell), "\n")
# same-year covariates for measured pixels
dhs_cov <- bind_rows(lapply(years, function(yr) {
  cells_yr <- unique(dhs_pix$cell[dhs_pix$year == yr]); if (!length(cells_yr)) return(NULL)
  tmp <- extract_covariates_year(yr, cells_yr); tmp$year <- yr; tmp
}))
stopifnot(nrow(dhs_cov) == nrow(dhs_pix), !anyDuplicated(dhs_cov[, c("cell", "year")]))
dhs_pix_cov <- dhs_pix %>% left_join(dhs_cov, by = c("cell", "year"))
stopifnot(nrow(dhs_pix_cov) == nrow(dhs_pix),
          sum(dhs_pix_cov$births) == sum(dhs_pix$births),
          sum(dhs_pix_cov$deaths) == sum(dhs_pix$deaths))
print(sapply(dhs_pix_cov[, cov_names], function(x) sum(!is.finite(x))))

n_before <- nrow(dhs_pix_cov)
dhs_pix_cov <- dhs_pix_cov[complete.cases(dhs_pix_cov[, c("births", "deaths", cov_names)]), ]
cat("Dropped", n_before - nrow(dhs_pix_cov), "pixel-years with a missing covariate; remaining", nrow(dhs_pix_cov), "\n")
if ((n_before - nrow(dhs_pix_cov)) / n_before > 0.05) warning("More than 5% of pixel-years dropped.")

dhs_pix_cov$Intercept  <- 1
year_index <- setNames(seq_along(years), years)
dhs_pix_cov$year_index <- unname(year_index[as.character(dhs_pix_cov$year)])
stopifnot(!anyNA(dhs_pix_cov$year_index))

# STAGE 1: MESH, SPDE, FORMULA, 80/20 SPLIT

mesh <- inla.mesh.2d(loc = as.matrix(distinct(dhs_pix_cov[, c("x", "y")])),
                     max.edge = c(40000, 150000), cutoff = 10000, offset = c(15000, 40000))
cat("Mesh vertices:", mesh$n, "\n")
spde <- inla.spde2.pcmatern(mesh = mesh, alpha = 2, prior.range = c(50000, 0.5), prior.sigma = c(1, 0.5))
stopifnot(mesh$n == spde$n.spde)
n_field <- spde$n.spde * n_years
cat("Latent field nodes:", n_field, "\n")
if (n_field > 150000 && !pardiso_ok) stop("Latent field too large without PARDISO: coarsen the mesh.")
field_index <- inla.spde.make.index("field", n.spde = spde$n.spde, n.group = n_years)

form_final <- as.formula(paste(
  "Y ~ -1 + Intercept +", paste(cov_names, collapse = " + "),
  "+ f(field, model = spde, group = field.group, control.group = list(model = 'ar1'))"))

set.seed(split_seed)
dhs_cv <- dhs_pix_cov %>% mutate(split = "train")
for (yr in years) {
  idx <- which(dhs_cv$year == yr)
  if (length(idx) < min_pixels_to_split) next
  dhs_cv$split[sample(idx, max(1, ceiling(0.20 * length(idx))))] <- "test"
}
dhs_train <- filter(dhs_cv, split == "train"); dhs_test <- filter(dhs_cv, split == "test")
cat("Train:", nrow(dhs_train), "| Test:", nrow(dhs_test), "\n")

make_stack <- function(d, tag) {
  A_m <- inla.spde.make.A(mesh, loc = as.matrix(d[, c("x", "y")]), group = d$year_index, n.group = n_years)
  inla.stack(data = list(Y = d$deaths, Ntrials = d$births), A = list(A_m, 1),
             effects = list(field_index, d[, c("Intercept", cov_names), drop = FALSE]), tag = tag)
}
#  STAGE 1: VALIDATION MODEL (80% train) + HOLD-OUT METRICS
stack_train <- make_stack(dhs_train, "train")
fit_cv <- tryCatch(
  inla(form_final, family = "binomial",
       Ntrials = inla.stack.data(stack_train)$Ntrials, data = inla.stack.data(stack_train),
       control.predictor = list(A = inla.stack.A(stack_train), compute = FALSE, link = 1),
       control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE, config = TRUE),
       verbose = TRUE, keep = TRUE, num.threads = "4:1"),
  error = function(e) { cat("inla() FAILED:", conditionMessage(e), "\n"); NULL })
if (is.null(fit_cv)) stop("Validation model fit failed.")
if (!is.null(fit_cv$mode$mode.status) && fit_cv$mode$mode.status != 0)
  warning("Validation mode.status = ", fit_cv$mode$mode.status)
saveRDS(fit_cv, file.path(output_dir, "validation", paste0(prefix, "_validation_model.rds")), compress = "gzip")

set.seed(posterior_seed)
post_cv <- inla.posterior.sample(n_posterior_draws_cv, fit_cv, selection = make_selection(fe_names, n_field))
dr_cv <- extract_draws(post_cv, fe_names, n_field)
rm(post_cv); invisible(gc(verbose = FALSE))

cv_results <- bind_rows(lapply(years, function(yr) {
  sub <- dhs_test %>% filter(year == yr)
  if (!nrow(sub)) return(NULL)
  A_t <- inla.spde.make.A(mesh, loc = as.matrix(sub[, c("x", "y")]),
                          group = rep(year_index[[as.character(yr)]], nrow(sub)), n.group = n_years)
  rate <- plogis(as.matrix(sub[, fe_names]) %*% dr_cv$fe + as.matrix(A_t %*% dr_cv$field))
  obs  <- sub$deaths / sub$births
  lo <- apply(rate, 1, quantile, CrI_probs[1]); hi <- apply(rate, 1, quantile, CrI_probs[2])
  bm <- matrix(sub$births, nrow(sub), ncol(rate))
  pr <- matrix(rbinom(length(rate), size = bm, prob = rate), nrow(sub)) / bm
  plo <- apply(pr, 1, quantile, CrI_probs[1]); phi <- apply(pr, 1, quantile, CrI_probs[2])
  data.frame(cell = sub$cell, year = yr, births = sub$births, deaths = sub$deaths,
             observed_rate = obs, predicted_rate = apply(rate, 1, median),
             lower95 = lo, upper95 = hi, covered = obs >= lo & obs <= hi,
             pred_lower95 = plo, pred_upper95 = phi, pp_covered = obs >= plo & obs <= phi)
}))
stopifnot(nrow(cv_results) == nrow(dhs_test))

wm <- function(v, w) weighted.mean(v, w, na.rm = TRUE)
metrics <- function(d) data.frame(
  n = nrow(d),
  RMSE = sqrt(mean((d$observed_rate - d$predicted_rate)^2)),
  MAE  = mean(abs(d$observed_rate - d$predicted_rate)),
  RMSE_weighted = sqrt(wm((d$observed_rate - d$predicted_rate)^2, d$births)),
  MAE_weighted  = wm(abs(d$observed_rate - d$predicted_rate), d$births),
  correlation = if (nrow(d) > 2 && sd(d$observed_rate) > 0) cor(d$observed_rate, d$predicted_rate) else NA_real_,
  bias = mean(d$predicted_rate - d$observed_rate),
  bias_weighted = wm(d$predicted_rate - d$observed_rate, d$births),
  CrI_coverage_95 = mean(d$covered), predictive_coverage_95 = mean(d$pp_covered))

cv_metrics_overall <- metrics(cv_results)
cv_metrics_by_year <- cv_results %>% group_by(year) %>% group_modify(~ metrics(.x)) %>% ungroup() %>%
  mutate(reliable = n >= 5)
coverage_overall <- data.frame(n = nrow(cv_results), nominal = CrI_level,
                               rate_CrI_coverage = mean(cv_results$covered),
                               predictive_coverage = mean(cv_results$pp_covered))
print(cv_metrics_overall); print(cv_metrics_by_year)

vd <- file.path(output_dir, "validation")
write.csv(cv_results, file.path(vd, paste0(prefix, "_cv_results_pixel_level.csv")), row.names = FALSE)
write.csv(cv_metrics_overall, file.path(vd, paste0(prefix, "_cv_metrics_overall.csv")), row.names = FALSE)
write.csv(cv_metrics_by_year, file.path(vd, paste0(prefix, "_cv_metrics_by_year.csv")), row.names = FALSE)
write.csv(coverage_overall, file.path(vd, paste0(prefix, "_cv_coverage_overall.csv")), row.names = FALSE)
write.csv(cbind(parameter = rownames(fit_cv$summary.hyperpar), fit_cv$summary.hyperpar),
          file.path(vd, paste0(prefix, "_cv_hyperparameters.csv")), row.names = FALSE)
write.csv(data.frame(WAIC = fit_cv$waic$waic, DIC = fit_cv$dic$dic),
          file.path(vd, paste0(prefix, "_cv_information_criteria.csv")), row.names = FALSE)
rm(dr_cv, fit_cv, stack_train); invisible(gc(verbose = FALSE))
# STAGE 1: FINAL MODEL (100%) + FIXED EFFECTS + ALL-PIXEL PREDICTION + RASTERS
stack_final <- make_stack(dhs_pix_cov, "final")
fit_final <- tryCatch(
  inla(form_final, family = "binomial",
       Ntrials = inla.stack.data(stack_final)$Ntrials, data = inla.stack.data(stack_final),
       control.predictor = list(A = inla.stack.A(stack_final), compute = TRUE, link = 1),
       control.compute = list(dic = TRUE, waic = TRUE, config = TRUE),
       verbose = TRUE, keep = TRUE, num.threads = "4:1"),
  error = function(e) { cat("inla() FAILED (final):", conditionMessage(e), "\n"); NULL })
if (is.null(fit_final)) stop("Final model fit failed.")
if (!is.null(fit_final$mode$mode.status) && fit_final$mode$mode.status != 0)
  warning("Final mode.status = ", fit_final$mode$mode.status)
if (any(!is.finite(fit_final$summary.fixed$mean))) stop("Non-finite final fixed effects.")

md <- file.path(output_dir, "model")
write.csv(cbind(parameter = rownames(fit_final$summary.hyperpar), fit_final$summary.hyperpar),
          file.path(md, paste0(prefix, "_final_hyperparameters.csv")), row.names = FALSE)
write.csv(data.frame(WAIC = fit_final$waic$waic, DIC = fit_final$dic$dic),
          file.path(md, paste0(prefix, "_final_information_criteria.csv")), row.names = FALSE)

set.seed(posterior_seed)
post_f <- inla.posterior.sample(n_posterior_draws_final, fit_final, selection = make_selection(fe_names, n_field))
dr <- extract_draws(post_f, fe_names, n_field)
rm(post_f); invisible(gc(verbose = FALSE))

sf_tab <- fit_final$summary.fixed
sf_tab <- sf_tab[match(vapply(fe_names, find_latent_name, character(1), all_names = rownames(sf_tab)),
                       rownames(sf_tab)), , drop = FALSE]
bmed <- apply(dr$fe, 1, median)
blo  <- apply(dr$fe, 1, quantile, 0.025); bhi <- apply(dr$fe, 1, quantile, 0.975)
fixed_final <- data.frame(term = fe_names, beta_mean = sf_tab$mean, beta_median = bmed, beta_sd = sf_tab$sd,
                          beta_lower95 = blo, beta_upper95 = bhi,
                          OR_median = exp(bmed), OR_lower95 = exp(blo), OR_upper95 = exp(bhi),
                          P_beta_gt_0 = rowMeans(dr$fe > 0), row.names = NULL)
fixed_final$P_beta_lt_0 <- 1 - fixed_final$P_beta_gt_0
fixed_final$direction <- ifelse(fixed_final$P_beta_gt_0 > 0.975, "Positive",
                                ifelse(fixed_final$P_beta_lt_0 > 0.975, "Negative", "Inconclusive"))
print(fixed_final, row.names = FALSE)
write.csv(fixed_final, file.path(md, paste0(prefix, "_final_fixed_effects.csv")), row.names = FALSE)

predict_all_pixels_year <- function(yr) {
  cat("Predicting", yr, "\n")
  pd <- extract_covariates_year(yr, grid_cells); pd$Intercept <- 1
  X <- as.matrix(pd[, fe_names]); good <- complete.cases(X)
  A_g <- inla.spde.make.A(mesh, loc = grid_xy[good, , drop = FALSE],
                          group = rep(year_index[[as.character(yr)]], sum(good)), n.group = n_years)
  R <- plogis(X[good, , drop = FALSE] %*% dr$fe + as.matrix(A_g %*% dr$field))
  out <- data.frame(cell = grid_cells, year = yr, x = grid_xy[, 1], y = grid_xy[, 2],
                    predicted_rate = NA_real_, lower95 = NA_real_, upper95 = NA_real_, posterior_sd = NA_real_)
  out$predicted_rate[good] <- apply(R, 1, median)
  out$lower95[good] <- apply(R, 1, quantile, CrI_probs[1])
  out$upper95[good] <- apply(R, 1, quantile, CrI_probs[2])
  out$posterior_sd[good] <- apply(R, 1, sd)
  rm(R, A_g, X, pd); invisible(gc(verbose = FALSE))
  out
}
final_predictions <- bind_rows(lapply(years, predict_all_pixels_year)) %>%
  left_join(dhs_pix %>% mutate(observed_rate = deaths / births) %>%
              select(cell, year, births, deaths, observed_rate), by = c("cell", "year"))
final_predictions$raster_cell <- final_predictions$cell
write.csv(final_predictions, gzfile(file.path(md, paste0(prefix, "_model_predictions_2000_2024.csv.gz"))),
          row.names = FALSE)

# stage-1 rasters: UNPREFIXED names (stage 2 writes NM_rate_*.tif, so it never overwrites its input)
successful_years <- sort(unique(final_predictions$year[!is.na(final_predictions$predicted_rate)]))
stat_cols <- c(median = "predicted_rate", lower95 = "lower95", upper95 = "upper95", sd = "posterior_sd")
for (yr in successful_years) {
  d <- final_predictions[final_predictions$year == yr & !is.na(final_predictions$predicted_rate), ]
  for (nm in names(stat_cols)) {
    r <- rast(template, nlyrs = 1); values(r) <- NA_real_
    r[d$cell] <- d[[stat_cols[[nm]]]]
    names(r) <- paste0("rate_", nm, "_", yr)
    writeRaster(r, file.path(raster_dir, paste0("rate_", nm, "_", yr, ".tif")), overwrite = TRUE)
  }
}
annual_summary <- final_predictions %>% group_by(year) %>%
  summarise(n_pixels = sum(!is.na(predicted_rate)), mean_rate = mean(predicted_rate, na.rm = TRUE),
            median_rate = median(predicted_rate, na.rm = TRUE),
            p10 = quantile(predicted_rate, 0.1, na.rm = TRUE), p90 = quantile(predicted_rate, 0.9, na.rm = TRUE),
            mean_lower = mean(lower95, na.rm = TRUE), mean_upper = mean(upper95, na.rm = TRUE), .groups = "drop")
write.csv(annual_summary, file.path(md, paste0(prefix, "_annual_summary_2000_2024.csv")), row.names = FALSE)
print(annual_summary)
saveRDS(list(years = years, cov_names = cov_names, mesh = mesh, spde = spde, year_index = year_index,
             formula = form_final, validation = cv_metrics_overall, validation_by_year = cv_metrics_by_year,
             coverage = coverage_overall, fixed_effects = fixed_final, annual_summary = annual_summary),
        file.path(md, paste0(prefix, "_SAE_objects.rds")), compress = "xz")
writeLines(capture.output(sessionInfo()), file.path(output_dir, paste0(prefix, "_sessionInfo.txt")))
rm(dr, fit_final, stack_final); invisible(gc(verbose = FALSE))
cat("\nSTAGE 1 COMPLETE | Outputs:", output_dir, "\n")

#  STAGE 2 SETUP + FIT (or LOAD saved fit).  Run chunk 0 first.
#    Gaussian on logit(stage-1 median), known precision,
#    static SPDE + RW2 year + SPDE x AR(1), 14 covariates.
#    REFIT <- FALSE loads NM_forecast_fit.rds (about 17 h to refit).

REFIT <- FALSE
historical_raster_dir <- raster_dir
historical_years <- 2000:2024
years_all       <- 2000:2030
n_years_all     <- length(years_all)
year_index_all  <- setNames(seq_along(years_all), years_all)
dir.create(forecast_dir, recursive = TRUE, showWarnings = FALSE)

load_hist_year <- function(yr) {
  rd <- function(stat) {
    f <- file.path(historical_raster_dir, sprintf("rate_%s_%d.tif", stat, yr))
    if (!file.exists(f)) return(NULL)
    r <- rast(f); stopifnot(compareGeom(template, r, stopOnError = FALSE))
    v <- values(r, mat = FALSE); if (is.matrix(v)) v <- v[, 1]; v
  }
  med <- rd("median"); if (is.null(med)) stop("Missing stage-1 median raster for ", yr)
  sdv <- rd("sd")
  if (is.null(sdv)) {
    lo <- rd("lower95"); hi <- rd("upper95")
    if (is.null(lo) || is.null(hi)) stop("No SD source for ", yr)
    sdv <- pmax((hi - lo) / (2 * 1.96), 1e-6)
  }
  data.frame(cell = grid_cells, year = yr, median_rate = med, sd_rate = sdv)
}

hist_all <- bind_rows(lapply(historical_years, load_hist_year)) %>%
  filter(!is.na(median_rate), median_rate > 1e-6, median_rate < 1 - 1e-6, !is.na(sd_rate), sd_rate > 0) %>%
  mutate(logit_rate = qlogis(median_rate),
         sd_logit   = sd_rate / (median_rate * (1 - median_rate)),
         precision  = 1 / sd_logit^2) %>%
  filter(is.finite(logit_rate), is.finite(precision), precision > 0)

hist_cov <- bind_rows(lapply(historical_years, function(yr) {
  cells_yr <- unique(hist_all$cell[hist_all$year == yr]); if (!length(cells_yr)) return(NULL)
  tmp <- extract_covariates_year(yr, cells_yr); tmp$year <- yr; tmp
}))

dat_pre <- hist_all %>% left_join(hist_cov, by = c("cell", "year"))
cat("Rows before covariate filter:", nrow(dat_pre), "\nNA per covariate:\n")
print(colSums(is.na(dat_pre[, cov_names])))
dat_fit <- dat_pre %>% filter(complete.cases(.[, cov_names])) %>% mutate(Intercept = 1)
rm(dat_pre)
xy_match <- grid_xy[match(dat_fit$cell, grid_cells), , drop = FALSE]
dat_fit$x <- xy_match[, 1]; dat_fit$y <- xy_match[, 2]
dat_fit$year_id <- unname(year_index_all[as.character(dat_fit$year)])
cat("Fitting pixel-years:", nrow(dat_fit), "| unique pixels:", n_distinct(dat_fit$cell), "\n")  # earlier run: 1062950 | 42518

mesh <- fmesher::fm_mesh_2d_inla(
  loc = as.matrix(dat_fit %>% select(x, y) %>% distinct()),
  max.edge = c(50000, 200000), cutoff = 25000, offset = c(15000, 60000))
cat("Mesh nodes:", mesh$n, "\n")                                                              # earlier run: 2148
spde <- inla.spde2.pcmatern(mesh = mesh, alpha = 2, prior.range = c(50000, 0.5), prior.sigma = c(1, 0.5))
n_sp         <- spde$n.spde
field_index  <- inla.spde.make.index("field",  n.spde = n_sp, n.group = n_years_all)
static_index <- inla.spde.make.index("static", n.spde = n_sp)

form_fc <- as.formula(paste(
  "Y ~ -1 + Intercept +", paste(cov_names, collapse = " + "),
  "+ f(static, model = spde)",
  "+ f(year_id, model = 'rw2', values = 1:", n_years_all,
  ", constr = TRUE, scale.model = TRUE,",
  "  hyper = list(prec = list(prior = 'pc.prec', param = c(1, 0.01))))",
  "+ f(field, model = spde, group = field.group, ngroup =", n_years_all, ",",
  "  control.group = list(model = 'ar1'))"))

fit_path <- file.path(forecast_dir, paste0(prefix, "_forecast_fit.rds"))
if (!REFIT && file.exists(fit_path)) {
  fit <- readRDS(fit_path)
  stopifnot(nrow(fit$summary.random$static) == n_sp, nrow(fit$summary.random$field) == n_sp * n_years_all,
            all(cov_names %in% rownames(fit$summary.fixed)))
  cat("Saved fit loaded and consistent with the rebuilt mesh and 14 covariates.\n")
} else {
  A_field  <- inla.spde.make.A(mesh, loc = as.matrix(dat_fit[, c("x", "y")]),
                               group = dat_fit$year_id, n.group = n_years_all)
  A_static <- inla.spde.make.A(mesh, loc = as.matrix(dat_fit[, c("x", "y")]))
  dat_fit$Y <- dat_fit$logit_rate
  stk <- inla.stack(data = list(Y = dat_fit$Y), A = list(A_field, A_static, 1),
                    effects = list(field_index, static_index,
                                   dat_fit[, c("Intercept", cov_names, "year_id"), drop = FALSE]), tag = "fit")
  inla.setOption(blas.num.threads = 1)
  fit <- inla(form_fc, family = "gaussian", scale = dat_fit$precision,
              data = inla.stack.data(stk),
              control.predictor = list(A = inla.stack.A(stk), compute = FALSE, link = 1),
              control.compute = list(config = TRUE, save.memory = TRUE),
              control.inla = list(strategy = "gaussian", int.strategy = "eb"),
              verbose = TRUE, num.threads = "2:1", safe = FALSE)
  if (!is.null(fit$mode$mode.status) && fit$mode$mode.status != 0)
    warning("mode.status = ", fit$mode$mode.status)
  saveRDS(fit, fit_path, compress = "xz")
  write.csv(cbind(parameter = rownames(fit$summary.hyperpar), fit$summary.hyperpar),
            file.path(forecast_dir, paste0(prefix, "_forecast_hyperparameters.csv")), row.names = FALSE)
  rm(A_field, A_static, stk); invisible(gc(verbose = FALSE))
}
print(fit$summary.hyperpar)
print(fit$summary.fixed[, c("mean", "sd", "0.025quant", "0.975quant")])
#  POSTERIOR SAMPLING + PREDICTION 2000-2030 (no re-fitting)
## SDG 3.2.2 neonatal target: 12 per 1,000
ref_threshold <- 0.012
n_draws       <- 500
post_seed     <- 456
ras_dir       <- historical_raster_dir

selection <- make_selection(fe_names, n_sp * n_years_all,
                            extra = list(static = 1:n_sp, year_id = 1:n_years_all))
set.seed(post_seed)
post <- inla.posterior.sample(n_draws, fit, selection = selection)
lat_names <- rownames(post[[1]]$latent)

fe_match <- vapply(fe_names, find_latent_name, character(1), all_names = lat_names)
if (anyNA(fe_match)) stop("Unmatched fixed effects: ", paste(fe_names[is.na(fe_match)], collapse = ", "))
fe_draws <- sapply(post, function(p) p$latent[fe_match, 1]); rownames(fe_draws) <- fe_names
print(round(cbind(mean = rowMeans(fe_draws), sd = apply(fe_draws, 1, sd)), 4))
field_rows  <- grep("^field(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$",   lat_names)
static_rows <- grep("^static(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$",  lat_names)
ye_rows     <- grep("^year_id(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$", lat_names)
stopifnot(length(field_rows) == n_sp * n_years_all, length(static_rows) == n_sp,
          length(ye_rows) == n_years_all)

static_draws <- vapply(post, function(d) as.numeric(d$latent[static_rows, 1]), numeric(n_sp))
ye_draws     <- t(vapply(post, function(d) as.numeric(d$latent[ye_rows, 1]), numeric(n_years_all)))

rate_draws_for <- function(X, xy, yr_idx) {
  yr_idx <- as.integer(yr_idx)
  A   <- inla.spde.make.A(mesh, loc = as.matrix(xy))
  blk <- field_rows[((yr_idx - 1) * n_sp + 1):(yr_idx * n_sp)]
  Fm  <- vapply(post, function(d) as.numeric(d$latent[blk, 1]), numeric(n_sp))
  eta <- X %*% fe_draws + as.matrix(A %*% Fm) + as.matrix(A %*% static_draws)
  eta <- eta + rep(ye_draws[, yr_idx], each = nrow(X))
  plogis(eta)
}
summ <- function(R) {
  q <- t(apply(R, 1, quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE))
  data.frame(mean = rowMeans(R, na.rm = TRUE), median = q[, 2], lower95 = q[, 1], upper95 = q[, 3],
             sd = apply(R, 1, sd, na.rm = TRUE))
}

predict_year <- function(yr) {
  cat("Predicting", yr, "\n")
  pd <- extract_covariates_year(yr, grid_cells); pd$Intercept <- 1
  X <- as.matrix(pd[, fe_names]); good <- complete.cases(X)
  Rg  <- rate_draws_for(X[good, , drop = FALSE], grid_xy[good, , drop = FALSE], year_index_all[as.character(yr)])
  s_g <- summ(Rg); s_g$p_below <- rowMeans(Rg <= ref_threshold, na.rm = TRUE)
  s <- as.data.frame(matrix(NA_real_, nrow(X), ncol(s_g), dimnames = list(NULL, names(s_g))))
  s[good, ] <- s_g
  list(px = cbind(cell = pd$cell, year = yr, s), nat = colMeans(Rg, na.rm = TRUE))
}

res <- lapply(years_all, predict_year)
px  <- bind_rows(lapply(res, `[[`, "px"))
px$type <- ifelse(px$year > 2024, "forecast", "estimate")
write.csv(forecast_cov_log, file.path(forecast_dir, paste0(prefix, "_forecast_covariate_source.csv")), row.names = FALSE)
print(table(forecast_cov_log$source))

write.csv(px, gzfile(file.path(forecast_dir, paste0(prefix, "_pixel_estimates_2000_2030_forecast.csv.gz"))), row.names = FALSE)
nat <- do.call(rbind, lapply(res, `[[`, "nat"))
nat_tbl <- data.frame(year = years_all, type = ifelse(years_all > 2024, "forecast", "estimate"),
                      mean_per1000 = 1000 * rowMeans(nat),
                      lower95_per1000 = 1000 * apply(nat, 1, quantile, 0.025),
                      upper95_per1000 = 1000 * apply(nat, 1, quantile, 0.975))
write.csv(nat_tbl, file.path(forecast_dir, paste0(prefix, "_national_summary_forecast.csv")), row.names = FALSE)
write.csv(px %>% filter(year %in% 2025:2030),
          gzfile(file.path(forecast_dir, paste0(prefix, "_forecast_2025_2030_forecast.csv.gz"))), row.names = FALSE)
print(nat_tbl)

for (stat_col in c("median", "lower95", "upper95", "sd")) {
  lyr <- lapply(years_all, function(yr) {
    r <- rast(template, nlyrs = 1); values(r) <- px[[stat_col]][px$year == yr]
    names(r) <- sprintf("%s_rate_%s_%d", prefix, stat_col, yr)
    writeRaster(r, file.path(ras_dir, paste0(names(r), ".tif")), overwrite = TRUE); r
  })
  writeRaster(rast(lyr), file.path(ras_dir, sprintf("%s_rate_%s_2000_2030.tif", prefix, stat_col)), overwrite = TRUE)
}
cat("\nDone. Tables:", forecast_dir, "| Rasters:", ras_dir, "\n")

#  BACKUP OF STAGE-2 OBJECTS
backup_dir <- file.path(forecast_dir, "backup_first_stage")
dir.create(backup_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(exists("px"), exists("post"), exists("dat_fit"), exists("mesh"))

saveRDS(dat_fit,  file.path(backup_dir, "dat_fit_first_stage.rds"))
saveRDS(mesh,     file.path(backup_dir, "mesh.rds"))
saveRDS(hist_all, file.path(backup_dir, "hist_all.rds"))
saveRDS(px,       file.path(backup_dir, "px_pixel_estimates.rds"))
saveRDS(nat,      file.path(backup_dir, "nat_draws_unweighted.rds"))
saveRDS(list(grid_cells = grid_cells, grid_xy = grid_xy, cov_names = cov_names,
             year_index_all = year_index_all, years_all = years_all, n_sp = n_sp,
             n_years_all = n_years_all, field_rows = field_rows, static_rows = static_rows,
             ye_rows = ye_rows, sdg_target = ref_threshold, n_draws = n_draws, post_seed = post_seed),
        file.path(backup_dir, "model_index_objects.rds"))
saveRDS(post, file.path(backup_dir, "post_500_draws.rds"), compress = "xz")
writeLines(capture.output(sessionInfo()), file.path(backup_dir, "sessionInfo.txt"))
writeLines(c(paste("INLA version:", as.character(packageVersion("INLA"))), paste("R:", R.version.string),
             paste("Seed:", post_seed), paste("n_draws:", n_draws), paste("threshold:", ref_threshold),
             paste("mesh nodes:", mesh$n), paste("covariates:", paste(cov_names, collapse = ", ")),
             paste("Saved:", Sys.time())), file.path(backup_dir, "run_info.txt"))
chk <- readRDS(file.path(backup_dir, "dat_fit_first_stage.rds"))
stopifnot(nrow(chk) == nrow(dat_fit), identical(names(chk), names(dat_fit)))
stopifnot(readRDS(file.path(backup_dir, "mesh.rds"))$n == mesh$n)
list.files(backup_dir)
#  VALIDATION + RELEASE PIPELINE (NM, 14 covariates, 2000-2030 model)
# Run in a FRESH R session AFTER chunks 8 and 9.
suppressPackageStartupMessages({ library(INLA); library(terra); library(sf); library(dplyr); library(tidyr) })
inla.setOption(blas.num.threads = 1L)
inla.setOption(num.threads      = "1:1")

prefix              <- "NM"
diag_verbose        <- FALSE
copy_fit_to_release <- TRUE

base_dir              <- file.path(getwd(), "mortality_outputs")
template_path         <- file.path(base_dir, "template_5km.tif")
output_dir            <- file.path(base_dir, "SAE_neonatal_2000_2030")
historical_raster_dir <- file.path(output_dir, "model", "rasters")
forecast_dir          <- file.path(output_dir, "forecast")
backup_dir            <- file.path(forecast_dir, "backup_first_stage")
release_dir           <- file.path(forecast_dir, "FINAL_RELEASE")
val_dir               <- file.path(release_dir, "05_validation")
cv_cache              <- file.path(base_dir, "covariate", "RESAM_metadata", "cv_cache", paste0(prefix, "_v2"))

need <- c(file.path(backup_dir, c("dat_fit_first_stage.rds", "mesh.rds", "px_pixel_estimates.rds",
                                  "model_index_objects.rds")),
          file.path(forecast_dir, paste0(prefix, "_forecast_fit.rds")), template_path)
miss <- need[!file.exists(need)]
if (length(miss)) stop("Missing saved files:\n", paste(miss, collapse = "\n"))

release_dirs <- file.path(release_dir, c(
  "01_rasters", "01_rasters/p_below", paste0("01_rasters/", prefix, "_2000_2030"),
  "02_tables", "03_metadata", "04_model", "05_validation", "05_validation/cv_loyo",
  "05_validation/cv_kfold", "05_validation/cv_random_split", "05_validation/calibration",
  "05_validation/coefficient_stability", "05_validation/sensitivity", "05_validation/region_agreement",
  "06_reproducibility", "07_documentation"))
for (d in c(release_dir, release_dirs, cv_cache)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

dat_fit <- readRDS(file.path(backup_dir, "dat_fit_first_stage.rds"))
mesh    <- readRDS(file.path(backup_dir, "mesh.rds"))
px      <- readRDS(file.path(backup_dir, "px_pixel_estimates.rds"))
idx_obj <- readRDS(file.path(backup_dir, "model_index_objects.rds"))
list2env(idx_obj, envir = globalenv())      # cov_names, years_all, n_sp, sdg_target, ...
stopifnot(exists("sdg_target"), length(cov_names) == 14)

fit <- readRDS(file.path(forecast_dir, paste0(prefix, "_forecast_fit.rds")))
theta_main      <- fit$mode$theta
fit_mode_status <- fit$mode$mode.status
stopifnot(length(theta_main) == 7, nrow(fit$summary.random$static) == n_sp, mesh$n == n_sp,
          all(cov_names %in% rownames(fit$summary.fixed)))
rm(fit); invisible(gc(verbose = FALSE))

dataset_version <- "v1.0.0"
dataset_title   <- "Ethiopia 5-km Neonatal Mortality Estimates and Forecasts, 2000-2030"
estimate_years  <- 2000:2024
forecast_years  <- 2025:2030
template_final  <- rast(template_path)
n_years_all     <- length(years_all)

px <- px %>% mutate(type = case_when(year %in% estimate_years ~ "estimate",
                                     year %in% forecast_years ~ "forecast", TRUE ~ NA_character_))
stopifnot(all(!is.na(px$type)))

spde <- inla.spde2.pcmatern(mesh = mesh, alpha = 2, prior.range = c(50000, 0.5), prior.sigma = c(1, 0.5))
stopifnot(spde$n.spde == n_sp)

## ---- CV settings (identical to the PNM and U5M settings) ----
cv_test_max      <- 2000
cv_frac_default  <- 0.10
cv_frac_override <- c(loyo_2024 = 0.05, kfold_3 = 0.05, random_split = 0.05)
frac_for <- function(key) if (key %in% names(cv_frac_override)) unname(cv_frac_override[key]) else cv_frac_default
cv_loyo_seed     <- 1
cv_loyo_years    <- c(2000, 2008, 2016, 2024)
cv_kfold_K       <- 3
cv_kfold_seed    <- 1
cv_kfold_block_m <- 100000
cv_rs_train_frac <- 0.80
cv_rs_seed       <- 1

sens_drop_covs <- intersect(c("educ", "ntl", "built", "pm25"), cov_names)
sens_scenarios <- list(baseline = list(), prec_cap_99 = list(prec_cap_q = 0.99), prec_cap_95 = list(prec_cap_q = 0.95))
for (cvn in sens_drop_covs) sens_scenarios[[paste0("drop_", cvn)]] <- list(drop_cov = cvn)
cat("Loaded | pixel-years:", nrow(dat_fit), "| mesh nodes:", mesh$n, "| mode status:", fit_mode_status,
    "| covariates:", length(cov_names), "| threshold:", sdg_target, "\n")
#  helpers 
make_formula <- function(covs_use, spde_obj) {
  f <- as.formula(paste(
    "Y ~ -1 + Intercept +", paste(covs_use, collapse = " + "),
    "+ f(static, model = spde)",
    "+ f(year_id, model = 'rw2', values = 1:", n_years_all,
    ", constr = TRUE, scale.model = TRUE,",
    "  hyper = list(prec = list(prior = 'pc.prec', param = c(1, 0.01))))",
    "+ f(field, model = spde, group = field.group, ngroup =", n_years_all, ",",
    "  control.group = list(model = 'ar1'))"))
  env <- new.env(parent = globalenv()); env$spde <- spde_obj
  environment(f) <- env
  f
}
safe_inla <- function(args) do.call(inla, args)

thin_train <- function(d, frac, seed = 1) {
  if (frac >= 1) return(d)
  set.seed(seed); cl <- unique(d$cell)
  d[d$cell %in% sample(cl, ceiling(frac * length(cl))), ]
}
plot_pit <- function(pit, file, title) {
  pit <- pit[is.finite(pit)]; if (length(pit) < 5) return(invisible(NULL))
  png(file, width = 800, height = 600)
  hist(pit, breaks = 20, col = "steelblue", main = title, xlab = "PIT")
  abline(h = length(pit) / 20, col = "red", lty = 2); dev.off()
}

refit_eval <- function(d_train, d_test, mesh_use = mesh, spde_use = spde, covs_use = cov_names,
                       test_max = cv_test_max, return_rows = TRUE, seed = 1) {
  if (nrow(d_test) > test_max) { set.seed(seed); d_test <- d_test[sample(nrow(d_test), test_max), ] }
  n_sp_use <- spde_use$n.spde
  fi <- inla.spde.make.index("field",  n.spde = n_sp_use, n.group = n_years_all)
  si <- inla.spde.make.index("static", n.spde = n_sp_use)
  
  xy_tr <- as.matrix(d_train[, c("x", "y")])
  stack_tr <- inla.stack(
    data = list(Y = d_train$logit_rate),
    A = list(inla.spde.make.A(mesh_use, loc = xy_tr, group = d_train$year_id, n.group = n_years_all),
             inla.spde.make.A(mesh_use, loc = xy_tr), 1),
    effects = list(fi, si, d_train[, c("Intercept", covs_use, "year_id"), drop = FALSE]), tag = "train")
  xy_te <- as.matrix(d_test[, c("x", "y")])
  stack_te <- inla.stack(
    data = list(Y = rep(NA_real_, nrow(d_test))),
    A = list(inla.spde.make.A(mesh_use, loc = xy_te, group = d_test$year_id, n.group = n_years_all),
             inla.spde.make.A(mesh_use, loc = xy_te), 1),
    effects = list(fi, si, d_test[, c("Intercept", covs_use, "year_id"), drop = FALSE]), tag = "test")
  stack_all <- inla.stack(stack_tr, stack_te)
  scale_all <- c(d_train$precision, rep(1, nrow(d_test)))
  rm(stack_tr, stack_te); invisible(gc(verbose = FALSE))
  
  fit_obj <- safe_inla(list(
    formula = make_formula(covs_use, spde_use), family = "gaussian", scale = scale_all,
    data = inla.stack.data(stack_all),
    control.predictor = list(A = inla.stack.A(stack_all), compute = TRUE),
    control.compute = list(config = FALSE, dic = FALSE, waic = FALSE, cpo = FALSE, save.memory = TRUE),
    control.inla = list(strategy = "gaussian", int.strategy = "eb"),
    control.mode = list(theta = theta_main, fixed = TRUE),
    verbose = diag_verbose, num.threads = "1:1", safe = FALSE))
  
  idx_te   <- inla.stack.index(stack_all, "test")$data
  mu_logit <- fit_obj$summary.fitted.values$mean[idx_te]
  sd_logit <- fit_obj$summary.fitted.values$sd[idx_te]
  lo_logit <- fit_obj$summary.fitted.values$`0.025quant`[idx_te]
  hi_logit <- fit_obj$summary.fitted.values$`0.975quant`[idx_te]
  mu <- plogis(mu_logit); lo <- plogis(lo_logit); hi <- plogis(hi_logit)
  
  y_obs <- d_test$median_rate
  pit   <- pnorm(qlogis(y_obs), mean = mu_logit, sd = sd_logit)
  fixed <- data.frame(parameter = rownames(fit_obj$summary.fixed), fit_obj$summary.fixed, check.names = FALSE)
  
  ok     <- is.finite(mu) & is.finite(y_obs)
  pit_ok <- pit[ok & is.finite(pit)]
  ks <- if (length(pit_ok) > 5) suppressWarnings(ks.test(pit_ok, "punif")) else list(statistic = NA_real_, p.value = NA_real_)
  cov_at <- function(level) {
    z <- qnorm(0.5 + level / 2); yl <- qlogis(y_obs)
    mean(yl[ok] >= (mu_logit - z * sd_logit)[ok] & yl[ok] <= (mu_logit + z * sd_logit)[ok])
  }
  metrics <- data.frame(
    n = sum(ok), bias_per1000 = 1000 * mean(mu[ok] - y_obs[ok]), MAE_per1000 = 1000 * mean(abs(mu[ok] - y_obs[ok])),
    RMSE_per1000 = 1000 * sqrt(mean((mu[ok] - y_obs[ok])^2)), CRPS_per1000 = NA_real_,
    cov50 = cov_at(0.50), cov80 = cov_at(0.80), cov95 = mean(y_obs[ok] >= lo[ok] & y_obs[ok] <= hi[ok]),
    pit_mean = mean(pit_ok), pit_var = var(pit_ok), pit_ks = unname(ks$statistic), pit_ks_p = unname(ks$p.value),
    row.names = NULL)
  
  out <- list(metrics = metrics, pit = pit, fixed = fixed, rows = NULL)
  if (return_rows) out$rows <- data.frame(cell = d_test$cell, year = d_test$year, obs = y_obs, pred = mu, lo = lo, hi = hi)
  rm(fit_obj, stack_all); invisible(gc(verbose = FALSE))
  out
}

`%||%` <- function(a, b) if (is.null(a)) b else a
val_status <- data.frame(key = character(), status = character(), train_cell_frac = numeric(), stringsAsFactors = FALSE)
log_status <- function(key, status, frac) val_status[nrow(val_status) + 1, ] <<- list(key, status, frac)

run_cached <- function(key, fn) {
  f <- file.path(cv_cache, paste0(key, ".rds"))
  if (file.exists(f)) {
    message("[cache] ", key); out <- readRDS(f)
    log_status(key, "cached", out$metrics$train_cell_frac[1] %||% NA_real_); return(out)
  }
  message("[run] ", key, "  ", format(Sys.time(), "%H:%M:%S"))
  out <- tryCatch(fn(), error = function(e) { message("[FAILED] ", key, ": ", conditionMessage(e)); NULL })
  if (!is.null(out)) { saveRDS(out, f); log_status(key, "ok", out$metrics$train_cell_frac[1]) }
  else log_status(key, "FAILED", frac_for(key))
  invisible(gc(verbose = FALSE)); out
}

eval_scheme <- function(key, d_train_full, d_test, seed = 1, test_max = cv_test_max, return_rows = TRUE, ...) {
  frac <- frac_for(key)
  r <- refit_eval(thin_train(d_train_full, frac = frac, seed = seed), d_test,
                  test_max = test_max, return_rows = return_rows, seed = seed, ...)
  r$metrics$train_cell_frac <- frac; r
}
cat("Helpers loaded OK\n")
#  temporal backtest 
message("\n=== TEMPORAL BACKTEST ===")
bt_train_end <- 2019
r_bt <- run_cached("backtest_2019", function()
  eval_scheme("backtest_2019", dat_fit[dat_fit$year <= bt_train_end, ], dat_fit[dat_fit$year > bt_train_end, ],
              test_max = 5000))
if (!is.null(r_bt)) {
  bt <- r_bt$rows %>% mutate(horizon = year - bt_train_end)
  bt_sum <- bt %>% group_by(horizon) %>%
    summarise(year = first(year), bias_per1000 = 1000 * mean(pred - obs, na.rm = TRUE),
              MAE_per1000 = 1000 * mean(abs(pred - obs), na.rm = TRUE),
              RMSE_per1000 = 1000 * sqrt(mean((pred - obs)^2, na.rm = TRUE)),
              coverage95 = mean(obs >= lo & obs <= hi, na.rm = TRUE),
              n = sum(complete.cases(obs, pred, lo, hi)), .groups = "drop")
  write.csv(bt, file.path(val_dir, paste0(prefix, "_backtest_pixel_results_2020_2024.csv")), row.names = FALSE)
  write.csv(bt_sum, file.path(val_dir, paste0(prefix, "_backtest_2020_2024.csv")), row.names = FALSE)
  print(bt_sum)
}
#  LOYO 
message("\n=== LEAVE-ONE-YEAR-OUT CV ===")
loyo_res <- list()
for (yr in cv_loyo_years) {
  key <- paste0("loyo_", yr); t0 <- Sys.time()
  loyo_res[[as.character(yr)]] <- run_cached(key, function() {
    r <- eval_scheme(key, dat_fit[dat_fit$year != yr, ], dat_fit[dat_fit$year == yr, ], seed = cv_loyo_seed)
    r$metrics$year <- yr; r })
  cat("   ", yr, " done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min\n", sep = "")
}
loyo_res <- loyo_res[!vapply(loyo_res, is.null, logical(1))]
if (length(loyo_res) > 0) {
  loyo_tab <- bind_rows(lapply(loyo_res, function(x) x$metrics))
  write.csv(loyo_tab, file.path(val_dir, "cv_loyo", "cv_loyo_metrics.csv"), row.names = FALSE)
  loyo_fixed <- bind_rows(lapply(names(loyo_res), function(y) cbind(year = as.integer(y), loyo_res[[y]]$fixed)))
  write.csv(loyo_fixed, file.path(val_dir, "cv_loyo", "cv_loyo_fixed_effects.csv"), row.names = FALSE)
  plot_pit(unlist(lapply(loyo_res, function(x) x$pit)), file.path(val_dir, "cv_loyo", "cv_loyo_pit.png"), "LOYO CV - PIT")
  print(loyo_tab)
}
#   K-fold spatial 
message("\n=== K-FOLD SPATIAL CV ===")
set.seed(cv_kfold_seed)
xy_all     <- as.matrix(dat_fit[, c("x", "y")])
block_id   <- paste(floor(xy_all[, 1] / cv_kfold_block_m), floor(xy_all[, 2] / cv_kfold_block_m), sep = "_")
blocks     <- unique(block_id)
block_fold <- sample(rep(seq_len(cv_kfold_K), length.out = length(blocks))); names(block_fold) <- blocks
fold_vec   <- as.integer(block_fold[block_id]); rm(xy_all, block_id)

kfold_res <- list()
for (k in seq_len(cv_kfold_K)) {
  key <- paste0("kfold_", k); t0 <- Sys.time()
  kfold_res[[as.character(k)]] <- run_cached(key, function() {
    r <- eval_scheme(key, dat_fit[fold_vec != k, ], dat_fit[fold_vec == k, ], seed = cv_kfold_seed)
    r$metrics$fold <- k; r })
  cat("   fold ", k, " done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min\n", sep = "")
}
kfold_res <- kfold_res[!vapply(kfold_res, is.null, logical(1))]
if (length(kfold_res) > 0) {
  kfold_tab <- bind_rows(lapply(kfold_res, function(x) x$metrics))
  write.csv(kfold_tab, file.path(val_dir, "cv_kfold", "cv_kfold_metrics.csv"), row.names = FALSE)
  plot_pit(unlist(lapply(kfold_res, function(x) x$pit)), file.path(val_dir, "cv_kfold", "cv_kfold_pit.png"), "K-fold CV - PIT")
  print(kfold_tab)
}
#   random split  
message("\n=== RANDOM-SPLIT CV ===")
set.seed(cv_rs_seed)
cells_all   <- unique(dat_fit$cell)
cells_train <- sample(cells_all, size = floor(cv_rs_train_frac * length(cells_all)))
mask_train  <- dat_fit$cell %in% cells_train
rs_res <- run_cached("random_split", function()
  eval_scheme("random_split", dat_fit[mask_train, ], dat_fit[!mask_train, ], seed = cv_rs_seed))
if (!is.null(rs_res)) {
  write.csv(rs_res$metrics, file.path(val_dir, "cv_random_split", "cv_random_split_metrics.csv"), row.names = FALSE)
  plot_pit(rs_res$pit, file.path(val_dir, "cv_random_split", "cv_random_split_pit.png"), "Random-split CV - PIT")
  print(rs_res$metrics)
}
# ---------------- calibration summary ----------------
cal_rows <- list()
if (exists("loyo_tab"))  cal_rows[["loyo"]]         <- loyo_tab
if (exists("kfold_tab")) cal_rows[["kfold"]]        <- kfold_tab
if (!is.null(rs_res))    cal_rows[["random_split"]] <- rs_res$metrics
if (length(cal_rows) > 0) {
  cal_all <- bind_rows(cal_rows, .id = "scheme")
  write.csv(cal_all, file.path(val_dir, "calibration", "calibration_all_schemes.csv"), row.names = FALSE)
  cal_summary <- cal_all %>% group_by(scheme) %>%
    summarise(n_mean = mean(n, na.rm = TRUE), bias_mean = mean(bias_per1000, na.rm = TRUE),
              MAE_mean = mean(MAE_per1000, na.rm = TRUE), RMSE_mean = mean(RMSE_per1000, na.rm = TRUE),
              cov50_mean = mean(cov50, na.rm = TRUE), cov80_mean = mean(cov80, na.rm = TRUE),
              cov95_mean = mean(cov95, na.rm = TRUE), pit_ks_mean = mean(pit_ks, na.rm = TRUE), .groups = "drop")
  write.csv(cal_summary, file.path(val_dir, "calibration", "calibration_summary.csv"), row.names = FALSE)
  print(cal_summary)
}
#   coefficient stability  
if (exists("loyo_fixed") && nrow(loyo_fixed) > 0) {
  coef_stab <- loyo_fixed %>% group_by(parameter) %>%
    summarise(mean_est = mean(mean, na.rm = TRUE), sd_est = sd(mean, na.rm = TRUE),
              min_est = min(mean, na.rm = TRUE), max_est = max(mean, na.rm = TRUE), .groups = "drop")
  write.csv(coef_stab, file.path(val_dir, "coefficient_stability", "cv_loyo_coefficient_stability.csv"), row.names = FALSE)
  print(coef_stab)
}
#   sensitivity  
message("\n=== SENSITIVITY ANALYSIS ===")
sens_eval <- function(scenario_name, cfg) {
  key <- paste0("sens_", scenario_name)
  run_cached(key, function() {
    covs_use  <- setdiff(cov_names, cfg$drop_cov %||% character(0))
    d_tr_full <- dat_fit[dat_fit$year <= 2019, ]
    d_te      <- dat_fit[dat_fit$year >  2019, ]
    if (!is.null(cfg$prec_cap_q)) {
      cap <- quantile(d_tr_full$precision, cfg$prec_cap_q, na.rm = TRUE)
      d_tr_full$precision <- pmin(d_tr_full$precision, cap)
    }
    r <- eval_scheme(key, d_tr_full, d_te, seed = 1, test_max = 2000, covs_use = covs_use)
    r$metrics$scenario <- scenario_name; r })
}
sens_res <- list()
for (nm in names(sens_scenarios)) { cat("  scenario:", nm, "\n"); sens_res[[nm]] <- sens_eval(nm, sens_scenarios[[nm]]) }
sens_res <- sens_res[!vapply(sens_res, is.null, logical(1))]
if (length(sens_res) > 0) {
  sens_tab <- bind_rows(lapply(sens_res, function(x) x$metrics))
  write.csv(sens_tab, file.path(val_dir, "sensitivity", "sensitivity_metrics.csv"), row.names = FALSE)
  print(sens_tab)
}
#   national agreement + consolidated  
summ_rows <- function(r, label) r$rows %>% summarise(
  scheme = label, nat_obs = mean(obs, na.rm = TRUE), nat_pred = mean(pred, na.rm = TRUE),
  nat_bias = nat_pred - nat_obs, n = sum(complete.cases(obs, pred)))
reg_rows <- list()
for (y in names(loyo_res))  if (!is.null(loyo_res[[y]]$rows))  reg_rows[[paste0("loyo_", y)]]  <- summ_rows(loyo_res[[y]],  paste0("loyo_", y))
for (k in names(kfold_res)) if (!is.null(kfold_res[[k]]$rows)) reg_rows[[paste0("kfold_", k)]] <- summ_rows(kfold_res[[k]], paste0("kfold_", k))
if (length(reg_rows) > 0) {
  reg_tab <- bind_rows(reg_rows)
  write.csv(reg_tab, file.path(val_dir, "region_agreement", "region_agreement.csv"), row.names = FALSE)
  print(reg_tab)
}
val_summary <- list()
if (exists("loyo_tab"))  val_summary[["LOYO"]]         <- loyo_tab
if (exists("kfold_tab")) val_summary[["K-fold"]]       <- kfold_tab
if (!is.null(rs_res))    val_summary[["Random split"]] <- rs_res$metrics
if (length(val_summary) > 0) {
  consolidated <- bind_rows(lapply(names(val_summary), function(nm) {
    df <- val_summary[[nm]]
    data.frame(scheme = nm, n_fits = nrow(df), n_mean = mean(df$n), bias_per1000 = mean(df$bias_per1000),
               MAE_per1000 = mean(df$MAE_per1000), RMSE_per1000 = mean(df$RMSE_per1000), cov50 = mean(df$cov50),
               cov80 = mean(df$cov80), cov95 = mean(df$cov95), pit_ks = mean(df$pit_ks), stringsAsFactors = FALSE)
  }))
  write.csv(consolidated, file.path(val_dir, "validation_summary_all_schemes.csv"), row.names = FALSE)
  print(consolidated)
}
write.csv(val_status, file.path(val_dir, "validation_status.csv"), row.names = FALSE)
print(val_status)
#  rasters -> release + p_below  
message("\n=== COPYING RASTERS TO RELEASE ===")
dst_forecast_dir <- file.path(release_dir, "01_rasters", paste0(prefix, "_2000_2030"))
ff <- list.files(historical_raster_dir, pattern = paste0("^", prefix, "_rate_.*\\.tif$"), full.names = TRUE)
if (length(ff)) {
  for (f in ff) file.copy(f, file.path(dst_forecast_dir, basename(f)), overwrite = TRUE)
  cat("Copied", length(ff), "rasters\n")
  if (length(ff) != 128) warning("Expected 128 rasters (4 stats x 31 years + 4 stacks); found ", length(ff))
} else warning("No ", prefix, "_rate_*.tif found in ", historical_raster_dir)

pb_dir  <- file.path(release_dir, "01_rasters", "p_below")
thr_lab <- sprintf("%dper1000", round(sdg_target * 1000))
for (yr in years_all) {
  r <- rast(template_final, nlyrs = 1); values(r) <- px$p_below[px$year == yr]
  names(r) <- sprintf("%s_p_below_%s_%d", prefix, thr_lab, yr)
  writeRaster(r, file.path(pb_dir, paste0(names(r), ".tif")), overwrite = TRUE)
}
cat("Wrote", length(years_all), "p_below rasters (threshold", sdg_target, ")\n")

#  tables + fit -> release  
src_tables <- c(list.files(file.path(output_dir, "model"), pattern = "\\.csv(\\.gz)?$", full.names = TRUE),
                list.files(forecast_dir, pattern = "\\.csv(\\.gz)?$", full.names = TRUE))
for (f in src_tables) file.copy(f, file.path(release_dir, "02_tables", basename(f)), overwrite = TRUE)
cat("Copied", length(src_tables), "tables\n")
if (copy_fit_to_release)
  file.copy(file.path(forecast_dir, paste0(prefix, "_forecast_fit.rds")),
            file.path(release_dir, "04_model", paste0(prefix, "_forecast_fit.rds")), overwrite = TRUE)

message("\nPIPELINE FINISHED | Completed: ", sum(val_status$status != "FAILED"),
        " | Failed: ", sum(val_status$status == "FAILED"), " | Release: ", release_dir)

#   ADJUSTED CALIBRATION (adds observation noise); needs the chunk-10 cache

library(dplyr)
base_dir     <- file.path(getwd(), "mortality_outputs")
output_dir   <- file.path(base_dir, "SAE_neonatal_2000_2030")
forecast_dir <- file.path(output_dir, "forecast")
backup_dir   <- file.path(forecast_dir, "backup_first_stage")
cv_cache     <- file.path(base_dir, "covariate/RESAM_metadata/cv_cache/NM_v2")
val_dir      <- file.path(forecast_dir, "FINAL_RELEASE/05_validation")
dir.create(file.path(val_dir, "calibration"), recursive = TRUE, showWarnings = FALSE)

files <- list.files(cv_cache, "\\.rds$", full.names = TRUE)
if (!length(files)) stop("CV cache empty: ", cv_cache, " - run chunk 10 first.")
cat("Found", length(files), "cached CV fits\n")

dat_fit <- readRDS(file.path(backup_dir, "dat_fit_first_stage.rds"))
prec    <- dat_fit[, c("cell", "year", "precision")]
fit     <- readRDS(file.path(forecast_dir, "NM_forecast_fit.rds"))
tau     <- exp(fit$mode$theta[1])                 # Gaussian observation precision
rm(fit, dat_fit)

recalc <- function(f) {
  r <- readRDS(f); if (is.null(r$rows)) return(NULL)
  d  <- left_join(r$rows, prec, by = c("cell", "year"))
  ok <- is.finite(d$obs) & d$obs > 0 & d$obs < 1 & is.finite(d$precision)
  mu    <- qlogis(d$pred)
  s_lat <- (qlogis(d$hi) - qlogis(d$lo)) / (2 * qnorm(0.975))
  s     <- sqrt(s_lat^2 + 1 / (tau * d$precision))
  y     <- qlogis(d$obs)
  cov   <- function(l) mean((abs(y - mu) <= qnorm(0.5 + l / 2) * s)[ok])
  pit   <- pnorm(y, mu, s)[ok]
  data.frame(key = sub("\\.rds$", "", basename(f)), n = sum(ok), cov50 = cov(0.5), cov80 = cov(0.8),
             cov95 = cov(0.95), pit_var = var(pit),
             pit_ks = unname(suppressWarnings(ks.test(pit, "punif"))$statistic))
}
adj <- bind_rows(lapply(files, recalc))
adj$scheme <- case_when(grepl("^loyo", adj$key) ~ "loyo", grepl("^kfold", adj$key) ~ "kfold",
                        adj$key == "random_split" ~ "random_split", adj$key == "backtest_2019" ~ "backtest",
                        TRUE ~ "sensitivity")
adj_sum <- adj %>% group_by(scheme) %>%
  summarise(n_fits = n(), cov50 = mean(cov50), cov80 = mean(cov80), cov95 = mean(cov95),
            pit_var = mean(pit_var), .groups = "drop")
print(adj); print(adj_sum)
write.csv(adj,     file.path(val_dir, "calibration", "calibration_adjusted.csv"), row.names = FALSE)
write.csv(adj_sum, file.path(val_dir, "calibration", "calibration_adjusted_summary.csv"), row.names = FALSE)

# RELEASE ASSEMBLER (Neonatal Mortality, 14 covariates)

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(jsonlite) })
if (!requireNamespace("writexl", quietly = TRUE)) install.packages("writexl")
library(writexl)

prefix          <- "NM"
dataset_title   <- "Ethiopia 5-km Neonatal Mortality Estimates and Forecasts, 2000-2030"
dataset_version <- "v1.0.0"
country         <- "Ethiopia"

base_dir     <- file.path(getwd(), "mortality_outputs")
output_dir   <- file.path(base_dir, "SAE_neonatal_2000_2030")
forecast_dir <- file.path(output_dir, "forecast")
backup_dir   <- file.path(forecast_dir, "backup_first_stage")
release_dir  <- file.path(forecast_dir, "FINAL_RELEASE")
val_dir      <- file.path(release_dir, "05_validation")
meta_dir     <- file.path(release_dir, "03_metadata")
cv_cache     <- file.path(base_dir, "covariate", "RESAM_metadata", "cv_cache", paste0(prefix, "_v2"))
dir.create(meta_dir, recursive = TRUE, showWarnings = FALSE)

idx        <- readRDS(file.path(backup_dir, "model_index_objects.rds"))
cov_names  <- idx$cov_names; n_cov <- length(cov_names)
n_mesh     <- idx$n_sp; ref_thr <- idx$sdg_target
n_draws    <- idx$n_draws; post_seed <- idx$post_seed; n_years <- idx$n_years_all
thr_lab    <- sprintf("%d per 1,000", round(ref_thr * 1000))

read_csv_safe <- function(path) if (!file.exists(path)) NULL else tryCatch(read.csv(path, stringsAsFactors = FALSE), error = function(e) NULL)

tbl_status      <- read_csv_safe(file.path(val_dir, "validation_status.csv"))
tbl_backtest    <- read_csv_safe(file.path(val_dir, paste0(prefix, "_backtest_2020_2024.csv")))
tbl_loyo        <- read_csv_safe(file.path(val_dir, "cv_loyo", "cv_loyo_metrics.csv"))
tbl_kfold       <- read_csv_safe(file.path(val_dir, "cv_kfold", "cv_kfold_metrics.csv"))
tbl_rsplit      <- read_csv_safe(file.path(val_dir, "cv_random_split", "cv_random_split_metrics.csv"))
tbl_cal_summary <- read_csv_safe(file.path(val_dir, "calibration", "calibration_summary.csv"))
tbl_cal_adj     <- read_csv_safe(file.path(val_dir, "calibration", "calibration_adjusted.csv"))
tbl_cal_adj_sum <- read_csv_safe(file.path(val_dir, "calibration", "calibration_adjusted_summary.csv"))
tbl_consolid    <- read_csv_safe(file.path(val_dir, "validation_summary_all_schemes.csv"))
tbl_coefstab    <- read_csv_safe(file.path(val_dir, "coefficient_stability", "cv_loyo_coefficient_stability.csv"))
tbl_sens        <- read_csv_safe(file.path(val_dir, "sensitivity", "sensitivity_metrics.csv"))
tbl_natagr      <- read_csv_safe(file.path(val_dir, "region_agreement", "region_agreement.csv"))
tbl_national    <- read_csv_safe(file.path(forecast_dir, paste0(prefix, "_national_summary_forecast.csv")))
tbl_hyper       <- read_csv_safe(file.path(forecast_dir, paste0(prefix, "_forecast_hyperparameters.csv")))
tbl_covsrc      <- read_csv_safe(file.path(forecast_dir, paste0(prefix, "_forecast_covariate_source.csv")))

tmpl     <- terra::rast(file.path(base_dir, "template_5km.tif"))
crs_info <- terra::crs(tmpl, describe = TRUE)
crs_txt  <- if (!is.na(crs_info$code)) paste0(crs_info$authority, ":", crs_info$code) else terra::crs(tmpl, proj = TRUE)
res_txt  <- as.character(terra::res(tmpl)[1])
res_unit <- if (terra::is.lonlat(tmpl)) "degrees" else "metres"

completed_keys <- if (!is.null(tbl_status)) tbl_status$key[tbl_status$status != "FAILED"] else character(0)
failed_keys    <- if (!is.null(tbl_status)) tbl_status$key[tbl_status$status == "FAILED"] else character(0)
reduced_keys   <- if (!is.null(tbl_status)) tbl_status$key[tbl_status$status != "FAILED" & tbl_status$train_cell_frac < 0.10] else character(0)
held_covs      <- if (!is.null(tbl_covsrc)) sort(unique(tbl_covsrc$variable[grepl("^held", tbl_covsrc$source)])) else character(0)
fc_cov_note    <- if (!is.null(tbl_covsrc)) {
  if (length(held_covs)) paste0("Forecast years 2025-2030: covariates held at 2024 values for: ", paste(held_covs, collapse = ", "),
                                " (others from rasters). See ", prefix, "_forecast_covariate_source.csv.")
  else "Forecast years 2025-2030 use covariate rasters for all covariates."
} else "Forecast covariate source not recorded."

metadata_sheet <- data.frame(
  field = c("prefix", "dataset_title", "dataset_version", "country", "resolution", "resolution_unit", "crs",
            "temporal_estimate", "temporal_forecast", "n_years", "n_draws", "post_seed", "mesh_nodes",
            "n_covariates", "covariates", "reference_threshold", "validation_truth", "theta_during_CV",
            "cv_test_max", "cv_frac_default", "cv_reduced_frac_keys", "forecast_covariates",
            "fits_total", "fits_completed", "fits_failed", "failed_keys", "cache_folder", "license", "generated_on"),
  value = c(prefix, dataset_title, dataset_version, country, res_txt, res_unit, crs_txt,
            "2000-2024", "2025-2030", as.character(n_years), as.character(n_draws), as.character(post_seed),
            as.character(n_mesh), as.character(n_cov), paste(cov_names, collapse = ", "),
            paste0(ref_thr, " (", thr_lab, "); SDG 3.2.2 neonatal target"),
            "first-stage posterior median rasters (not survey data)", "fixed at full-data mode",
            "2000 (5000 for backtest)", "0.10", if (length(reduced_keys)) paste(reduced_keys, collapse = ", ") else "none",
            fc_cov_note,
            as.character(if (!is.null(tbl_status)) nrow(tbl_status) else NA),
            as.character(length(completed_keys)), as.character(length(failed_keys)),
            if (length(failed_keys)) paste(failed_keys, collapse = ", ") else "none",
            cv_cache, "CC-BY-4.0 (data)", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  stringsAsFactors = FALSE)

sheets <- list("Metadata" = metadata_sheet, "Validation_Status" = tbl_status, "Backtest" = tbl_backtest,
               "LOYO_Metrics" = tbl_loyo, "Kfold_Metrics" = tbl_kfold, "RandomSplit_Metrics" = tbl_rsplit,
               "Calibration_Summary" = tbl_cal_summary, "Calibration_Adjusted" = tbl_cal_adj,
               "Calibration_Adj_Summary" = tbl_cal_adj_sum, "Consolidated" = tbl_consolid,
               "Coefficient_Stab" = tbl_coefstab, "Sensitivity" = tbl_sens, "National_Agreement" = tbl_natagr,
               "National_Summary" = tbl_national, "Hyperparameters" = tbl_hyper, "Forecast_Cov_Source" = tbl_covsrc)
sheets <- sheets[!vapply(sheets, is.null, logical(1))]
xlsx_path <- file.path(release_dir, paste0(prefix, "_validation_summary.xlsx"))
writexl::write_xlsx(sheets, xlsx_path)
file.copy(xlsx_path, file.path(val_dir, basename(xlsx_path)), overwrite = TRUE)

readme_lines <- c(
  paste0("# ", dataset_title), "",
  paste0("**Version:** ", dataset_version), paste0("**Country:** ", country),
  paste0("**Generated:** ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), "",
  "## Contents",
  paste0("- `01_rasters/", prefix, "_2000_2030/` - yearly rasters 2000-2030 (median, lower95, upper95, sd; plus multi-band stacks)"),
  "  - Values are probabilities on the [0,1] scale, not per 1000",
  paste0("- `01_rasters/p_below/` - posterior probability that the neonatal rate is <= ", thr_lab, " (SDG 3.2.2 target)"),
  "- `02_tables/` - national summary, hyperparameters, fixed effects, pixel tables",
  "- `03_metadata/` - this README, release_metadata.json",
  "- `04_model/` - INLA fit object", "- `05_validation/` - CV metrics, PIT, calibration, sensitivity, workbook",
  "- `06_reproducibility/` - scripts", "",
  "## Model",
  "- Stage 1: binomial INLA on DHS pixel-years, SPDE-Matern x AR(1), 14 covariates",
  "- Stage 2: Gaussian on logit(stage-1 median), known precision from stage-1 SD (delta method)",
  "- Stage 2 terms: static SPDE + RW2 on year + SPDE x AR(1) space-time interaction",
  "- SPDE: PC-Matern, alpha = 2, prior.range = (50000, 0.5), prior.sigma = (1, 0.5)",
  paste0("- Mesh (stage 2): ", n_mesh, " nodes (max.edge = (50000, 200000), cutoff = 25000, offset = (15000, 60000))"),
  paste0("- ", n_cov, " covariates: ", paste(cov_names, collapse = ", ")),
  paste0("- Posterior: ", n_draws, " draws (seed ", post_seed, ")"), "",
  "## Temporal coverage", "- Estimation: 2000-2024", "- Forecast: 2025-2030", paste0("- ", fc_cov_note), "",
  "## Validation",
  "- Truth: stage-1 posterior median rasters (not survey observations)",
  "- Theta fixed at full-data mode during CV",
  paste0("- Completed: ", if (length(completed_keys)) paste(completed_keys, collapse = ", ") else "none"),
  paste0("- Failed: ", if (length(failed_keys)) paste(failed_keys, collapse = ", ") else "none"),
  paste0("- Trained on 5% of cells (others 10%): ", if (length(reduced_keys)) paste(reduced_keys, collapse = ", ") else "none"), "",
  "## Calibration (observation noise included)",
  if (!is.null(tbl_cal_adj_sum))
    paste0("- ", tbl_cal_adj_sum$scheme, ": cov50=", round(tbl_cal_adj_sum$cov50, 2),
           ", cov80=", round(tbl_cal_adj_sum$cov80, 2), ", cov95=", round(tbl_cal_adj_sum$cov95, 2)),
  "- Raw CV-table coverage compares the observation with the latent posterior only and understates coverage.", "",
  "## Known limitations",
  "- Validation truth is stage-1 output, not survey data",
  "- Theta fixed at full-data mode, so CV is not fully out-of-sample",
  "- CV fits used 5-10% of cells; point-accuracy metrics are probably pessimistic",
  if (length(failed_keys)) paste0("- Fits that failed (INLA crash) are not reported: ", paste(failed_keys, collapse = ", ")),
  "- National means are unweighted pixel means, not population- or birth-weighted",
  "- Forecast covariate scenario uncertainty is not propagated", "",
  "## Software", paste0("- ", R.version.string),
  paste0("- R-INLA ", as.character(packageVersion("INLA"))), paste0("- terra ", as.character(packageVersion("terra"))), "",
  "## License", "CC-BY-4.0 (data)", "", paste0("*Generated on ", Sys.Date(), "*"))
writeLines(readme_lines, file.path(meta_dir, "README.md"))

meta_json <- list(
  title = dataset_title, version = dataset_version, generated_on = as.character(Sys.time()),
  country = country, prefix = prefix, resolution = res_txt, resolution_unit = res_unit, crs = crs_txt,
  temporal = list(estimate = "2000-2024", forecast = "2025-2030"),
  model = list(family = "gaussian on logit(mortality), known per-observation precision",
               spde = "PC-Matern (alpha=2)", temporal = "RW2 on year + AR1 on SPDE field group",
               n_mesh_nodes = n_mesh, n_covariates = n_cov, covariates = cov_names,
               n_years = n_years, n_draws = n_draws, post_seed = post_seed,
               forecast_covariates = fc_cov_note),
  validation = list(truth = "first-stage posterior median rasters (not survey data)", theta = "fixed at full-data mode",
                    completed = completed_keys, failed = failed_keys, frac_default = 0.10, reduced_frac_keys = reduced_keys),
  files = list(rasters = paste0("01_rasters/", prefix, "_2000_2030/"), p_below = "01_rasters/p_below/",
               tables = "02_tables/", metadata = "03_metadata/", model = "04_model/", validation = "05_validation/",
               workbook = paste0(prefix, "_validation_summary.xlsx")),
  sdg_indicator = list(target = "SDG 3.2.2", threshold = ref_thr, threshold_per1000 = ref_thr * 1000,
                       output = paste0("p_below per pixel-year = posterior P(rate <= ", ref_thr, ")")),
  license = "CC-BY-4.0 (data)")
writeLines(jsonlite::toJSON(meta_json, pretty = TRUE, auto_unbox = TRUE, null = "null"),
           file.path(meta_dir, "release_metadata.json"))

rmd_path <- "04_mortality_5km.Rmd"   # this file, in the project folder
if (file.exists(rmd_path)) file.copy(rmd_path, file.path(release_dir, "06_reproducibility", basename(rmd_path)), overwrite = TRUE)
writeLines(c("NM pipeline - Neonatal Mortality Ethiopia 2000-2030 (14 covariates)", paste("Generated:", Sys.time()), "",
             "Chunks: 0 setup | 1-4 stage 1 (DHS binomial, 2000-2024; done earlier, skipped with RUN_STAGE1 = FALSE) |",
             "        7-9 stage 2 (fit/load, predict to 2030, backup) | 10 validation + release copy |",
             "        11 adjusted calibration | 12 release assembler",
             paste("Cache folder :", cv_cache), paste("Release dir  :", release_dir)),
           file.path(release_dir, "06_reproducibility", "NM_pipeline.txt"))

cat("\nDONE\nWorkbook:", xlsx_path, "\nREADME  :", file.path(meta_dir, "README.md"), "\n")


#---- Post Neonatal Mortality ----

#  SETUP:  paths, settings, the 23 covariates, extraction helpers
prefix        <- "PNM"
base_dir      <- file.path(getwd(), "mortality_outputs")
template_path <- file.path(base_dir, "template_5km.tif")
output_dir    <- file.path(base_dir, "SAE_post_2000_2024")
raster_dir    <- file.path(output_dir, "model", "rasters")   # stage-1 rasters (no prefix)
forecast_dir  <- file.path(output_dir, "forecast")

stopifnot(exists("Final_dhs"), dir.exists(covariate_dir), file.exists(template_path))
for (d in c("validation", "model", "model/rasters", "forecast"))
  dir.create(file.path(output_dir, d), recursive = TRUE, showWarnings = FALSE)

##  settings 
years      <- 2000:2024
n_years    <- length(years)
split_seed <- 123
posterior_seed <- 456
CrI_level  <- 0.95
CrI_probs  <- c((1 - CrI_level) / 2, 1 - (1 - CrI_level) / 2)
min_pixels_to_split     <- 10
n_posterior_draws_cv    <- 100
n_posterior_draws_final <- 200

## Name of the post-neonatal outcome column in Final_dhs.rds (0/1/NA).
## NA must be used for children who did NOT reach the post-neonatal window
## (e.g. died < 1 month), so that births = sum(!is.na(outcome)) is the right denominator.
## Leave NULL to auto-detect from the candidates below.
outcome_col <- "post"
outcome_candidates <- c("postneonatal", "post_neonatal", "post.neonatal", "pnm", "PNM",
                        "postneo", "post_neo", "Postneonatal", "PostNeonatal")

##  the 23 covariates 
## stem: file name without ".tif"; %d = year. Several stems = alternatives (first found is used).
A <- function(stem) list(stem = stem, static = FALSE)
S <- function(stem) list(stem = stem, static = TRUE)

cov_spec <- list(
  t2m       = A("ETH_2m_temperature_%d_standardized"),
  chirps    = A("ETH_rainfall_annual_%d_sqrt_standardized"),     # rainfall
  spi3      = A("ETH_SPI3_annual_%d_raw_standardized"),
  pm25      = A("ETH_PM25_%d_log1p_standardized"),
  dust      = A("ETH_DUST_%d_log1p_standardized"),
  O3        = A("ETH_O3_%d_raw_standardized"),
  ntl       = A("ETH_ntl_%d_log1p_standardized"),
  built     = A(c("ETH_BUILT_%d_sqrt_standardized", "ETH_GHSL_BUILT_%d")),   # GHSL built
  water     = A("ETH_water_%d_standardized"),
  san       = A("ETH_Wash_%d_log1p_standardized"),               # sanitation
  dpt3      = A("ETH_DPT3_%d_standardized_capped"),
  educ      = A("ETH_education_%d_log1p_standardized"),
  hiv       = A("ETH_HIV_%d_log1p_standardized_capped"),
  slope     = S("eth_slope_log1p_standardized"),
  stunting  = A("ETH_stunting_%d_standardized_capped"),
  diarrhoea = A(c("ETH_deareha_%d_standardized_capped", "ETH_diarrhea_%d")),
  severe_wasting = A("ETH_Severe_wasting_%d_log1p_standardized"),
  ITNuse    = A(c("ETH_ITNuse_%d_standardized", "ETH_ITNuse_%d_log1p_standardized")),
  IRS       = A(c("ETH_IRS_%d_standardized",    "ETH_IRS_%d_log1p_standardized")),
  TravelTimeCities     = S(c("ETH_TravelTimeCities_2015_mean_standardized",
                             "ETH_TravelTimeCities_2015_mean_log1p_standardized",
                             "ETH_TravelTimeCities")),
  TravelTimeHealthcare = S(c("ETH_TravelTimeHealthcare_2020_mean_standardized",
                             "ETH_TravelTimeHealthcare_2020_mean_log1p_standardized",
                             "ETH_TravelTimeHealthcare")),
  PfPR      = A(c("ETH_PfPR_%d_standardized", "ETH_PfPR_%d_log1p_standardized")),
  EBF       = A("ETH_EBF_%d_standardized_capped")
)
cov_names <- names(cov_spec)
stopifnot(length(cov_names) == 23)

#  template + grid 
template     <- rast(template_path)
n_grid_cells <- ncell(template)
grid_cells   <- seq_len(n_grid_cells)
grid_xy      <- xyFromCell(template, grid_cells); colnames(grid_xy) <- c("x", "y")

#  raster lookup + extraction  
all_cov_files <- list.files(covariate_dir, full.names = TRUE, recursive = FALSE)

find_cov_file <- function(variable, year_value = NA_integer_) {
  spec  <- cov_spec[[variable]]
  stems <- if (isTRUE(spec$static)) spec$stem else sprintf(spec$stem, year_value)
  bn <- basename(all_cov_files)
  for (s in stems) {
    hit <- all_cov_files[grepl(paste0("^", s, "\\.tif$"), bn)]
    if (!length(hit))                                   # layer names from 03 (no transform suffix)
      hit <- all_cov_files[grepl(paste0("^", sub("_(raw_|log1p_|sqrt_)?standardized.*$", "", s), "(_|\\.)"), bn)]                 # exact first
    if (!length(hit))
      hit <- all_cov_files[grepl(paste0("^", s), bn) & grepl("\\.tiff?$", bn, ignore.case = TRUE)]
    if (length(hit)) return(hit[1])
  }
  stop("Raster not found: ", variable, " ", year_value, " | tried: ", paste(stems, collapse = " | "))
}

static_cache <- new.env()
aligned_log <- character(0)

get_cov_values <- function(variable, year_value) {
  spec <- cov_spec[[variable]]
  if (isTRUE(spec$static) && !is.null(static_cache[[variable]])) return(static_cache[[variable]])
  r <- rast(find_cov_file(variable, year_value))
  if (!compareGeom(template, r, stopOnError = FALSE)) {
    if (!(variable %in% aligned_log)) {
      message("Aligning '", variable, "' to the template | raster res: ",
              paste(round(res(r), 5), collapse = " x "), " | template res: ",
              paste(round(res(template), 5), collapse = " x "))
      aligned_log <<- c(aligned_log, variable)
    }
    meth <- if (res(r)[1] < res(template)[1]) "average" else "bilinear"  # finer -> average, else bilinear
    r <- project(r, template, method = meth)
    if (!compareGeom(template, r, stopOnError = FALSE))
      stop("Could not align ", variable, " ", year_value, " to the template")
  }
  v <- values(r, mat = FALSE); if (is.matrix(v)) v <- v[, 1]
  rm(r)
  if (isTRUE(spec$static)) static_cache[[variable]] <- v
  v
}

forecast_cov_log <- data.frame(year = integer(), variable = character(), source = character())
forecast_years <- 2025:2030
all_years      <- c(years, forecast_years)      # 2000-2030

extract_covariates_year <- function(year_value, cells) {
  cells <- unique(as.integer(cells))
  out <- data.frame(cell = cells)
  for (v in cov_names) out[[v]] <- get_cov_values(v, year_value)[cells]   # stops if a raster is missing
  stopifnot(nrow(out) == length(cells), identical(out$cell, cells))
  out
}

find_latent_name <- function(base_name, all_names) {
  hits <- grep(paste0("^", base_name, "($|:[0-9]+$|\\.[0-9]+$)"), all_names, value = TRUE)
  if (!length(hits)) NA_character_ else hits[1]
}

#  fixed-effect + field draws from inla.posterior.sample output (selection used)
make_selection <- function(fe_names, n_field, extra = list())
  c(setNames(rep(list(1), length(fe_names)), fe_names), list(field = 1:n_field), extra)

extract_draws <- function(post, fe_names, n_field) {
  lat <- rownames(post[[1]]$latent)
  fe_match <- vapply(fe_names, find_latent_name, character(1), all_names = lat)
  if (anyNA(fe_match)) stop("Unmatched fixed effects: ", paste(fe_names[is.na(fe_match)], collapse = ", "))
  fe <- sapply(post, function(p) as.numeric(p$latent[fe_match, 1]))
  rownames(fe) <- fe_names
  field_rows <- grep("^field(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$", lat)
  if (length(field_rows) != n_field) stop("Unexpected number of field nodes: ", length(field_rows))
  fm <- sapply(post, function(p) as.numeric(p$latent[field_rows, 1]))
  list(fe = fe, field = fm, lat = lat)
}

pardiso_ok <- FALSE
cat("Setup OK | covariates:", length(cov_names), "\n")

static_vars <- names(Filter(function(s) isTRUE(s$static), cov_spec))
annual_vars <- setdiff(cov_names, static_vars)

chk_fc <- expand.grid(variable = annual_vars, year = forecast_years, stringsAsFactors = FALSE)
chk_fc$path <- mapply(function(v, y) tryCatch(find_cov_file(v, y), error = function(e) NA_character_),
                      chk_fc$variable, chk_fc$year, USE.NAMES = FALSE)
if (anyNA(chk_fc$path)) {
  print(chk_fc[is.na(chk_fc$path), c("variable", "year")])
  stop("Missing 2025-2030 covariate rasters (listed above).")
}
cat("All", nrow(chk_fc), "forecast-year rasters found\n")      # expect 120
# source log for the README/metadata (every row = "raster")
forecast_cov_log <- data.frame(year = chk_fc$year, variable = chk_fc$variable, source = "raster")
# grid cells with all 23 covariates, per year (2024 gave 42,230)
n_complete <- sapply(c(2024, forecast_years), function(yr)
  sum(complete.cases(extract_covariates_year(yr, grid_cells)[, cov_names])))
names(n_complete) <- c(2024, forecast_years); print(n_complete)
#  CHECK THAT EVERY COVARIATE RASTER EXISTS (reports ALL missing files at once)
chk <- expand.grid(variable = cov_names, year = years, stringsAsFactors = FALSE)
chk <- chk[!(chk$variable %in% names(Filter(function(s) isTRUE(s$static), cov_spec)) & chk$year != years[1]), ]
chk$path <- NA_character_
for (i in seq_len(nrow(chk))) {
  chk$path[i] <- tryCatch(find_cov_file(chk$variable[i], chk$year[i]), error = function(e) NA_character_)
}
if (anyNA(chk$path)) {
  print(chk[is.na(chk$path), c("variable", "year")])
  stop(sum(is.na(chk$path)), " covariate rasters are missing (listed above).")
}
cat("All covariate rasters found:", nrow(chk), "files checked\n")
#  DHS -> PIXEL x YEAR BINOMIAL DATA
DHS_data <- Final_dhs
stopifnot(outcome_col %in% names(DHS_data))
cat("Outcome column used:", outcome_col, "\n")
# keep only what is needed; neonatal and under5 are not used
DHS_data <- DHS_data[, c("longnum", "latnum", "year", outcome_col)]
names(DHS_data)[names(DHS_data) == outcome_col] <- "pnm"

n_all <- nrow(DHS_data)
DHS_data <- DHS_data %>%
  mutate(longnum = as.numeric(longnum), latnum = as.numeric(latnum),
         year = as.integer(year), pnm = as.numeric(pnm)) %>%
  filter(!is.na(pnm),                                   # remove NA outcome rows
         year %in% years, is.finite(longnum), is.finite(latnum),
         longnum >= -180, longnum <= 180, latnum >= -90, latnum <= 90)
cat("Removed", n_all - nrow(DHS_data), "rows (NA outcome / invalid coordinates / outside years); kept",
    nrow(DHS_data), "\n")

cat("\nPost-neonatal outcome:\n"); print(table(DHS_data$pnm, useNA = "ifany"))
if (any(!DHS_data$pnm %in% c(0, 1))) stop("Outcome must be coded 0/1.")

DHS_sf <- st_transform(st_as_sf(DHS_data, coords = c("longnum", "latnum"), crs = 4326, remove = FALSE),
                       crs(template))
DHS_data$cell <- cellFromXY(template, crds(vect(DHS_sf)))
DHS_data <- DHS_data %>%
  left_join(data.frame(cell = grid_cells, x = grid_xy[, 1], y = grid_xy[, 2]), by = "cell")
n0 <- nrow(DHS_data)
DHS_data <- DHS_data %>% filter(!is.na(cell), !is.na(x), !is.na(y))
cat("Dropped", n0 - nrow(DHS_data), "observations outside the template; kept", nrow(DHS_data), "\n")

dhs_pix <- DHS_data %>%
  group_by(cell, x, y, year) %>%
  summarise(births = sum(!is.na(pnm)), deaths = sum(pnm, na.rm = TRUE), .groups = "drop") %>%
  filter(births > 0)
stopifnot(!any(dhs_pix$deaths > dhs_pix$births))
cat("Measured pixel-years:", nrow(dhs_pix), "| unique pixels:", n_distinct(dhs_pix$cell), "\n")

#   SAME-YEAR COVARIATES FOR MEASURED PIXELS + COVERAGE DIAGNOSTICS
dhs_cov <- bind_rows(lapply(years, function(yr) {
  cells_yr <- unique(dhs_pix$cell[dhs_pix$year == yr])
  if (!length(cells_yr)) return(NULL)
  cat("Year", yr, "| measured pixels:", length(cells_yr), "\n")
  tmp <- extract_covariates_year(yr, cells_yr); tmp$year <- yr; tmp
}))
stopifnot(nrow(dhs_cov) == nrow(dhs_pix), !anyDuplicated(dhs_cov[, c("cell", "year")]))

dhs_pix_cov <- dhs_pix %>% left_join(dhs_cov, by = c("cell", "year"))
stopifnot(nrow(dhs_pix_cov) == nrow(dhs_pix),
          sum(dhs_pix_cov$births) == sum(dhs_pix$births),
          sum(dhs_pix_cov$deaths) == sum(dhs_pix$deaths))

cat("\nNon-finite values per covariate (measured pixel-years):\n")
print(sapply(dhs_pix_cov[, cov_names], function(x) sum(!is.finite(x))))

n_before <- nrow(dhs_pix_cov)
dhs_pix_cov <- dhs_pix_cov[complete.cases(dhs_pix_cov[, c("births", "deaths", cov_names)]), ]
cat("Dropped", n_before - nrow(dhs_pix_cov), "pixel-years with a missing covariate; remaining",
    nrow(dhs_pix_cov), "\n")
if ((n_before - nrow(dhs_pix_cov)) / n_before > 0.05)
  warning("More than 5% of measured pixel-years were dropped: check the covariate with many NAs above.")

dhs_pix_cov$Intercept  <- 1
year_index <- setNames(seq_along(years), years)
dhs_pix_cov$year_index <- unname(year_index[as.character(dhs_pix_cov$year)])
stopifnot(!anyNA(dhs_pix_cov$year_index))
# prediction coverage: which covariates remove grid cells (first and last year)?
for (yr in c(min(years), max(years))) {
  pd <- extract_covariates_year(yr, grid_cells)
  cat("\nGrid cells with NA per covariate,", yr, ":\n"); print(colSums(is.na(pd[, cov_names])))
  cat("Cells with ALL 23 covariates:", sum(complete.cases(pd[, cov_names])), "of", n_grid_cells, "\n")
}

# MESH, SPDE, FORMULA, TRAIN/TEST SPLIT (settings unchanged from previous runs)
mesh <- inla.mesh.2d(loc = as.matrix(distinct(dhs_pix_cov[, c("x", "y")])),
                     max.edge = c(40000, 150000), cutoff = 10000, offset = c(15000, 40000))
cat("Mesh vertices:", mesh$n, "\n")
spde <- inla.spde2.pcmatern(mesh = mesh, alpha = 2, prior.range = c(50000, 0.5), prior.sigma = c(1, 0.5))
stopifnot(mesh$n == spde$n.spde)
n_field <- spde$n.spde * n_years
cat("Latent field nodes:", n_field, "\n")
if (n_field > 150000 && !pardiso_ok) stop("Latent field too large without PARDISO: coarsen the mesh.")

field_index <- inla.spde.make.index("field", n.spde = spde$n.spde, n.group = n_years)
fe_names    <- c("Intercept", cov_names)

form_final <- as.formula(paste(
  "Y ~ -1 + Intercept +", paste(cov_names, collapse = " + "),
  "+ f(field, model = spde, group = field.group, control.group = list(model = 'ar1'))"))

set.seed(split_seed)
dhs_cv <- dhs_pix_cov %>% mutate(split = "train")
for (yr in years) {
  idx <- which(dhs_cv$year == yr)
  if (length(idx) < min_pixels_to_split) next
  dhs_cv$split[sample(idx, max(1, ceiling(0.20 * length(idx))))] <- "test"
}
dhs_train <- filter(dhs_cv, split == "train"); dhs_test <- filter(dhs_cv, split == "test")
cat("Train:", nrow(dhs_train), "| Test:", nrow(dhs_test), "\n")

make_stack <- function(d, tag) {
  A_m <- inla.spde.make.A(mesh, loc = as.matrix(d[, c("x", "y")]), group = d$year_index, n.group = n_years)
  inla.stack(data = list(Y = d$deaths, Ntrials = d$births), A = list(A_m, 1),
             effects = list(field_index, d[, c("Intercept", cov_names), drop = FALSE]), tag = tag)
}
#    VALIDATION MODEL (80% train) + HOLD-OUT METRICS
stack_train <- make_stack(dhs_train, "train")
fit_cv <- tryCatch(
  inla(form_final, family = "binomial",
       Ntrials = inla.stack.data(stack_train)$Ntrials, data = inla.stack.data(stack_train),
       control.predictor = list(A = inla.stack.A(stack_train), compute = FALSE, link = 1),
       control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE, config = TRUE),
       verbose = TRUE, keep = TRUE, num.threads = "4:1"),
  error = function(e) { cat("inla() FAILED:", conditionMessage(e), "\n"); NULL })
if (is.null(fit_cv)) stop("Validation model fit failed.")
if (!is.null(fit_cv$mode$mode.status) && fit_cv$mode$mode.status != 0)
  warning("Validation mode.status = ", fit_cv$mode$mode.status)
saveRDS(fit_cv, file.path(output_dir, "validation", paste0(prefix, "_validation_model.rds")), compress = "gzip")
set.seed(posterior_seed)
post_cv <- inla.posterior.sample(n_posterior_draws_cv, fit_cv,
                                 selection = make_selection(fe_names, n_field))
dr_cv <- extract_draws(post_cv, fe_names, n_field)
rm(post_cv); invisible(gc(verbose = FALSE))

cv_results <- bind_rows(lapply(years, function(yr) {
  sub <- dhs_test %>% filter(year == yr)
  if (!nrow(sub)) return(NULL)
  A_t <- inla.spde.make.A(mesh, loc = as.matrix(sub[, c("x", "y")]),
                          group = rep(year_index[[as.character(yr)]], nrow(sub)), n.group = n_years)
  rate <- plogis(as.matrix(sub[, fe_names]) %*% dr_cv$fe + as.matrix(A_t %*% dr_cv$field))
  obs  <- sub$deaths / sub$births
  lo <- apply(rate, 1, quantile, CrI_probs[1]); hi <- apply(rate, 1, quantile, CrI_probs[2])
  bm <- matrix(sub$births, nrow(sub), ncol(rate))
  pr <- matrix(rbinom(length(rate), size = bm, prob = rate), nrow(sub)) / bm
  plo <- apply(pr, 1, quantile, CrI_probs[1]); phi <- apply(pr, 1, quantile, CrI_probs[2])
  data.frame(cell = sub$cell, year = yr, births = sub$births, deaths = sub$deaths,
             observed_rate = obs, predicted_rate = apply(rate, 1, median),
             lower95 = lo, upper95 = hi, covered = obs >= lo & obs <= hi,
             pred_lower95 = plo, pred_upper95 = phi, pp_covered = obs >= plo & obs <= phi)
}))
stopifnot(nrow(cv_results) == nrow(dhs_test))

wm <- function(v, w) weighted.mean(v, w, na.rm = TRUE)
metrics <- function(d) data.frame(
  n = nrow(d),
  RMSE = sqrt(mean((d$observed_rate - d$predicted_rate)^2)),
  MAE  = mean(abs(d$observed_rate - d$predicted_rate)),
  RMSE_weighted = sqrt(wm((d$observed_rate - d$predicted_rate)^2, d$births)),
  MAE_weighted  = wm(abs(d$observed_rate - d$predicted_rate), d$births),
  correlation = if (nrow(d) > 2 && sd(d$observed_rate) > 0) cor(d$observed_rate, d$predicted_rate) else NA_real_,
  bias = mean(d$predicted_rate - d$observed_rate),
  bias_weighted = wm(d$predicted_rate - d$observed_rate, d$births),
  CrI_coverage_95 = mean(d$covered), predictive_coverage_95 = mean(d$pp_covered))

cv_metrics_overall <- metrics(cv_results)
cv_metrics_by_year <- cv_results %>% group_by(year) %>% group_modify(~ metrics(.x)) %>% ungroup() %>%
  mutate(reliable = n >= 5)
coverage_overall <- data.frame(n = nrow(cv_results), nominal = CrI_level,
                               rate_CrI_coverage = mean(cv_results$covered),
                               predictive_coverage = mean(cv_results$pp_covered))
print(cv_metrics_overall); print(cv_metrics_by_year)

vd <- file.path(output_dir, "validation")
write.csv(cv_results, file.path(vd, paste0(prefix, "_cv_results_pixel_level.csv")), row.names = FALSE)
write.csv(cv_metrics_overall, file.path(vd, paste0(prefix, "_cv_metrics_overall.csv")), row.names = FALSE)
write.csv(cv_metrics_by_year, file.path(vd, paste0(prefix, "_cv_metrics_by_year.csv")), row.names = FALSE)
write.csv(coverage_overall, file.path(vd, paste0(prefix, "_cv_coverage_overall.csv")), row.names = FALSE)
write.csv(cbind(parameter = rownames(fit_cv$summary.hyperpar), fit_cv$summary.hyperpar),
          file.path(vd, paste0(prefix, "_cv_hyperparameters.csv")), row.names = FALSE)
write.csv(data.frame(WAIC = fit_cv$waic$waic, DIC = fit_cv$dic$dic),
          file.path(vd, paste0(prefix, "_cv_information_criteria.csv")), row.names = FALSE)
rm(dr_cv, fit_cv); invisible(gc(verbose = FALSE))

#  FINAL MODEL (100% of measured pixel-years) + FIXED EFFECTS + ALL-PIXEL PREDICTION
stack_final <- make_stack(dhs_pix_cov, "final")
fit_final <- tryCatch(
  inla(form_final, family = "binomial",
       Ntrials = inla.stack.data(stack_final)$Ntrials, data = inla.stack.data(stack_final),
       control.predictor = list(A = inla.stack.A(stack_final), compute = TRUE, link = 1),
       control.compute = list(dic = TRUE, waic = TRUE, config = TRUE),
       verbose = TRUE, keep = TRUE, num.threads = "4:1"),
  error = function(e) { cat("inla() FAILED (final):", conditionMessage(e), "\n"); NULL })
if (is.null(fit_final)) stop("Final model fit failed.")
if (!is.null(fit_final$mode$mode.status) && fit_final$mode$mode.status != 0)
  warning("Final mode.status = ", fit_final$mode$mode.status)
if (any(!is.finite(fit_final$summary.fixed$mean))) stop("Non-finite final fixed effects.")

md <- file.path(output_dir, "model")
write.csv(cbind(parameter = rownames(fit_final$summary.hyperpar), fit_final$summary.hyperpar),
          file.path(md, paste0(prefix, "_final_hyperparameters.csv")), row.names = FALSE)
write.csv(data.frame(WAIC = fit_final$waic$waic, DIC = fit_final$dic$dic),
          file.path(md, paste0(prefix, "_final_information_criteria.csv")), row.names = FALSE)

set.seed(posterior_seed)
post_f <- inla.posterior.sample(n_posterior_draws_final, fit_final,
                                selection = make_selection(fe_names, n_field))
dr <- extract_draws(post_f, fe_names, n_field)
rm(post_f); invisible(gc(verbose = FALSE))

# Fixed effects (Bayesian)
sf_tab <- fit_final$summary.fixed
sf_tab <- sf_tab[match(vapply(fe_names, find_latent_name, character(1), all_names = rownames(sf_tab)),
                       rownames(sf_tab)), , drop = FALSE]
bmed <- apply(dr$fe, 1, median)
blo  <- apply(dr$fe, 1, quantile, 0.025); bhi <- apply(dr$fe, 1, quantile, 0.975)
fixed_final <- data.frame(term = fe_names, beta_mean = sf_tab$mean, beta_median = bmed, beta_sd = sf_tab$sd,
                          beta_lower95 = blo, beta_upper95 = bhi,
                          OR_median = exp(bmed), OR_lower95 = exp(blo), OR_upper95 = exp(bhi),
                          P_beta_gt_0 = rowMeans(dr$fe > 0), row.names = NULL)
fixed_final$P_beta_lt_0 <- 1 - fixed_final$P_beta_gt_0
fixed_final$direction <- ifelse(fixed_final$P_beta_gt_0 > 0.975, "Positive",
                                ifelse(fixed_final$P_beta_lt_0 > 0.975, "Negative", "Inconclusive"))
print(fixed_final, row.names = FALSE)
write.csv(fixed_final, file.path(md, paste0(prefix, "_final_fixed_effects.csv")), row.names = FALSE)

# All-pixel prediction, one year at a time
predict_all_pixels_year <- function(yr) {
  cat("Predicting", yr, "\n")
  pd <- extract_covariates_year(yr, grid_cells); pd$Intercept <- 1
  X <- as.matrix(pd[, fe_names]); good <- complete.cases(X)
  A_g <- inla.spde.make.A(mesh, loc = grid_xy[good, , drop = FALSE],
                          group = rep(year_index[[as.character(yr)]], sum(good)), n.group = n_years)
  R <- plogis(X[good, , drop = FALSE] %*% dr$fe + as.matrix(A_g %*% dr$field))
  out <- data.frame(cell = grid_cells, year = yr, x = grid_xy[, 1], y = grid_xy[, 2],
                    predicted_rate = NA_real_, lower95 = NA_real_, upper95 = NA_real_, posterior_sd = NA_real_)
  out$predicted_rate[good] <- apply(R, 1, median)
  out$lower95[good] <- apply(R, 1, quantile, CrI_probs[1])
  out$upper95[good] <- apply(R, 1, quantile, CrI_probs[2])
  out$posterior_sd[good] <- apply(R, 1, sd)
  rm(R, A_g, X, pd); invisible(gc(verbose = FALSE))
  out
}
final_predictions <- bind_rows(lapply(years, predict_all_pixels_year))

final_predictions <- final_predictions %>%
  left_join(dhs_pix %>% mutate(observed_rate = deaths / births) %>%
              select(cell, year, births, deaths, observed_rate), by = c("cell", "year"))
final_predictions$raster_cell <- final_predictions$cell
write.csv(gzfile(file.path(md, paste0(prefix, "_model_predictions_2000_2024.csv.gz"))),
          x = final_predictions, row.names = FALSE)

# Stage-1 rasters: UNPREFIXED names (rate_median_YYYY.tif ...) so that stage 2, which writes
# PNM_rate_*.tif into the same folder, never overwrites its own input.
successful_years <- sort(unique(final_predictions$year[!is.na(final_predictions$predicted_rate)]))
stat_cols <- c(median = "predicted_rate", lower95 = "lower95", upper95 = "upper95", sd = "posterior_sd")
for (yr in successful_years) {
  d <- final_predictions[final_predictions$year == yr & !is.na(final_predictions$predicted_rate), ]
  for (nm in names(stat_cols)) {
    r <- rast(template, nlyrs = 1); values(r) <- NA_real_
    r[d$cell] <- d[[stat_cols[[nm]]]]
    names(r) <- paste0("rate_", nm, "_", yr)
    writeRaster(r, file.path(raster_dir, paste0("rate_", nm, "_", yr, ".tif")), overwrite = TRUE)
  }
}
r_chk <- rast(file.path(raster_dir, paste0("rate_median_", successful_years[1], ".tif")))
print(global(r_chk, c("min", "max", "mean"), na.rm = TRUE)); plot(r_chk)

annual_summary <- final_predictions %>% group_by(year) %>%
  summarise(n_pixels = sum(!is.na(predicted_rate)), mean_rate = mean(predicted_rate, na.rm = TRUE),
            median_rate = median(predicted_rate, na.rm = TRUE),
            p10 = quantile(predicted_rate, 0.1, na.rm = TRUE), p90 = quantile(predicted_rate, 0.9, na.rm = TRUE),
            mean_lower = mean(lower95, na.rm = TRUE), mean_upper = mean(upper95, na.rm = TRUE), .groups = "drop")
write.csv(annual_summary, file.path(md, paste0(prefix, "_annual_summary_2000_2024.csv")), row.names = FALSE)
print(annual_summary)

saveRDS(list(years = years, cov_names = cov_names, mesh = mesh, spde = spde, year_index = year_index,
             formula = form_final, validation = cv_metrics_overall, validation_by_year = cv_metrics_by_year,
             coverage = coverage_overall, fixed_effects = fixed_final, annual_summary = annual_summary),
        file.path(md, paste0(prefix, "_SAE_objects.rds")), compress = "xz")
writeLines(capture.output(sessionInfo()), file.path(output_dir, paste0(prefix, "_sessionInfo.txt")))
rm(dr, fit_final, stack_final, stack_train); invisible(gc(verbose = FALSE))
cat("\nSTAGE 1 COMPLETE | Outputs:", output_dir, "\n")

#   STAGE 2 SETUP + FIT (or LOAD saved fit).  Run chunk 0 first.
#    Model is UNCHANGED: Gaussian on logit(stage-1 median), known precision,
#    static SPDE + RW2 year + SPDE x AR(1).  Only the covariates differ (23).
#    REFIT <- FALSE loads PNM_forecast_fit.rds if it exists.
REFIT <- TRUE
historical_raster_dir <- raster_dir
historical_years <- 2000:2024
years_all       <- 2000:2030
n_years_all     <- length(years_all)
year_index_all  <- setNames(seq_along(years_all), years_all)
dir.create(forecast_dir, recursive = TRUE, showWarnings = FALSE)

load_hist_year <- function(yr) {
  rd <- function(stat) {
    f <- file.path(historical_raster_dir, sprintf("rate_%s_%d.tif", stat, yr))
    if (!file.exists(f)) return(NULL)
    r <- rast(f); stopifnot(compareGeom(template, r, stopOnError = FALSE))
    v <- values(r, mat = FALSE); if (is.matrix(v)) v <- v[, 1]; v
  }
  med <- rd("median"); if (is.null(med)) stop("Missing stage-1 median raster for ", yr)
  sdv <- rd("sd")
  if (is.null(sdv)) {
    lo <- rd("lower95"); hi <- rd("upper95")
    if (is.null(lo) || is.null(hi)) stop("No SD source for ", yr)
    sdv <- pmax((hi - lo) / (2 * 1.96), 1e-6)
  }
  data.frame(cell = grid_cells, year = yr, median_rate = med, sd_rate = sdv)
}

hist_all <- bind_rows(lapply(historical_years, load_hist_year)) %>%
  filter(!is.na(median_rate), median_rate > 1e-6, median_rate < 1 - 1e-6, !is.na(sd_rate), sd_rate > 0) %>%
  mutate(logit_rate = qlogis(median_rate),
         sd_logit   = sd_rate / (median_rate * (1 - median_rate)),
         precision  = 1 / sd_logit^2) %>%
  filter(is.finite(logit_rate), is.finite(precision), precision > 0)

hist_cov <- bind_rows(lapply(historical_years, function(yr) {
  cells_yr <- unique(hist_all$cell[hist_all$year == yr]); if (!length(cells_yr)) return(NULL)
  tmp <- extract_covariates_year(yr, cells_yr); tmp$year <- yr; tmp
}))

dat_pre <- hist_all %>% left_join(hist_cov, by = c("cell", "year"))
cat("Rows before covariate filter:", nrow(dat_pre), "\nNA per covariate:\n")
print(colSums(is.na(dat_pre[, cov_names])))
dat_fit <- dat_pre %>% filter(complete.cases(.[, cov_names])) %>% mutate(Intercept = 1)
rm(dat_pre)
xy_match <- grid_xy[match(dat_fit$cell, grid_cells), , drop = FALSE]
dat_fit$x <- xy_match[, 1]; dat_fit$y <- xy_match[, 2]
dat_fit$year_id <- unname(year_index_all[as.character(dat_fit$year)])
cat("Fitting pixel-years:", nrow(dat_fit), "| unique pixels:", n_distinct(dat_fit$cell), "\n")

mesh <- fmesher::fm_mesh_2d_inla(
  loc = as.matrix(dat_fit %>% select(x, y) %>% distinct()),
  max.edge = c(50000, 200000), cutoff = 25000, offset = c(15000, 60000))
cat("Mesh nodes:", mesh$n, "\n")
spde <- inla.spde2.pcmatern(mesh = mesh, alpha = 2, prior.range = c(50000, 0.5), prior.sigma = c(1, 0.5))
n_sp         <- spde$n.spde
field_index  <- inla.spde.make.index("field",  n.spde = n_sp, n.group = n_years_all)
static_index <- inla.spde.make.index("static", n.spde = n_sp)

form_fc <- as.formula(paste(
  "Y ~ -1 + Intercept +", paste(cov_names, collapse = " + "),
  "+ f(static, model = spde)",
  "+ f(year_id, model = 'rw2', values = 1:", n_years_all,
  ", constr = TRUE, scale.model = TRUE,",
  "  hyper = list(prec = list(prior = 'pc.prec', param = c(1, 0.01))))",
  "+ f(field, model = spde, group = field.group, ngroup =", n_years_all, ",",
  "  control.group = list(model = 'ar1'))"))

fit_path <- file.path(forecast_dir, paste0(prefix, "_forecast_fit.rds"))
if (!REFIT && file.exists(fit_path)) {
  fit <- readRDS(fit_path)
  stopifnot(nrow(fit$summary.random$static) == n_sp, nrow(fit$summary.random$field) == n_sp * n_years_all,
            all(cov_names %in% rownames(fit$summary.fixed)))
  cat("Saved fit loaded and consistent with the rebuilt mesh and 23 covariates.\n")
} else {
  A_field  <- inla.spde.make.A(mesh, loc = as.matrix(dat_fit[, c("x", "y")]),
                               group = dat_fit$year_id, n.group = n_years_all)
  A_static <- inla.spde.make.A(mesh, loc = as.matrix(dat_fit[, c("x", "y")]))
  dat_fit$Y <- dat_fit$logit_rate
  stk <- inla.stack(data = list(Y = dat_fit$Y), A = list(A_field, A_static, 1),
                    effects = list(field_index, static_index,
                                   dat_fit[, c("Intercept", cov_names, "year_id"), drop = FALSE]), tag = "fit")
  inla.setOption(blas.num.threads = 1)
  fit <- inla(form_fc, family = "gaussian", scale = dat_fit$precision,
              data = inla.stack.data(stk),
              control.predictor = list(A = inla.stack.A(stk), compute = FALSE, link = 1),
              control.compute = list(config = TRUE, save.memory = TRUE),
              control.inla = list(strategy = "gaussian", int.strategy = "eb"),
              verbose = TRUE, num.threads = "2:1", safe = FALSE)
  if (!is.null(fit$mode$mode.status) && fit$mode$mode.status != 0)
    warning("mode.status = ", fit$mode$mode.status)
  saveRDS(fit, fit_path, compress = "xz")
  write.csv(cbind(parameter = rownames(fit$summary.hyperpar), fit$summary.hyperpar),
            file.path(forecast_dir, paste0(prefix, "_forecast_hyperparameters.csv")), row.names = FALSE)
  rm(A_field, A_static, stk); invisible(gc(verbose = FALSE))
}
print(fit$summary.hyperpar)
print(fit$summary.fixed[, c("mean", "sd", "0.025quant", "0.975quant")])
#  POSTERIOR SAMPLING + PREDICTION 2000-2030 (no re-fitting)
## Reference threshold for p_below. NOTE: there is no official SDG target for post-neonatal
## mortality (SDG 3.2.1 is under-5, 25/1000; 3.2.2 is neonatal, 12/1000). Change as needed.
ref_threshold <- 0.025
n_draws       <- 500
post_seed     <- 456
ras_dir       <- historical_raster_dir

selection <- make_selection(fe_names, n_sp * n_years_all,
                            extra = list(static = 1:n_sp, year_id = 1:n_years_all))
set.seed(post_seed)
post <- inla.posterior.sample(n_draws, fit, selection = selection)
lat_names <- rownames(post[[1]]$latent)

fe_match <- vapply(fe_names, find_latent_name, character(1), all_names = lat_names)
if (anyNA(fe_match)) stop("Unmatched fixed effects: ", paste(fe_names[is.na(fe_match)], collapse = ", "))
fe_draws <- sapply(post, function(p) p$latent[fe_match, 1]); rownames(fe_draws) <- fe_names
print(round(cbind(mean = rowMeans(fe_draws), sd = apply(fe_draws, 1, sd)), 4))

field_rows  <- grep("^field(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$",   lat_names)
static_rows <- grep("^static(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$",  lat_names)
ye_rows     <- grep("^year_id(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$", lat_names)
stopifnot(length(field_rows) == n_sp * n_years_all, length(static_rows) == n_sp,
          length(ye_rows) == n_years_all)

static_draws <- vapply(post, function(d) as.numeric(d$latent[static_rows, 1]), numeric(n_sp))
ye_draws     <- t(vapply(post, function(d) as.numeric(d$latent[ye_rows, 1]), numeric(n_years_all)))

rate_draws_for <- function(X, xy, yr_idx) {
  yr_idx <- as.integer(yr_idx)
  A   <- inla.spde.make.A(mesh, loc = as.matrix(xy))
  blk <- field_rows[((yr_idx - 1) * n_sp + 1):(yr_idx * n_sp)]
  Fm  <- vapply(post, function(d) as.numeric(d$latent[blk, 1]), numeric(n_sp))
  eta <- X %*% fe_draws + as.matrix(A %*% Fm) + as.matrix(A %*% static_draws)
  eta <- eta + rep(ye_draws[, yr_idx], each = nrow(X))
  plogis(eta)
}
summ <- function(R) {
  q <- t(apply(R, 1, quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE))
  data.frame(mean = rowMeans(R, na.rm = TRUE), median = q[, 2], lower95 = q[, 1], upper95 = q[, 3],
             sd = apply(R, 1, sd, na.rm = TRUE))
}

# 2025-2030: if a year's covariate raster does not exist, that covariate is held at its 2024 value
# (logged in forecast_cov_log and saved to PNM_forecast_covariate_source.csv).
predict_year <- function(yr) {
  cat("Predicting", yr, "\n")
  pd <- extract_covariates_year(yr, grid_cells); pd$Intercept <- 1    
  X <- as.matrix(pd[, fe_names]); good <- complete.cases(X)
  Rg  <- rate_draws_for(X[good, , drop = FALSE], grid_xy[good, , drop = FALSE], year_index_all[as.character(yr)])
  s_g <- summ(Rg); s_g$p_below <- rowMeans(Rg <= ref_threshold, na.rm = TRUE)
  s <- as.data.frame(matrix(NA_real_, nrow(X), ncol(s_g), dimnames = list(NULL, names(s_g))))
  s[good, ] <- s_g
  list(px = cbind(cell = pd$cell, year = yr, s), nat = colMeans(Rg, na.rm = TRUE))
}

res <- lapply(years_all, predict_year)
px  <- bind_rows(lapply(res, `[[`, "px"))
px$type <- ifelse(px$year > 2024, "forecast", "estimate")
write.csv(forecast_cov_log, file.path(forecast_dir, paste0(prefix, "_forecast_covariate_source.csv")), row.names = FALSE)
print(table(forecast_cov_log$source))

write.csv(px, gzfile(file.path(forecast_dir, paste0(prefix, "_pixel_estimates_2000_2030_forecast.csv.gz"))), row.names = FALSE)
nat <- do.call(rbind, lapply(res, `[[`, "nat"))
nat_tbl <- data.frame(year = years_all, type = ifelse(years_all > 2024, "forecast", "estimate"),
                      mean_per1000 = 1000 * rowMeans(nat),
                      lower95_per1000 = 1000 * apply(nat, 1, quantile, 0.025),
                      upper95_per1000 = 1000 * apply(nat, 1, quantile, 0.975))
write.csv(nat_tbl, file.path(forecast_dir, paste0(prefix, "_national_summary_forecast.csv")), row.names = FALSE)
write.csv(px %>% filter(year %in% 2025:2030),
          gzfile(file.path(forecast_dir, paste0(prefix, "_forecast_2025_2030_forecast.csv.gz"))), row.names = FALSE)
print(nat_tbl)

for (stat_col in c("median", "lower95", "upper95", "sd")) {
  lyr <- lapply(years_all, function(yr) {
    r <- rast(template, nlyrs = 1); values(r) <- px[[stat_col]][px$year == yr]
    names(r) <- sprintf("%s_rate_%s_%d", prefix, stat_col, yr)
    writeRaster(r, file.path(ras_dir, paste0(names(r), ".tif")), overwrite = TRUE); r
  })
  writeRaster(rast(lyr), file.path(ras_dir, sprintf("%s_rate_%s_2000_2030.tif", prefix, stat_col)), overwrite = TRUE)
}
cat("\nDone. Tables:", forecast_dir, "| Rasters:", ras_dir, "\n")

#  BACKUP OF STAGE-2 OBJECTS
backup_dir <- file.path(forecast_dir, "backup_first_stage")
dir.create(backup_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(exists("px"), exists("post"), exists("dat_fit"), exists("mesh"))

saveRDS(dat_fit,  file.path(backup_dir, "dat_fit_first_stage.rds"))
saveRDS(mesh,     file.path(backup_dir, "mesh.rds"))
saveRDS(hist_all, file.path(backup_dir, "hist_all.rds"))
saveRDS(px,       file.path(backup_dir, "px_pixel_estimates.rds"))
saveRDS(nat,      file.path(backup_dir, "nat_draws_unweighted.rds"))
saveRDS(list(grid_cells = grid_cells, grid_xy = grid_xy, cov_names = cov_names,
             year_index_all = year_index_all, years_all = years_all, n_sp = n_sp,
             n_years_all = n_years_all, field_rows = field_rows, static_rows = static_rows,
             ye_rows = ye_rows, sdg_target = ref_threshold, n_draws = n_draws, post_seed = post_seed),
        file.path(backup_dir, "model_index_objects.rds"))
saveRDS(post, file.path(backup_dir, "post_500_draws.rds"), compress = "xz")
writeLines(capture.output(sessionInfo()), file.path(backup_dir, "sessionInfo.txt"))
writeLines(c(paste("INLA version:", as.character(packageVersion("INLA"))), paste("R:", R.version.string),
             paste("Seed:", post_seed), paste("n_draws:", n_draws), paste("threshold:", ref_threshold),
             paste("mesh nodes:", mesh$n), paste("covariates:", paste(cov_names, collapse = ", ")),
             paste("Saved:", Sys.time())), file.path(backup_dir, "run_info.txt"))
chk <- readRDS(file.path(backup_dir, "dat_fit_first_stage.rds"))
stopifnot(nrow(chk) == nrow(dat_fit), identical(names(chk), names(dat_fit)))
stopifnot(readRDS(file.path(backup_dir, "mesh.rds"))$n == mesh$n)
list.files(backup_dir)
#  VALIDATION + RELEASE PIPELINE (PNM, 23 covariates, 2000-2030 model)
# Run in a fresh session AFTER chunks 8 and 9. New cache folder (PNM_v2):
# the old PNM cached CV fits belong to the old 11/10-covariate model.
suppressPackageStartupMessages({ library(INLA); library(terra); library(sf); library(dplyr); library(tidyr) })
inla.setOption(blas.num.threads = 1L)
inla.setOption(num.threads      = "1:1")

prefix              <- "PNM"
diag_verbose        <- FALSE
copy_fit_to_release <- TRUE

base_dir              <- file.path(getwd(), "mortality_outputs")
template_path         <- file.path(base_dir, "template_5km.tif")
output_dir            <- file.path(base_dir, "SAE_post_2000_2024")
historical_raster_dir <- file.path(output_dir, "model", "rasters")
forecast_dir          <- file.path(output_dir, "forecast")
backup_dir            <- file.path(forecast_dir, "backup_first_stage")
release_dir           <- file.path(forecast_dir, "FINAL_RELEASE")
val_dir               <- file.path(release_dir, "05_validation")
cv_cache              <- file.path(base_dir, "covariate", "RESAM_metadata", "cv_cache", paste0(prefix, "_v2"))

need <- c(file.path(backup_dir, c("dat_fit_first_stage.rds", "mesh.rds", "px_pixel_estimates.rds",
                                  "model_index_objects.rds")),
          file.path(forecast_dir, paste0(prefix, "_forecast_fit.rds")), template_path)
miss <- need[!file.exists(need)]
if (length(miss)) stop("Missing saved files:\n", paste(miss, collapse = "\n"))

release_dirs <- file.path(release_dir, c(
  "01_rasters", "01_rasters/p_below", paste0("01_rasters/", prefix, "_2000_2030"),
  "02_tables", "03_metadata", "04_model", "05_validation", "05_validation/cv_loyo",
  "05_validation/cv_kfold", "05_validation/cv_random_split", "05_validation/calibration",
  "05_validation/coefficient_stability", "05_validation/sensitivity", "05_validation/region_agreement",
  "06_reproducibility", "07_documentation"))
for (d in c(release_dir, release_dirs, cv_cache)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

dat_fit <- readRDS(file.path(backup_dir, "dat_fit_first_stage.rds"))
mesh    <- readRDS(file.path(backup_dir, "mesh.rds"))
px      <- readRDS(file.path(backup_dir, "px_pixel_estimates.rds"))
idx_obj <- readRDS(file.path(backup_dir, "model_index_objects.rds"))
list2env(idx_obj, envir = globalenv())      # cov_names, years_all, n_sp, sdg_target, ...
stopifnot(exists("sdg_target"), length(cov_names) == 23)

fit <- readRDS(file.path(forecast_dir, paste0(prefix, "_forecast_fit.rds")))
theta_main      <- fit$mode$theta
fit_mode_status <- fit$mode$mode.status
stopifnot(length(theta_main) == 7, nrow(fit$summary.random$static) == n_sp, mesh$n == n_sp,
          all(cov_names %in% rownames(fit$summary.fixed)))
rm(fit); invisible(gc(verbose = FALSE))

dataset_version <- "v1.0.0"
dataset_title   <- "Ethiopia 5-km Post-Neonatal Mortality Estimates and Forecasts, 2000-2030"
estimate_years  <- 2000:2024
forecast_years  <- 2025:2030
template_final  <- rast(template_path)
n_years_all     <- length(years_all)

px <- px %>% mutate(type = case_when(year %in% estimate_years ~ "estimate",
                                     year %in% forecast_years ~ "forecast", TRUE ~ NA_character_))
stopifnot(all(!is.na(px$type)))

spde <- inla.spde2.pcmatern(mesh = mesh, alpha = 2, prior.range = c(50000, 0.5), prior.sigma = c(1, 0.5))
stopifnot(spde$n.spde == n_sp)

# CV settings
cv_test_max      <- 2000
cv_frac_default  <- 0.10
# fits that crashed at 0.10 in earlier PNM runs use 5% of cells (fraction stored in train_cell_frac).
# With 23 covariates the same fits may crash again; if others crash, add them here.
cv_frac_override <- c(loyo_2024 = 0.05, kfold_3 = 0.05, random_split = 0.05)
frac_for <- function(key) if (key %in% names(cv_frac_override)) unname(cv_frac_override[key]) else cv_frac_default
cv_loyo_seed     <- 1
cv_loyo_years    <- c(2000, 2008, 2016, 2024)
cv_kfold_K       <- 3
cv_kfold_seed    <- 1
cv_kfold_block_m <- 100000
cv_rs_train_frac <- 0.80
cv_rs_seed       <- 1

sens_drop_covs <- intersect(c("educ", "ntl", "built", "pm25"), cov_names)
sens_scenarios <- list(baseline = list(), prec_cap_99 = list(prec_cap_q = 0.99), prec_cap_95 = list(prec_cap_q = 0.95))
for (cvn in sens_drop_covs) sens_scenarios[[paste0("drop_", cvn)]] <- list(drop_cov = cvn)

cat("Loaded | pixel-years:", nrow(dat_fit), "| mesh nodes:", mesh$n, "| mode status:", fit_mode_status,
    "| covariates:", length(cov_names), "| threshold:", sdg_target, "\n")

#  helpers
make_formula <- function(covs_use, spde_obj) {
  f <- as.formula(paste(
    "Y ~ -1 + Intercept +", paste(covs_use, collapse = " + "),
    "+ f(static, model = spde)",
    "+ f(year_id, model = 'rw2', values = 1:", n_years_all,
    ", constr = TRUE, scale.model = TRUE,",
    "  hyper = list(prec = list(prior = 'pc.prec', param = c(1, 0.01))))",
    "+ f(field, model = spde, group = field.group, ngroup =", n_years_all, ",",
    "  control.group = list(model = 'ar1'))"))
  env <- new.env(parent = globalenv()); env$spde <- spde_obj
  environment(f) <- env
  f
}
safe_inla <- function(args) do.call(inla, args)
thin_train <- function(d, frac, seed = 1) {
  if (frac >= 1) return(d)
  set.seed(seed); cl <- unique(d$cell)
  d[d$cell %in% sample(cl, ceiling(frac * length(cl))), ]
}
plot_pit <- function(pit, file, title) {
  pit <- pit[is.finite(pit)]; if (length(pit) < 5) return(invisible(NULL))
  png(file, width = 800, height = 600)
  hist(pit, breaks = 20, col = "steelblue", main = title, xlab = "PIT")
  abline(h = length(pit) / 20, col = "red", lty = 2); dev.off()
}

refit_eval <- function(d_train, d_test, mesh_use = mesh, spde_use = spde, covs_use = cov_names,
                       test_max = cv_test_max, return_rows = TRUE, seed = 1) {
  if (nrow(d_test) > test_max) { set.seed(seed); d_test <- d_test[sample(nrow(d_test), test_max), ] }
  n_sp_use <- spde_use$n.spde
  fi <- inla.spde.make.index("field",  n.spde = n_sp_use, n.group = n_years_all)
  si <- inla.spde.make.index("static", n.spde = n_sp_use)
  
  xy_tr <- as.matrix(d_train[, c("x", "y")])
  stack_tr <- inla.stack(
    data = list(Y = d_train$logit_rate),
    A = list(inla.spde.make.A(mesh_use, loc = xy_tr, group = d_train$year_id, n.group = n_years_all),
             inla.spde.make.A(mesh_use, loc = xy_tr), 1),
    effects = list(fi, si, d_train[, c("Intercept", covs_use, "year_id"), drop = FALSE]), tag = "train")
  xy_te <- as.matrix(d_test[, c("x", "y")])
  stack_te <- inla.stack(
    data = list(Y = rep(NA_real_, nrow(d_test))),
    A = list(inla.spde.make.A(mesh_use, loc = xy_te, group = d_test$year_id, n.group = n_years_all),
             inla.spde.make.A(mesh_use, loc = xy_te), 1),
    effects = list(fi, si, d_test[, c("Intercept", covs_use, "year_id"), drop = FALSE]), tag = "test")
  stack_all <- inla.stack(stack_tr, stack_te)
  scale_all <- c(d_train$precision, rep(1, nrow(d_test)))
  rm(stack_tr, stack_te); invisible(gc(verbose = FALSE))
  
  fit_obj <- safe_inla(list(
    formula = make_formula(covs_use, spde_use), family = "gaussian", scale = scale_all,
    data = inla.stack.data(stack_all),
    control.predictor = list(A = inla.stack.A(stack_all), compute = TRUE),
    control.compute = list(config = FALSE, dic = FALSE, waic = FALSE, cpo = FALSE, save.memory = TRUE),
    control.inla = list(strategy = "gaussian", int.strategy = "eb"),
    control.mode = list(theta = theta_main, fixed = TRUE),
    verbose = diag_verbose, num.threads = "1:1", safe = FALSE))
  
  idx_te   <- inla.stack.index(stack_all, "test")$data
  mu_logit <- fit_obj$summary.fitted.values$mean[idx_te]
  sd_logit <- fit_obj$summary.fitted.values$sd[idx_te]
  lo_logit <- fit_obj$summary.fitted.values$`0.025quant`[idx_te]
  hi_logit <- fit_obj$summary.fitted.values$`0.975quant`[idx_te]
  mu <- plogis(mu_logit); lo <- plogis(lo_logit); hi <- plogis(hi_logit)
  
  y_obs <- d_test$median_rate
  pit   <- pnorm(qlogis(y_obs), mean = mu_logit, sd = sd_logit)
  fixed <- data.frame(parameter = rownames(fit_obj$summary.fixed), fit_obj$summary.fixed, check.names = FALSE)
  
  ok     <- is.finite(mu) & is.finite(y_obs)
  pit_ok <- pit[ok & is.finite(pit)]
  ks <- if (length(pit_ok) > 5) suppressWarnings(ks.test(pit_ok, "punif")) else list(statistic = NA_real_, p.value = NA_real_)
  cov_at <- function(level) {
    z <- qnorm(0.5 + level / 2); yl <- qlogis(y_obs)
    mean(yl[ok] >= (mu_logit - z * sd_logit)[ok] & yl[ok] <= (mu_logit + z * sd_logit)[ok])
  }
  metrics <- data.frame(
    n = sum(ok), bias_per1000 = 1000 * mean(mu[ok] - y_obs[ok]), MAE_per1000 = 1000 * mean(abs(mu[ok] - y_obs[ok])),
    RMSE_per1000 = 1000 * sqrt(mean((mu[ok] - y_obs[ok])^2)), CRPS_per1000 = NA_real_,
    cov50 = cov_at(0.50), cov80 = cov_at(0.80), cov95 = mean(y_obs[ok] >= lo[ok] & y_obs[ok] <= hi[ok]),
    pit_mean = mean(pit_ok), pit_var = var(pit_ok), pit_ks = unname(ks$statistic), pit_ks_p = unname(ks$p.value),
    row.names = NULL)
  
  out <- list(metrics = metrics, pit = pit, fixed = fixed, rows = NULL)
  if (return_rows) out$rows <- data.frame(cell = d_test$cell, year = d_test$year, obs = y_obs, pred = mu, lo = lo, hi = hi)
  rm(fit_obj, stack_all); invisible(gc(verbose = FALSE))
  out
}

`%||%` <- function(a, b) if (is.null(a)) b else a
val_status <- data.frame(key = character(), status = character(), train_cell_frac = numeric(), stringsAsFactors = FALSE)
log_status <- function(key, status, frac) val_status[nrow(val_status) + 1, ] <<- list(key, status, frac)

run_cached <- function(key, fn) {
  f <- file.path(cv_cache, paste0(key, ".rds"))
  if (file.exists(f)) {
    message("[cache] ", key); out <- readRDS(f)
    log_status(key, "cached", out$metrics$train_cell_frac[1] %||% NA_real_); return(out)
  }
  message("[run] ", key, "  ", format(Sys.time(), "%H:%M:%S"))
  out <- tryCatch(fn(), error = function(e) { message("[FAILED] ", key, ": ", conditionMessage(e)); NULL })
  if (!is.null(out)) { saveRDS(out, f); log_status(key, "ok", out$metrics$train_cell_frac[1]) }
  else log_status(key, "FAILED", frac_for(key))
  invisible(gc(verbose = FALSE)); out
}

eval_scheme <- function(key, d_train_full, d_test, seed = 1, test_max = cv_test_max, return_rows = TRUE, ...) {
  frac <- frac_for(key)
  r <- refit_eval(thin_train(d_train_full, frac = frac, seed = seed), d_test,
                  test_max = test_max, return_rows = return_rows, seed = seed, ...)
  r$metrics$train_cell_frac <- frac; r
}
cat("Helpers loaded OK\n")

#  temporal backtest 
message("\n=== 16 TEMPORAL BACKTEST ===")
bt_train_end <- 2019
r_bt <- run_cached("backtest_2019", function()
  eval_scheme("backtest_2019", dat_fit[dat_fit$year <= bt_train_end, ], dat_fit[dat_fit$year > bt_train_end, ],
              test_max = 5000))
if (!is.null(r_bt)) {
  bt <- r_bt$rows %>% mutate(horizon = year - bt_train_end)
  bt_sum <- bt %>% group_by(horizon) %>%
    summarise(year = first(year), bias_per1000 = 1000 * mean(pred - obs, na.rm = TRUE),
              MAE_per1000 = 1000 * mean(abs(pred - obs), na.rm = TRUE),
              RMSE_per1000 = 1000 * sqrt(mean((pred - obs)^2, na.rm = TRUE)),
              coverage95 = mean(obs >= lo & obs <= hi, na.rm = TRUE),
              n = sum(complete.cases(obs, pred, lo, hi)), .groups = "drop")
  write.csv(bt, file.path(val_dir, paste0(prefix, "_backtest_pixel_results_2020_2024.csv")), row.names = FALSE)
  write.csv(bt_sum, file.path(val_dir, paste0(prefix, "_backtest_2020_2024.csv")), row.names = FALSE)
  print(bt_sum)
}

#  LOYO 
message("\n=== 16A LEAVE-ONE-YEAR-OUT CV ===")
loyo_res <- list()
for (yr in cv_loyo_years) {
  key <- paste0("loyo_", yr); t0 <- Sys.time()
  loyo_res[[as.character(yr)]] <- run_cached(key, function() {
    r <- eval_scheme(key, dat_fit[dat_fit$year != yr, ], dat_fit[dat_fit$year == yr, ], seed = cv_loyo_seed)
    r$metrics$year <- yr; r })
  cat("   ", yr, " done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min\n", sep = "")
}
loyo_res <- loyo_res[!vapply(loyo_res, is.null, logical(1))]
if (length(loyo_res) > 0) {
  loyo_tab <- bind_rows(lapply(loyo_res, function(x) x$metrics))
  write.csv(loyo_tab, file.path(val_dir, "cv_loyo", "cv_loyo_metrics.csv"), row.names = FALSE)
  loyo_fixed <- bind_rows(lapply(names(loyo_res), function(y) cbind(year = as.integer(y), loyo_res[[y]]$fixed)))
  write.csv(loyo_fixed, file.path(val_dir, "cv_loyo", "cv_loyo_fixed_effects.csv"), row.names = FALSE)
  plot_pit(unlist(lapply(loyo_res, function(x) x$pit)), file.path(val_dir, "cv_loyo", "cv_loyo_pit.png"), "LOYO CV - PIT")
  print(loyo_tab)
}

# K-fold spatial 
message("\n=== 16B K-FOLD SPATIAL CV ===")
set.seed(cv_kfold_seed)
xy_all     <- as.matrix(dat_fit[, c("x", "y")])
block_id   <- paste(floor(xy_all[, 1] / cv_kfold_block_m), floor(xy_all[, 2] / cv_kfold_block_m), sep = "_")
blocks     <- unique(block_id)
block_fold <- sample(rep(seq_len(cv_kfold_K), length.out = length(blocks))); names(block_fold) <- blocks
fold_vec   <- as.integer(block_fold[block_id]); rm(xy_all, block_id)

kfold_res <- list()
for (k in seq_len(cv_kfold_K)) {
  key <- paste0("kfold_", k); t0 <- Sys.time()
  kfold_res[[as.character(k)]] <- run_cached(key, function() {
    r <- eval_scheme(key, dat_fit[fold_vec != k, ], dat_fit[fold_vec == k, ], seed = cv_kfold_seed)
    r$metrics$fold <- k; r })
  cat("   fold ", k, " done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min\n", sep = "")
}
kfold_res <- kfold_res[!vapply(kfold_res, is.null, logical(1))]
if (length(kfold_res) > 0) {
  kfold_tab <- bind_rows(lapply(kfold_res, function(x) x$metrics))
  write.csv(kfold_tab, file.path(val_dir, "cv_kfold", "cv_kfold_metrics.csv"), row.names = FALSE)
  plot_pit(unlist(lapply(kfold_res, function(x) x$pit)), file.path(val_dir, "cv_kfold", "cv_kfold_pit.png"), "K-fold CV - PIT")
  print(kfold_tab)
}
#  random split 
message("\n=== 16C RANDOM-SPLIT CV ===")
set.seed(cv_rs_seed)
cells_all   <- unique(dat_fit$cell)
cells_train <- sample(cells_all, size = floor(cv_rs_train_frac * length(cells_all)))
mask_train  <- dat_fit$cell %in% cells_train
rs_res <- run_cached("random_split", function()
  eval_scheme("random_split", dat_fit[mask_train, ], dat_fit[!mask_train, ], seed = cv_rs_seed))
if (!is.null(rs_res)) {
  write.csv(rs_res$metrics, file.path(val_dir, "cv_random_split", "cv_random_split_metrics.csv"), row.names = FALSE)
  plot_pit(rs_res$pit, file.path(val_dir, "cv_random_split", "cv_random_split_pit.png"), "Random-split CV - PIT")
  print(rs_res$metrics)
}
# calibration summary 
message("\n=== 16D CALIBRATION SUMMARY ===")
cal_rows <- list()
if (exists("loyo_tab"))  cal_rows[["loyo"]]         <- loyo_tab
if (exists("kfold_tab")) cal_rows[["kfold"]]        <- kfold_tab
if (!is.null(rs_res))    cal_rows[["random_split"]] <- rs_res$metrics
if (length(cal_rows) > 0) {
  cal_all <- bind_rows(cal_rows, .id = "scheme")
  write.csv(cal_all, file.path(val_dir, "calibration", "calibration_all_schemes.csv"), row.names = FALSE)
  cal_summary <- cal_all %>% group_by(scheme) %>%
    summarise(n_mean = mean(n, na.rm = TRUE), bias_mean = mean(bias_per1000, na.rm = TRUE),
              MAE_mean = mean(MAE_per1000, na.rm = TRUE), RMSE_mean = mean(RMSE_per1000, na.rm = TRUE),
              cov50_mean = mean(cov50, na.rm = TRUE), cov80_mean = mean(cov80, na.rm = TRUE),
              cov95_mean = mean(cov95, na.rm = TRUE), pit_ks_mean = mean(pit_ks, na.rm = TRUE), .groups = "drop")
  write.csv(cal_summary, file.path(val_dir, "calibration", "calibration_summary.csv"), row.names = FALSE)
  print(cal_summary)
}
#  coefficient stability 
message("\n=== 16E COEFFICIENT STABILITY ===")
if (exists("loyo_fixed") && nrow(loyo_fixed) > 0) {
  coef_stab <- loyo_fixed %>% group_by(parameter) %>%
    summarise(mean_est = mean(mean, na.rm = TRUE), sd_est = sd(mean, na.rm = TRUE),
              min_est = min(mean, na.rm = TRUE), max_est = max(mean, na.rm = TRUE), .groups = "drop")
  write.csv(coef_stab, file.path(val_dir, "coefficient_stability", "cv_loyo_coefficient_stability.csv"), row.names = FALSE)
  print(coef_stab)
}
#  sensitivity 
message("\n=== 16F SENSITIVITY ANALYSIS ===")
sens_eval <- function(scenario_name, cfg) {
  key <- paste0("sens_", scenario_name)
  run_cached(key, function() {
    covs_use  <- setdiff(cov_names, cfg$drop_cov %||% character(0))
    d_tr_full <- dat_fit[dat_fit$year <= 2019, ]
    d_te      <- dat_fit[dat_fit$year >  2019, ]
    if (!is.null(cfg$prec_cap_q)) {
      cap <- quantile(d_tr_full$precision, cfg$prec_cap_q, na.rm = TRUE)
      d_tr_full$precision <- pmin(d_tr_full$precision, cap)
    }
    r <- eval_scheme(key, d_tr_full, d_te, seed = 1, test_max = 2000, covs_use = covs_use)
    r$metrics$scenario <- scenario_name; r })
}
sens_res <- list()
for (nm in names(sens_scenarios)) { cat("  scenario:", nm, "\n"); sens_res[[nm]] <- sens_eval(nm, sens_scenarios[[nm]]) }
sens_res <- sens_res[!vapply(sens_res, is.null, logical(1))]
if (length(sens_res) > 0) {
  sens_tab <- bind_rows(lapply(sens_res, function(x) x$metrics))
  write.csv(sens_tab, file.path(val_dir, "sensitivity", "sensitivity_metrics.csv"), row.names = FALSE)
  print(sens_tab)
}
#  national agreement
message("\n=== 16G NATIONAL AGREEMENT ===")
summ_rows <- function(r, label) r$rows %>% summarise(
  scheme = label, nat_obs = mean(obs, na.rm = TRUE), nat_pred = mean(pred, na.rm = TRUE),
  nat_bias = nat_pred - nat_obs, n = sum(complete.cases(obs, pred)))
reg_rows <- list()
for (y in names(loyo_res))  if (!is.null(loyo_res[[y]]$rows))  reg_rows[[paste0("loyo_", y)]]  <- summ_rows(loyo_res[[y]],  paste0("loyo_", y))
for (k in names(kfold_res)) if (!is.null(kfold_res[[k]]$rows)) reg_rows[[paste0("kfold_", k)]] <- summ_rows(kfold_res[[k]], paste0("kfold_", k))
if (length(reg_rows) > 0) {
  reg_tab <- bind_rows(reg_rows)
  write.csv(reg_tab, file.path(val_dir, "region_agreement", "region_agreement.csv"), row.names = FALSE)
  print(reg_tab)
}
#  consolidated 
message("\n=== 16H CONSOLIDATED VALIDATION TABLE ===")
val_summary <- list()
if (exists("loyo_tab"))  val_summary[["LOYO"]]         <- loyo_tab
if (exists("kfold_tab")) val_summary[["K-fold"]]       <- kfold_tab
if (!is.null(rs_res))    val_summary[["Random split"]] <- rs_res$metrics
if (length(val_summary) > 0) {
  consolidated <- bind_rows(lapply(names(val_summary), function(nm) {
    df <- val_summary[[nm]]
    data.frame(scheme = nm, n_fits = nrow(df), n_mean = mean(df$n), bias_per1000 = mean(df$bias_per1000),
               MAE_per1000 = mean(df$MAE_per1000), RMSE_per1000 = mean(df$RMSE_per1000), cov50 = mean(df$cov50),
               cov80 = mean(df$cov80), cov95 = mean(df$cov95), pit_ks = mean(df$pit_ks), stringsAsFactors = FALSE)
  }))
  write.csv(consolidated, file.path(val_dir, "validation_summary_all_schemes.csv"), row.names = FALSE)
  print(consolidated)
}
write.csv(val_status, file.path(val_dir, "validation_status.csv"), row.names = FALSE)
print(val_status)

#  rasters -> release + p_below 
message("\n=== 17 COPYING RASTERS TO RELEASE ===")
dst_forecast_dir <- file.path(release_dir, "01_rasters", paste0(prefix, "_2000_2030"))
ff <- list.files(historical_raster_dir, pattern = paste0("^", prefix, "_rate_.*\\.tif$"), full.names = TRUE)
if (length(ff)) {
  for (f in ff) file.copy(f, file.path(dst_forecast_dir, basename(f)), overwrite = TRUE)
  cat("Copied", length(ff), "rasters\n")
  if (length(ff) != 128) warning("Expected 128 rasters (4 stats x 31 years + 4 stacks); found ", length(ff))
} else warning("No ", prefix, "_rate_*.tif found in ", historical_raster_dir)

pb_dir  <- file.path(release_dir, "01_rasters", "p_below")
thr_lab <- sprintf("%dper1000", round(sdg_target * 1000))
for (yr in years_all) {
  r <- rast(template_final, nlyrs = 1); values(r) <- px$p_below[px$year == yr]
  names(r) <- sprintf("%s_p_below_%s_%d", prefix, thr_lab, yr)
  writeRaster(r, file.path(pb_dir, paste0(names(r), ".tif")), overwrite = TRUE)
}
cat("Wrote", length(years_all), "p_below rasters (threshold", sdg_target, ")\n")

# tables + fit -> release 
message("\n=== 18 COPYING TABLES TO RELEASE ===")
src_tables <- c(list.files(file.path(output_dir, "model"), pattern = "\\.csv(\\.gz)?$", full.names = TRUE),
                list.files(forecast_dir, pattern = "\\.csv(\\.gz)?$", full.names = TRUE))
for (f in src_tables) file.copy(f, file.path(release_dir, "02_tables", basename(f)), overwrite = TRUE)
cat("Copied", length(src_tables), "tables\n")
if (copy_fit_to_release)
  file.copy(file.path(forecast_dir, paste0(prefix, "_forecast_fit.rds")),
            file.path(release_dir, "04_model", paste0(prefix, "_forecast_fit.rds")), overwrite = TRUE)
message("\nPIPELINE FINISHED | Completed: ", sum(val_status$status != "FAILED"),
        " | Failed: ", sum(val_status$status == "FAILED"), " | Release: ", release_dir)

# ADJUSTED CALIBRATION (adds observation noise); needs the chunk-10 cache

base_dir     <- file.path(getwd(), "mortality_outputs")
output_dir   <- file.path(base_dir, "SAE_post_2000_2024")
forecast_dir <- file.path(output_dir, "forecast")
backup_dir   <- file.path(forecast_dir, "backup_first_stage")
cv_cache     <- file.path(base_dir, "covariate/RESAM_metadata/cv_cache/PNM_v2")
val_dir      <- file.path(forecast_dir, "FINAL_RELEASE/05_validation")
dir.create(file.path(val_dir, "calibration"), recursive = TRUE, showWarnings = FALSE)

files <- list.files(cv_cache, "\\.rds$", full.names = TRUE)
if (!length(files)) stop("CV cache empty: ", cv_cache, " - run chunk 10 first.")
cat("Found", length(files), "cached CV fits\n")

dat_fit <- readRDS(file.path(backup_dir, "dat_fit_first_stage.rds"))
prec    <- dat_fit[, c("cell", "year", "precision")]
fit     <- readRDS(file.path(forecast_dir, "PNM_forecast_fit.rds"))
tau     <- exp(fit$mode$theta[1])                 # Gaussian observation precision
rm(fit, dat_fit)

recalc <- function(f) {
  r <- readRDS(f); if (is.null(r$rows)) return(NULL)
  d  <- left_join(r$rows, prec, by = c("cell", "year"))
  ok <- is.finite(d$obs) & d$obs > 0 & d$obs < 1 & is.finite(d$precision)
  mu    <- qlogis(d$pred)
  s_lat <- (qlogis(d$hi) - qlogis(d$lo)) / (2 * qnorm(0.975))
  s     <- sqrt(s_lat^2 + 1 / (tau * d$precision))
  y     <- qlogis(d$obs)
  cov   <- function(l) mean((abs(y - mu) <= qnorm(0.5 + l / 2) * s)[ok])
  pit   <- pnorm(y, mu, s)[ok]
  data.frame(key = sub("\\.rds$", "", basename(f)), n = sum(ok), cov50 = cov(0.5), cov80 = cov(0.8),
             cov95 = cov(0.95), pit_var = var(pit),
             pit_ks = unname(suppressWarnings(ks.test(pit, "punif"))$statistic))
}
adj <- bind_rows(lapply(files, recalc))
adj$scheme <- case_when(grepl("^loyo", adj$key) ~ "loyo", grepl("^kfold", adj$key) ~ "kfold",
                        adj$key == "random_split" ~ "random_split", adj$key == "backtest_2019" ~ "backtest",
                        TRUE ~ "sensitivity")
adj_sum <- adj %>% group_by(scheme) %>%
  summarise(n_fits = n(), cov50 = mean(cov50), cov80 = mean(cov80), cov95 = mean(cov95),
            pit_var = mean(pit_var), .groups = "drop")
print(adj); print(adj_sum)
write.csv(adj,     file.path(val_dir, "calibration", "calibration_adjusted.csv"), row.names = FALSE)

#   RELEASE ASSEMBLER (Post-Neonatal Mortality, 23 covariates)
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(jsonlite) })
if (!requireNamespace("writexl", quietly = TRUE)) install.packages("writexl")
library(writexl)

prefix          <- "PNM"
dataset_title   <- "Ethiopia 5-km Post-Neonatal Mortality Estimates and Forecasts, 2000-2030"
dataset_version <- "v1.0.0"
country         <- "Ethiopia"

base_dir     <- file.path(getwd(), "mortality_outputs")
output_dir   <- file.path(base_dir, "SAE_post_2000_2024")
forecast_dir <- file.path(output_dir, "forecast")
backup_dir   <- file.path(forecast_dir, "backup_first_stage")
release_dir  <- file.path(forecast_dir, "FINAL_RELEASE")
val_dir      <- file.path(release_dir, "05_validation")
meta_dir     <- file.path(release_dir, "03_metadata")
cv_cache     <- file.path(base_dir, "covariate", "RESAM_metadata", "cv_cache", paste0(prefix, "_v2"))
dir.create(meta_dir, recursive = TRUE, showWarnings = FALSE)

idx        <- readRDS(file.path(backup_dir, "model_index_objects.rds"))
cov_names  <- idx$cov_names; n_cov <- length(cov_names)
n_mesh     <- idx$n_sp; ref_thr <- idx$sdg_target
n_draws    <- idx$n_draws; post_seed <- idx$post_seed; n_years <- idx$n_years_all
thr_lab    <- sprintf("%d per 1,000", round(ref_thr * 1000))

read_csv_safe <- function(path) if (!file.exists(path)) NULL else tryCatch(read.csv(path, stringsAsFactors = FALSE), error = function(e) NULL)

tbl_status      <- read_csv_safe(file.path(val_dir, "validation_status.csv"))
tbl_backtest    <- read_csv_safe(file.path(val_dir, paste0(prefix, "_backtest_2020_2024.csv")))
tbl_loyo        <- read_csv_safe(file.path(val_dir, "cv_loyo", "cv_loyo_metrics.csv"))
tbl_kfold       <- read_csv_safe(file.path(val_dir, "cv_kfold", "cv_kfold_metrics.csv"))
tbl_rsplit      <- read_csv_safe(file.path(val_dir, "cv_random_split", "cv_random_split_metrics.csv"))
tbl_cal_summary <- read_csv_safe(file.path(val_dir, "calibration", "calibration_summary.csv"))
tbl_cal_adj     <- read_csv_safe(file.path(val_dir, "calibration", "calibration_adjusted.csv"))
tbl_cal_adj_sum <- read_csv_safe(file.path(val_dir, "calibration", "calibration_adjusted_summary.csv"))
tbl_consolid    <- read_csv_safe(file.path(val_dir, "validation_summary_all_schemes.csv"))
tbl_coefstab    <- read_csv_safe(file.path(val_dir, "coefficient_stability", "cv_loyo_coefficient_stability.csv"))
tbl_sens        <- read_csv_safe(file.path(val_dir, "sensitivity", "sensitivity_metrics.csv"))
tbl_natagr      <- read_csv_safe(file.path(val_dir, "region_agreement", "region_agreement.csv"))
tbl_national    <- read_csv_safe(file.path(forecast_dir, paste0(prefix, "_national_summary_forecast.csv")))
tbl_hyper       <- read_csv_safe(file.path(forecast_dir, paste0(prefix, "_forecast_hyperparameters.csv")))
tbl_covsrc      <- read_csv_safe(file.path(forecast_dir, paste0(prefix, "_forecast_covariate_source.csv")))

tmpl     <- terra::rast(file.path(base_dir, "template_5km.tif"))
crs_info <- terra::crs(tmpl, describe = TRUE)
crs_txt  <- if (!is.na(crs_info$code)) paste0(crs_info$authority, ":", crs_info$code) else terra::crs(tmpl, proj = TRUE)
res_txt  <- as.character(terra::res(tmpl)[1])
res_unit <- if (terra::is.lonlat(tmpl)) "degrees" else "metres"

completed_keys <- if (!is.null(tbl_status)) tbl_status$key[tbl_status$status != "FAILED"] else character(0)
failed_keys    <- if (!is.null(tbl_status)) tbl_status$key[tbl_status$status == "FAILED"] else character(0)
reduced_keys   <- if (!is.null(tbl_status)) tbl_status$key[tbl_status$status != "FAILED" & tbl_status$train_cell_frac < 0.10] else character(0)
held_covs      <- if (!is.null(tbl_covsrc)) sort(unique(tbl_covsrc$variable[grepl("^held", tbl_covsrc$source)])) else character(0)
fc_cov_note    <- if (!is.null(tbl_covsrc)) {
  if (length(held_covs)) paste0("Forecast years 2025-2030: covariates held at 2024 values for: ", paste(held_covs, collapse = ", "),
                                " (others from rasters). See ", prefix, "_forecast_covariate_source.csv.")
  else "Forecast years 2025-2030 use covariate rasters for all covariates."
} else "Forecast covariate source not recorded."

metadata_sheet <- data.frame(
  field = c("prefix", "dataset_title", "dataset_version", "country", "resolution", "resolution_unit", "crs",
            "temporal_estimate", "temporal_forecast", "n_years", "n_draws", "post_seed", "mesh_nodes",
            "n_covariates", "covariates", "reference_threshold", "validation_truth", "theta_during_CV",
            "cv_test_max", "cv_frac_default", "cv_reduced_frac_keys", "forecast_covariates",
            "fits_total", "fits_completed", "fits_failed", "failed_keys", "cache_folder", "license", "generated_on"),
  value = c(prefix, dataset_title, dataset_version, country, res_txt, res_unit, crs_txt,
            "2000-2024", "2025-2030", as.character(n_years), as.character(n_draws), as.character(post_seed),
            as.character(n_mesh), as.character(n_cov), paste(cov_names, collapse = ", "),
            paste0(ref_thr, " (", thr_lab, "); reference threshold, not an official SDG target for PNM"),
            "first-stage posterior median rasters (not survey data)", "fixed at full-data mode",
            "2000 (5000 for backtest)", "0.10", if (length(reduced_keys)) paste(reduced_keys, collapse = ", ") else "none",
            fc_cov_note,
            as.character(if (!is.null(tbl_status)) nrow(tbl_status) else NA),
            as.character(length(completed_keys)), as.character(length(failed_keys)),
            if (length(failed_keys)) paste(failed_keys, collapse = ", ") else "none",
            cv_cache, "CC-BY-4.0 (data)", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  stringsAsFactors = FALSE)

sheets <- list("Metadata" = metadata_sheet, "Validation_Status" = tbl_status, "Backtest" = tbl_backtest,
               "LOYO_Metrics" = tbl_loyo, "Kfold_Metrics" = tbl_kfold, "RandomSplit_Metrics" = tbl_rsplit,
               "Calibration_Summary" = tbl_cal_summary, "Calibration_Adjusted" = tbl_cal_adj,
               "Calibration_Adj_Summary" = tbl_cal_adj_sum, "Consolidated" = tbl_consolid,
               "Coefficient_Stab" = tbl_coefstab, "Sensitivity" = tbl_sens, "National_Agreement" = tbl_natagr,
               "National_Summary" = tbl_national, "Hyperparameters" = tbl_hyper, "Forecast_Cov_Source" = tbl_covsrc)
sheets <- sheets[!vapply(sheets, is.null, logical(1))]
xlsx_path <- file.path(release_dir, paste0(prefix, "_validation_summary.xlsx"))
writexl::write_xlsx(sheets, xlsx_path)
file.copy(xlsx_path, file.path(val_dir, basename(xlsx_path)), overwrite = TRUE)

readme_lines <- c(
  paste0("# ", dataset_title), "",
  paste0("**Version:** ", dataset_version), paste0("**Country:** ", country),
  paste0("**Generated:** ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), "",
  "## Contents",
  paste0("- `01_rasters/", prefix, "_2000_2030/` - yearly rasters 2000-2030 (median, lower95, upper95, sd; plus multi-band stacks)"),
  "  - Values are probabilities on the [0,1] scale, not per 1000",
  paste0("- `01_rasters/p_below/` - posterior probability that the PNM rate is <= ", thr_lab, " (reference threshold)"),
  "- `02_tables/` - national summary, hyperparameters, fixed effects, pixel tables",
  "- `03_metadata/` - this README, release_metadata.json",
  "- `04_model/` - INLA fit object", "- `05_validation/` - CV metrics, PIT, calibration, sensitivity, workbook",
  "- `06_reproducibility/` - scripts", "",
  "## Model",
  "- Stage 1: binomial INLA on DHS pixel-years, SPDE-Matern x AR(1), 23 covariates",
  "- Stage 2: Gaussian on logit(stage-1 median), known precision from stage-1 SD (delta method)",
  "- Stage 2 terms: static SPDE + RW2 on year + SPDE x AR(1) space-time interaction",
  "- SPDE: PC-Matern, alpha = 2, prior.range = (50000, 0.5), prior.sigma = (1, 0.5)",
  paste0("- Mesh (stage 2): ", n_mesh, " nodes (max.edge = (50000, 200000), cutoff = 25000, offset = (15000, 60000))"),
  paste0("- ", n_cov, " covariates: ", paste(cov_names, collapse = ", ")),
  paste0("- Posterior: ", n_draws, " draws (seed ", post_seed, ")"), "",
  "## Temporal coverage", "- Estimation: 2000-2024", "- Forecast: 2025-2030", paste0("- ", fc_cov_note), "",
  "## Validation",
  "- Truth: stage-1 posterior median rasters (not survey observations)",
  "- Theta fixed at full-data mode during CV",
  paste0("- Completed: ", if (length(completed_keys)) paste(completed_keys, collapse = ", ") else "none"),
  paste0("- Failed: ", if (length(failed_keys)) paste(failed_keys, collapse = ", ") else "none"),
  paste0("- Trained on 5% of cells (others 10%): ", if (length(reduced_keys)) paste(reduced_keys, collapse = ", ") else "none"), "",
  "## Calibration (observation noise included)",
  if (!is.null(tbl_cal_adj_sum))
    paste0("- ", tbl_cal_adj_sum$scheme, ": cov50=", round(tbl_cal_adj_sum$cov50, 2),
           ", cov80=", round(tbl_cal_adj_sum$cov80, 2), ", cov95=", round(tbl_cal_adj_sum$cov95, 2)),
  "- Raw CV-table coverage compares the observation with the latent posterior only and understates coverage.", "",
  "## Known limitations",
  "- Validation truth is stage-1 output, not survey data",
  "- Theta fixed at full-data mode, so CV is not fully out-of-sample",
  "- CV fits used 5-10% of cells; point-accuracy metrics are probably pessimistic",
  if (length(failed_keys)) paste0("- Fits that failed (INLA crash) are not reported: ", paste(failed_keys, collapse = ", ")),
  "- National means are unweighted pixel means, not population- or birth-weighted",
  "- Forecasts extrapolate the fitted trend; covariate scenario uncertainty is not propagated", "",
  "## Software", paste0("- ", R.version.string),
  paste0("- R-INLA ", as.character(packageVersion("INLA"))), paste0("- terra ", as.character(packageVersion("terra"))), "",
  "## License", "CC-BY-4.0 (data)", "", paste0("*Generated on ", Sys.Date(), "*"))
writeLines(readme_lines, file.path(meta_dir, "README.md"))

meta_json <- list(
  title = dataset_title, version = dataset_version, generated_on = as.character(Sys.time()),
  country = country, prefix = prefix, resolution = res_txt, resolution_unit = res_unit, crs = crs_txt,
  temporal = list(estimate = "2000-2024", forecast = "2025-2030"),
  model = list(family = "gaussian on logit(mortality), known per-observation precision",
               spde = "PC-Matern (alpha=2)", temporal = "RW2 on year + AR1 on SPDE field group",
               n_mesh_nodes = n_mesh, n_covariates = n_cov, covariates = cov_names,
               n_years = n_years, n_draws = n_draws, post_seed = post_seed,
               forecast_covariates = fc_cov_note),
  validation = list(truth = "first-stage posterior median rasters (not survey data)", theta = "fixed at full-data mode",
                    completed = completed_keys, failed = failed_keys, frac_default = 0.10, reduced_frac_keys = reduced_keys),
  files = list(rasters = paste0("01_rasters/", prefix, "_2000_2030/"), p_below = "01_rasters/p_below/",
               tables = "02_tables/", metadata = "03_metadata/", model = "04_model/", validation = "05_validation/",
               workbook = paste0(prefix, "_validation_summary.xlsx")),
  reference_threshold = list(threshold = ref_thr, threshold_per1000 = ref_thr * 1000,
                             note = "Not an official SDG target for post-neonatal mortality",
                             output = paste0("p_below per pixel-year = posterior P(rate <= ", ref_thr, ")")),
  license = "CC-BY-4.0 (data)")
writeLines(jsonlite::toJSON(meta_json, pretty = TRUE, auto_unbox = TRUE, null = "null"),
           file.path(meta_dir, "release_metadata.json"))

## reproducibility: copy this notebook (edit rmd_path to where you saved it)
rmd_path <- "04_mortality_5km.Rmd"   # this file, in the project folder
if (file.exists(rmd_path)) file.copy(rmd_path, file.path(release_dir, "06_reproducibility", basename(rmd_path)), overwrite = TRUE)
writeLines(c("PNM pipeline - Post-Neonatal Mortality Ethiopia 2000-2030 (23 covariates)", paste("Generated:", Sys.time()), "",
             "Chunks: 0 setup | 1-6 stage 1 (DHS binomial, 2000-2024) | 7-9 stage 2 (fit, predict to 2030, backup) |",
             "        10 validation + release copy | 11 adjusted calibration | 12 release assembler",
             paste("Cache folder :", cv_cache), paste("Release dir  :", release_dir)),
           file.path(release_dir, "06_reproducibility", "PNM_pipeline.txt"))

cat("\nDONE\nWorkbook:", xlsx_path, "\nREADME  :", file.path(meta_dir, "README.md"), "\n")

#----  Under five  -----

# SETUP: settings, 23 covariates, extraction helpers, raster check
#    (same structure as PNM_pipeline_23cov; only outcome / prefix / output_dir differ)

prefix        <- "U5M"
base_dir      <- file.path(getwd(), "mortality_outputs")
template_path <- file.path(base_dir, "template_5km.tif")
output_dir    <- file.path(base_dir, "SAE_under5_2000_2024")
raster_dir    <- file.path(output_dir, "model", "rasters")   # stage-1 rasters (no prefix)
forecast_dir  <- file.path(output_dir, "forecast")

stopifnot(exists("Final_dhs"), dir.exists(covariate_dir), file.exists(template_path))
for (d in c("validation", "model", "model/rasters", "forecast"))
  dir.create(file.path(output_dir, d), recursive = TRUE, showWarnings = FALSE)
#  settings 
years      <- 2000:2024
n_years    <- length(years)
split_seed <- 123
posterior_seed <- 456
CrI_level  <- 0.95
CrI_probs  <- c((1 - CrI_level) / 2, 1 - (1 - CrI_level) / 2)
min_pixels_to_split     <- 10
n_posterior_draws_cv    <- 100
n_posterior_draws_final <- 200

# Under-five outcome column in Final_dhs.rds (0/1/NA)
outcome_col <- "under5"

# the 23 covariates (identical to PNM) 
A <- function(stem) list(stem = stem, static = FALSE)
S <- function(stem) list(stem = stem, static = TRUE)

cov_spec <- list(
  t2m       = A("ETH_2m_temperature_%d_standardized"),
  chirps    = A("ETH_rainfall_annual_%d_sqrt_standardized"),
  spi3      = A("ETH_SPI3_annual_%d_raw_standardized"),
  pm25      = A("ETH_PM25_%d_log1p_standardized"),
  dust      = A("ETH_DUST_%d_log1p_standardized"),
  O3        = A("ETH_O3_%d_raw_standardized"),
  ntl       = A("ETH_ntl_%d_log1p_standardized"),
  built     = A(c("ETH_BUILT_%d_sqrt_standardized", "ETH_GHSL_BUILT_%d")),
  water     = A("ETH_water_%d_standardized"),
  san       = A("ETH_Wash_%d_log1p_standardized"),
  dpt3      = A("ETH_DPT3_%d_standardized_capped"),
  educ      = A("ETH_education_%d_log1p_standardized"),
  hiv       = A("ETH_HIV_%d_log1p_standardized_capped"),
  slope     = S("eth_slope_log1p_standardized"),
  stunting  = A("ETH_stunting_%d_standardized_capped"),
  diarrhoea = A(c("ETH_deareha_%d_standardized_capped", "ETH_diarrhea_%d")),
  severe_wasting = A("ETH_Severe_wasting_%d_log1p_standardized"),
  ITNuse    = A(c("ETH_ITNuse_%d_standardized", "ETH_ITNuse_%d_log1p_standardized")),
  IRS       = A(c("ETH_IRS_%d_standardized",    "ETH_IRS_%d_log1p_standardized")),
  TravelTimeCities     = S(c("ETH_TravelTimeCities_2015_mean_standardized",
                             "ETH_TravelTimeCities_2015_mean_log1p_standardized",
                             "ETH_TravelTimeCities")),
  TravelTimeHealthcare = S(c("ETH_TravelTimeHealthcare_2020_mean_standardized",
                             "ETH_TravelTimeHealthcare_2020_mean_log1p_standardized",
                             "ETH_TravelTimeHealthcare")),
  PfPR      = A(c("ETH_PfPR_%d_standardized", "ETH_PfPR_%d_log1p_standardized")),
  EBF       = A("ETH_EBF_%d_standardized_capped")
)
cov_names <- names(cov_spec)
stopifnot(length(cov_names) == 23)
static_vars <- names(Filter(function(s) isTRUE(s$static), cov_spec))
annual_vars <- setdiff(cov_names, static_vars)
# template + grid 
template     <- rast(template_path)
n_grid_cells <- ncell(template)
grid_cells   <- seq_len(n_grid_cells)
grid_xy      <- xyFromCell(template, grid_cells); colnames(grid_xy) <- c("x", "y")
# raster lookup + extraction 
all_cov_files <- list.files(covariate_dir, full.names = TRUE, recursive = FALSE)

find_cov_file <- function(variable, year_value = NA_integer_) {
  spec  <- cov_spec[[variable]]
  stems <- if (isTRUE(spec$static)) spec$stem else sprintf(spec$stem, year_value)
  bn <- basename(all_cov_files)
  for (s in stems) {
    hit <- all_cov_files[grepl(paste0("^", s, "\\.tif$"), bn)]
    if (!length(hit))                                   # layer names from 03 (no transform suffix)
      hit <- all_cov_files[grepl(paste0("^", sub("_(raw_|log1p_|sqrt_)?standardized.*$", "", s), "(_|\\.)"), bn)]
    if (!length(hit))
      hit <- all_cov_files[grepl(paste0("^", s), bn) & grepl("\\.tiff?$", bn, ignore.case = TRUE)]
    if (length(hit)) return(hit[1])
  }
  stop("Raster not found: ", variable, " ", year_value, " | tried: ", paste(stems, collapse = " | "))
}

static_cache <- new.env()
aligned_log  <- character(0)
get_cov_values <- function(variable, year_value) {
  spec <- cov_spec[[variable]]
  if (isTRUE(spec$static) && !is.null(static_cache[[variable]])) return(static_cache[[variable]])
  r <- rast(find_cov_file(variable, year_value))
  if (!compareGeom(template, r, stopOnError = FALSE)) {
    if (!(variable %in% aligned_log)) {
      message("Aligning '", variable, "' to the template")
      aligned_log <<- c(aligned_log, variable)
    }
    meth <- if (res(r)[1] < res(template)[1]) "average" else "bilinear"
    r <- project(r, template, method = meth)
    if (!compareGeom(template, r, stopOnError = FALSE))
      stop("Could not align ", variable, " ", year_value, " to the template")
  }
  v <- values(r, mat = FALSE); if (is.matrix(v)) v <- v[, 1]
  rm(r)
  if (isTRUE(spec$static)) static_cache[[variable]] <- v
  v
}
forecast_years <- 2025:2030
all_years      <- c(years, forecast_years)
extract_covariates_year <- function(year_value, cells) {
  cells <- unique(as.integer(cells))
  out <- data.frame(cell = cells)
  for (v in cov_names) out[[v]] <- get_cov_values(v, year_value)[cells]
  stopifnot(nrow(out) == length(cells), identical(out$cell, cells))
  out
}

find_latent_name <- function(base_name, all_names) {
  hits <- grep(paste0("^", base_name, "($|:[0-9]+$|\\.[0-9]+$)"), all_names, value = TRUE)
  if (!length(hits)) NA_character_ else hits[1]
}

make_selection <- function(fe_names, n_field, extra = list())
  c(setNames(rep(list(1), length(fe_names)), fe_names), list(field = 1:n_field), extra)

extract_draws <- function(post, fe_names, n_field) {
  lat <- rownames(post[[1]]$latent)
  fe_match <- vapply(fe_names, find_latent_name, character(1), all_names = lat)
  if (anyNA(fe_match)) stop("Unmatched fixed effects: ", paste(fe_names[is.na(fe_match)], collapse = ", "))
  fe <- sapply(post, function(p) as.numeric(p$latent[fe_match, 1]))
  rownames(fe) <- fe_names
  field_rows <- grep("^field(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$", lat)
  if (length(field_rows) != n_field) stop("Unexpected number of field nodes: ", length(field_rows))
  fm <- sapply(post, function(p) as.numeric(p$latent[field_rows, 1]))
  list(fe = fe, field = fm, lat = lat)
}
pardiso_ok <- FALSE

# check ALL rasters exist (2000-2030) in one go 
chk_all <- rbind(
  expand.grid(variable = annual_vars, year = all_years, stringsAsFactors = FALSE),
  data.frame(variable = static_vars, year = years[1], stringsAsFactors = FALSE))
chk_all$path <- mapply(function(v, y) tryCatch(find_cov_file(v, y), error = function(e) NA_character_),          chk_all$variable, chk_all$year, USE.NAMES = FALSE)
if (anyNA(chk_all$path)) {
  print(chk_all[is.na(chk_all$path), c("variable", "year")])
  stop(sum(is.na(chk_all$path)), " covariate rasters are missing (listed above).")
}
cat("All", nrow(chk_all), "covariate rasters found\n")
forecast_cov_log <- data.frame(year = rep(forecast_years, each = length(annual_vars)),
                               variable = rep(annual_vars, times = length(forecast_years)),
                               source = "raster")
cat("Setup OK | covariates:", length(cov_names), "\n")

#  DHS -> PIXEL x YEAR BINOMIAL DATA + SAME-YEAR COVARIATES
DHS_data <- Final_dhs
if (!outcome_col %in% names(DHS_data))
  stop("Column '", outcome_col, "' not found. Columns: ",
       paste(names(DHS_data), collapse = ", "))
cat("Outcome column used:", outcome_col, "\n")

DHS_data <- DHS_data[, c("longnum", "latnum", "year", outcome_col)]
names(DHS_data)[names(DHS_data) == outcome_col] <- "u5m"
n_all <- nrow(DHS_data)
DHS_data <- DHS_data %>%
  mutate(longnum = as.numeric(longnum), latnum = as.numeric(latnum),
         year = as.integer(year), u5m = as.numeric(u5m)) %>%
  filter(!is.na(u5m), year %in% years, is.finite(longnum), is.finite(latnum),
         longnum >= -180, longnum <= 180, latnum >= -90, latnum <= 90)
cat("Removed", n_all - nrow(DHS_data), "rows; kept", nrow(DHS_data), "\n")
print(table(DHS_data$u5m, useNA = "ifany"))
if (any(!DHS_data$u5m %in% c(0, 1))) stop("Outcome must be coded 0/1.")

DHS_sf <- st_transform(st_as_sf(DHS_data, coords = c("longnum", "latnum"), crs = 4326, remove = FALSE),
                       crs(template))
DHS_data$cell <- cellFromXY(template, crds(vect(DHS_sf)))
DHS_data <- DHS_data %>%
  left_join(data.frame(cell = grid_cells, x = grid_xy[, 1], y = grid_xy[, 2]), by = "cell")
n0 <- nrow(DHS_data)
DHS_data <- DHS_data %>% filter(!is.na(cell), !is.na(x), !is.na(y))
cat("Dropped", n0 - nrow(DHS_data), "observations outside the template; kept", nrow(DHS_data), "\n")

dhs_pix <- DHS_data %>%
  group_by(cell, x, y, year) %>%
  summarise(births = sum(!is.na(u5m)), deaths = sum(u5m, na.rm = TRUE), .groups = "drop") %>%
  filter(births > 0)
stopifnot(!any(dhs_pix$deaths > dhs_pix$births))
cat("Measured pixel-years:", nrow(dhs_pix), "| unique pixels:", n_distinct(dhs_pix$cell), "\n")

## ---- same-year covariates ------------------------------------------------
dhs_cov <- bind_rows(lapply(years, function(yr) {
  cells_yr <- unique(dhs_pix$cell[dhs_pix$year == yr])
  if (!length(cells_yr)) return(NULL)
  cat("Year", yr, "| measured pixels:", length(cells_yr), "\n")
  tmp <- extract_covariates_year(yr, cells_yr); tmp$year <- yr; tmp
}))
stopifnot(nrow(dhs_cov) == nrow(dhs_pix), !anyDuplicated(dhs_cov[, c("cell", "year")]))
dhs_pix_cov <- dhs_pix %>% left_join(dhs_cov, by = c("cell", "year"))
stopifnot(nrow(dhs_pix_cov) == nrow(dhs_pix),
          sum(dhs_pix_cov$births) == sum(dhs_pix$births),
          sum(dhs_pix_cov$deaths) == sum(dhs_pix$deaths))

cat("\nNon-finite values per covariate:\n")
print(sapply(dhs_pix_cov[, cov_names], function(x) sum(!is.finite(x))))

n_before <- nrow(dhs_pix_cov)
dhs_pix_cov <- dhs_pix_cov[complete.cases(dhs_pix_cov[, c("births", "deaths", cov_names)]), ]
cat("Dropped", n_before - nrow(dhs_pix_cov), "pixel-years with a missing covariate; remaining",
    nrow(dhs_pix_cov), "\n")
if ((n_before - nrow(dhs_pix_cov)) / n_before > 0.05)
  warning("More than 5% of pixel-years dropped: check covariates with many NAs above.")

dhs_pix_cov$Intercept  <- 1
year_index <- setNames(seq_along(years), years)
dhs_pix_cov$year_index <- unname(year_index[as.character(dhs_pix_cov$year)])
stopifnot(!anyNA(dhs_pix_cov$year_index))

# prediction coverage (first and last year)
for (yr in c(min(years), max(years))) {
  pd <- extract_covariates_year(yr, grid_cells)
  cat("\nCells with ALL 23 covariates,", yr, ":", sum(complete.cases(pd[, cov_names])), "of", n_grid_cells, "\n")
}

#  STAGE 1: MESH, SPDE, FORMULA, 80/20 SPLIT, VALIDATION MODEL + METRICS
mesh <- inla.mesh.2d(loc = as.matrix(distinct(dhs_pix_cov[, c("x", "y")])),
                     max.edge = c(40000, 150000), cutoff = 10000, offset = c(15000, 40000))
cat("Mesh vertices:", mesh$n, "\n")

spde <- inla.spde2.pcmatern(mesh = mesh, alpha = 2, prior.range = c(50000, 0.5), prior.sigma = c(1, 0.5))
stopifnot(mesh$n == spde$n.spde)
n_field <- spde$n.spde * n_years
cat("Latent field nodes:", n_field, "\n")
if (n_field > 150000 && !pardiso_ok) stop("Latent field too large without PARDISO: coarsen the mesh.")

field_index <- inla.spde.make.index("field", n.spde = spde$n.spde, n.group = n_years)
fe_names    <- c("Intercept", cov_names)

form_final <- as.formula(paste(
  "Y ~ -1 + Intercept +", paste(cov_names, collapse = " + "),
  "+ f(field, model = spde, group = field.group, control.group = list(model = 'ar1'))"))

set.seed(split_seed)
dhs_cv <- dhs_pix_cov %>% mutate(split = "train")
for (yr in years) {
  idx <- which(dhs_cv$year == yr)
  if (length(idx) < min_pixels_to_split) next
  dhs_cv$split[sample(idx, max(1, ceiling(0.20 * length(idx))))] <- "test"
}
dhs_train <- filter(dhs_cv, split == "train"); dhs_test <- filter(dhs_cv, split == "test")
cat("Train:", nrow(dhs_train), "| Test:", nrow(dhs_test), "\n")

make_stack <- function(d, tag) {
  A_m <- inla.spde.make.A(mesh, loc = as.matrix(d[, c("x", "y")]), group = d$year_index, n.group = n_years)
  inla.stack(data = list(Y = d$deaths, Ntrials = d$births), A = list(A_m, 1),
             effects = list(field_index, d[, c("Intercept", cov_names), drop = FALSE]), tag = tag)
}

# validation model 
stack_train <- make_stack(dhs_train, "train")
fit_cv <- tryCatch(
  inla(form_final, family = "binomial",
       Ntrials = inla.stack.data(stack_train)$Ntrials, data = inla.stack.data(stack_train),
       control.predictor = list(A = inla.stack.A(stack_train), compute = FALSE, link = 1),
       control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE, config = TRUE),
       verbose = TRUE, keep = TRUE, num.threads = "4:1"),
  error = function(e) { cat("inla() FAILED:", conditionMessage(e), "\n"); NULL })
if (is.null(fit_cv)) stop("Validation model fit failed.")
if (!is.null(fit_cv$mode$mode.status) && fit_cv$mode$mode.status != 0)
  warning("Validation mode.status = ", fit_cv$mode$mode.status)
saveRDS(fit_cv, file.path(output_dir, "validation", paste0(prefix, "_validation_model.rds")), compress = "gzip")

set.seed(posterior_seed)
post_cv <- inla.posterior.sample(n_posterior_draws_cv, fit_cv,
                                 selection = make_selection(fe_names, n_field))
dr_cv <- extract_draws(post_cv, fe_names, n_field)
rm(post_cv); invisible(gc(verbose = FALSE))

cv_results <- bind_rows(lapply(years, function(yr) {
  sub <- dhs_test %>% filter(year == yr)
  if (!nrow(sub)) return(NULL)
  A_t <- inla.spde.make.A(mesh, loc = as.matrix(sub[, c("x", "y")]),
                          group = rep(year_index[[as.character(yr)]], nrow(sub)), n.group = n_years)
  rate <- plogis(as.matrix(sub[, fe_names]) %*% dr_cv$fe + as.matrix(A_t %*% dr_cv$field))
  obs  <- sub$deaths / sub$births
  lo <- apply(rate, 1, quantile, CrI_probs[1]); hi <- apply(rate, 1, quantile, CrI_probs[2])
  bm <- matrix(sub$births, nrow(sub), ncol(rate))
  pr <- matrix(rbinom(length(rate), size = bm, prob = rate), nrow(sub)) / bm
  plo <- apply(pr, 1, quantile, CrI_probs[1]); phi <- apply(pr, 1, quantile, CrI_probs[2])
  data.frame(cell = sub$cell, year = yr, births = sub$births, deaths = sub$deaths,
             observed_rate = obs, predicted_rate = apply(rate, 1, median),
             lower95 = lo, upper95 = hi, covered = obs >= lo & obs <= hi,
             pred_lower95 = plo, pred_upper95 = phi, pp_covered = obs >= plo & obs <= phi)
}))
stopifnot(nrow(cv_results) == nrow(dhs_test))

wm <- function(v, w) weighted.mean(v, w, na.rm = TRUE)
metrics <- function(d) data.frame(
  n = nrow(d),
  RMSE = sqrt(mean((d$observed_rate - d$predicted_rate)^2)),
  MAE  = mean(abs(d$observed_rate - d$predicted_rate)),
  RMSE_weighted = sqrt(wm((d$observed_rate - d$predicted_rate)^2, d$births)),
  MAE_weighted  = wm(abs(d$observed_rate - d$predicted_rate), d$births),
  correlation = if (nrow(d) > 2 && sd(d$observed_rate) > 0) cor(d$observed_rate, d$predicted_rate) else NA_real_,
  bias = mean(d$predicted_rate - d$observed_rate),
  bias_weighted = wm(d$predicted_rate - d$observed_rate, d$births),
  CrI_coverage_95 = mean(d$covered), predictive_coverage_95 = mean(d$pp_covered))

cv_metrics_overall <- metrics(cv_results)
cv_metrics_by_year <- cv_results %>% group_by(year) %>% group_modify(~ metrics(.x)) %>% ungroup() %>%
  mutate(reliable = n >= 5)
coverage_overall <- data.frame(n = nrow(cv_results), nominal = CrI_level,
                               rate_CrI_coverage = mean(cv_results$covered),
                               predictive_coverage = mean(cv_results$pp_covered))
print(cv_metrics_overall); print(cv_metrics_by_year)

vd <- file.path(output_dir, "validation")
write.csv(cv_results, file.path(vd, paste0(prefix, "_cv_results_pixel_level.csv")), row.names = FALSE)
write.csv(cv_metrics_overall, file.path(vd, paste0(prefix, "_cv_metrics_overall.csv")), row.names = FALSE)
write.csv(cv_metrics_by_year, file.path(vd, paste0(prefix, "_cv_metrics_by_year.csv")), row.names = FALSE)
write.csv(coverage_overall, file.path(vd, paste0(prefix, "_cv_coverage_overall.csv")), row.names = FALSE)
write.csv(cbind(parameter = rownames(fit_cv$summary.hyperpar), fit_cv$summary.hyperpar),
          file.path(vd, paste0(prefix, "_cv_hyperparameters.csv")), row.names = FALSE)
write.csv(data.frame(WAIC = fit_cv$waic$waic, DIC = fit_cv$dic$dic),
          file.path(vd, paste0(prefix, "_cv_information_criteria.csv")), row.names = FALSE)
rm(dr_cv, fit_cv, stack_train); invisible(gc(verbose = FALSE))
#  STAGE 1 FINAL MODEL (100% of data) + FIXED EFFECTS + ALL-PIXEL PREDICTION + RASTERS
stack_final <- make_stack(dhs_pix_cov, "final")
fit_final <- tryCatch(
  inla(form_final, family = "binomial",
       Ntrials = inla.stack.data(stack_final)$Ntrials, data = inla.stack.data(stack_final),
       control.predictor = list(A = inla.stack.A(stack_final), compute = TRUE, link = 1),
       control.compute = list(dic = TRUE, waic = TRUE, config = TRUE),
       verbose = TRUE, keep = TRUE, num.threads = "4:1"),
  error = function(e) { cat("inla() FAILED (final):", conditionMessage(e), "\n"); NULL })
if (is.null(fit_final)) stop("Final model fit failed.")
if (!is.null(fit_final$mode$mode.status) && fit_final$mode$mode.status != 0)
  warning("Final mode.status = ", fit_final$mode$mode.status)
if (any(!is.finite(fit_final$summary.fixed$mean))) stop("Non-finite final fixed effects.")

md <- file.path(output_dir, "model")
write.csv(cbind(parameter = rownames(fit_final$summary.hyperpar), fit_final$summary.hyperpar),
          file.path(md, paste0(prefix, "_final_hyperparameters.csv")), row.names = FALSE)
write.csv(data.frame(WAIC = fit_final$waic$waic, DIC = fit_final$dic$dic),
          file.path(md, paste0(prefix, "_final_information_criteria.csv")), row.names = FALSE)

set.seed(posterior_seed)
post_f <- inla.posterior.sample(n_posterior_draws_final, fit_final,
                                selection = make_selection(fe_names, n_field))
dr <- extract_draws(post_f, fe_names, n_field)
rm(post_f); invisible(gc(verbose = FALSE))

# fixed effects (Bayesian) 
sf_tab <- fit_final$summary.fixed
sf_tab <- sf_tab[match(vapply(fe_names, find_latent_name, character(1), all_names = rownames(sf_tab)),
                       rownames(sf_tab)), , drop = FALSE]
bmed <- apply(dr$fe, 1, median)
blo  <- apply(dr$fe, 1, quantile, 0.025); bhi <- apply(dr$fe, 1, quantile, 0.975)
fixed_final <- data.frame(term = fe_names, beta_mean = sf_tab$mean, beta_median = bmed, beta_sd = sf_tab$sd,
                          beta_lower95 = blo, beta_upper95 = bhi,
                          OR_median = exp(bmed), OR_lower95 = exp(blo), OR_upper95 = exp(bhi),
                          P_beta_gt_0 = rowMeans(dr$fe > 0), row.names = NULL)
fixed_final$P_beta_lt_0 <- 1 - fixed_final$P_beta_gt_0
fixed_final$direction <- ifelse(fixed_final$P_beta_gt_0 > 0.975, "Positive",
                                ifelse(fixed_final$P_beta_lt_0 > 0.975, "Negative", "Inconclusive"))
print(fixed_final, row.names = FALSE)
write.csv(fixed_final, file.path(md, paste0(prefix, "_final_fixed_effects.csv")), row.names = FALSE)

# all-pixel prediction, one year at a time 
predict_all_pixels_year <- function(yr) {
  cat("Predicting", yr, "\n")
  pd <- extract_covariates_year(yr, grid_cells); pd$Intercept <- 1
  X <- as.matrix(pd[, fe_names]); good <- complete.cases(X)
  A_g <- inla.spde.make.A(mesh, loc = grid_xy[good, , drop = FALSE],
                          group = rep(year_index[[as.character(yr)]], sum(good)), n.group = n_years)
  R <- plogis(X[good, , drop = FALSE] %*% dr$fe + as.matrix(A_g %*% dr$field))
  out <- data.frame(cell = grid_cells, year = yr, x = grid_xy[, 1], y = grid_xy[, 2],
                    predicted_rate = NA_real_, lower95 = NA_real_, upper95 = NA_real_, posterior_sd = NA_real_)
  out$predicted_rate[good] <- apply(R, 1, median)
  out$lower95[good] <- apply(R, 1, quantile, CrI_probs[1])
  out$upper95[good] <- apply(R, 1, quantile, CrI_probs[2])
  out$posterior_sd[good] <- apply(R, 1, sd)
  rm(R, A_g, X, pd); invisible(gc(verbose = FALSE))
  out
}
final_predictions <- bind_rows(lapply(years, predict_all_pixels_year))
final_predictions <- final_predictions %>%
  left_join(dhs_pix %>% mutate(observed_rate = deaths / births) %>%
              select(cell, year, births, deaths, observed_rate), by = c("cell", "year"))
final_predictions$raster_cell <- final_predictions$cell
write.csv(final_predictions, gzfile(file.path(md, paste0(prefix, "_model_predictions_2000_2024.csv.gz"))),
          row.names = FALSE)

# stage-1 rasters: UNPREFIXED names so stage 2 (U5M_rate_*.tif) never overwrites its input
successful_years <- sort(unique(final_predictions$year[!is.na(final_predictions$predicted_rate)]))
stat_cols <- c(median = "predicted_rate", lower95 = "lower95", upper95 = "upper95", sd = "posterior_sd")
for (yr in successful_years) {
  d <- final_predictions[final_predictions$year == yr & !is.na(final_predictions$predicted_rate), ]
  for (nm in names(stat_cols)) {
    r <- rast(template, nlyrs = 1); values(r) <- NA_real_
    r[d$cell] <- d[[stat_cols[[nm]]]]
    names(r) <- paste0("rate_", nm, "_", yr)
    writeRaster(r, file.path(raster_dir, paste0("rate_", nm, "_", yr, ".tif")), overwrite = TRUE)
  }
}
r_chk <- rast(file.path(raster_dir, paste0("rate_median_", successful_years[1], ".tif")))
print(global(r_chk, c("min", "max", "mean"), na.rm = TRUE))

annual_summary <- final_predictions %>% group_by(year) %>%
  summarise(n_pixels = sum(!is.na(predicted_rate)), mean_rate = mean(predicted_rate, na.rm = TRUE),
            median_rate = median(predicted_rate, na.rm = TRUE),
            p10 = quantile(predicted_rate, 0.1, na.rm = TRUE), p90 = quantile(predicted_rate, 0.9, na.rm = TRUE),
            mean_lower = mean(lower95, na.rm = TRUE), mean_upper = mean(upper95, na.rm = TRUE), .groups = "drop")
write.csv(annual_summary, file.path(md, paste0(prefix, "_annual_summary_2000_2024.csv")), row.names = FALSE)
print(annual_summary)

saveRDS(list(years = years, cov_names = cov_names, mesh = mesh, spde = spde, year_index = year_index,
             formula = form_final, validation = cv_metrics_overall, validation_by_year = cv_metrics_by_year,
             coverage = coverage_overall, fixed_effects = fixed_final, annual_summary = annual_summary),
        file.path(md, paste0(prefix, "_SAE_objects.rds")), compress = "xz")
writeLines(capture.output(sessionInfo()), file.path(output_dir, paste0(prefix, "_sessionInfo.txt")))
rm(dr, fit_final, stack_final); invisible(gc(verbose = FALSE))
cat("\nSTAGE 1 COMPLETE | Outputs:", output_dir, "\n")

#  STAGE 2 SETUP + FIT: Gaussian on logit(stage-1 median), known precision,
#    static SPDE + RW2 year + SPDE x AR(1) interaction, 23 covariates.
#    REFIT <- FALSE loads U5M_forecast_fit.rds if it exists. Run chunk 0 first.

REFIT <- FALSE  # convert False 
historical_raster_dir <- raster_dir
historical_years <- 2000:2024
years_all       <- 2000:2030
n_years_all     <- length(years_all)
year_index_all  <- setNames(seq_along(years_all), years_all)
dir.create(forecast_dir, recursive = TRUE, showWarnings = FALSE)
theta_start <- c(3.4849, 12.4196, -1.8816, 4.0252, 10.8753, -1.6808, 5.1583)
FIT_MODE <- "fixed" 
load_hist_year <- function(yr) {
  rd <- function(stat) {
    f <- file.path(historical_raster_dir, sprintf("rate_%s_%d.tif", stat, yr))
    if (!file.exists(f)) return(NULL)
    r <- rast(f); stopifnot(compareGeom(template, r, stopOnError = FALSE))
    v <- values(r, mat = FALSE); if (is.matrix(v)) v <- v[, 1]; v
  }
  med <- rd("median"); if (is.null(med)) stop("Missing stage-1 median raster for ", yr)
  sdv <- rd("sd")
  if (is.null(sdv)) {
    lo <- rd("lower95"); hi <- rd("upper95")
    if (is.null(lo) || is.null(hi)) stop("No SD source for ", yr)
    sdv <- pmax((hi - lo) / (2 * 1.96), 1e-6)
  }
  data.frame(cell = grid_cells, year = yr, median_rate = med, sd_rate = sdv)
}

hist_all <- bind_rows(lapply(historical_years, load_hist_year)) %>%
  filter(!is.na(median_rate), median_rate > 1e-6, median_rate < 1 - 1e-6, !is.na(sd_rate), sd_rate > 0) %>%
  mutate(logit_rate = qlogis(median_rate),
         sd_logit   = sd_rate / (median_rate * (1 - median_rate)),
         precision  = 1 / sd_logit^2) %>%
  filter(is.finite(logit_rate), is.finite(precision), precision > 0)

hist_cov <- bind_rows(lapply(historical_years, function(yr) {
  cells_yr <- unique(hist_all$cell[hist_all$year == yr]); if (!length(cells_yr)) return(NULL)
  tmp <- extract_covariates_year(yr, cells_yr); tmp$year <- yr; tmp
}))

dat_pre <- hist_all %>% left_join(hist_cov, by = c("cell", "year"))
cat("NA per covariate:\n"); print(colSums(is.na(dat_pre[, cov_names])))
dat_fit <- dat_pre %>% filter(complete.cases(.[, cov_names])) %>% mutate(Intercept = 1)
rm(dat_pre)
xy_match <- grid_xy[match(dat_fit$cell, grid_cells), , drop = FALSE]
dat_fit$x <- xy_match[, 1]; dat_fit$y <- xy_match[, 2]
dat_fit$year_id <- unname(year_index_all[as.character(dat_fit$year)])
cat("Fitting pixel-years:", nrow(dat_fit), "| unique pixels:", n_distinct(dat_fit$cell), "\n")

mesh <- fmesher::fm_mesh_2d_inla(
  loc = as.matrix(dat_fit %>% select(x, y) %>% distinct()),
  max.edge = c(50000, 200000), cutoff = 25000, offset = c(15000, 60000))
cat("Mesh nodes:", mesh$n, "\n")
spde <- inla.spde2.pcmatern(mesh = mesh, alpha = 2, prior.range = c(50000, 0.5), prior.sigma = c(1, 0.5))
n_sp         <- spde$n.spde
field_index  <- inla.spde.make.index("field",  n.spde = n_sp, n.group = n_years_all)
static_index <- inla.spde.make.index("static", n.spde = n_sp)

form_fc <- as.formula(paste(
  "Y ~ -1 + Intercept +", paste(cov_names, collapse = " + "),
  "+ f(static, model = spde)",
  "+ f(year_id, model = 'rw2', values = 1:", n_years_all,
  ", constr = TRUE, scale.model = TRUE,",
  "  hyper = list(prec = list(prior = 'pc.prec', param = c(1, 0.01))))",
  "+ f(field, model = spde, group = field.group, ngroup =", n_years_all, ",",
  "  control.group = list(model = 'ar1'))"))

fit_path <- file.path(forecast_dir, paste0(prefix, "_forecast_fit.rds"))
if (!REFIT && file.exists(fit_path)) {
  fit <- readRDS(fit_path)
  stopifnot(nrow(fit$summary.random$static) == n_sp, nrow(fit$summary.random$field) == n_sp * n_years_all,
            all(cov_names %in% rownames(fit$summary.fixed)))
  cat("Saved fit loaded and consistent with the rebuilt mesh and 23 covariates.\n")
} else {
  A_field  <- inla.spde.make.A(mesh, loc = as.matrix(dat_fit[, c("x", "y")]),
                               group = dat_fit$year_id, n.group = n_years_all)
  A_static <- inla.spde.make.A(mesh, loc = as.matrix(dat_fit[, c("x", "y")]))
  dat_fit$Y <- dat_fit$logit_rate
  stk <- inla.stack(data = list(Y = dat_fit$Y), A = list(A_field, A_static, 1),
                    effects = list(field_index, static_index,
                                   dat_fit[, c("Intercept", cov_names, "year_id"), drop = FALSE]), tag = "fit")
  inla.setOption(blas.num.threads = 1)
  
  ctrl_mode <- if (FIT_MODE == "fixed") list(theta = theta_start, fixed = TRUE) else
    list(theta = theta_start, restart = TRUE)
  
  fit <- inla(form_fc, family = "gaussian", scale = dat_fit$precision,
              data = inla.stack.data(stk),
              control.predictor = list(A = inla.stack.A(stk), compute = FALSE, link = 1),
              control.compute = list(config = TRUE, save.memory = TRUE),
              control.inla = list(strategy = "gaussian", int.strategy = "eb",
                                  stupid.search = FALSE),
              control.mode = ctrl_mode,
              verbose = TRUE, num.threads = "2:1", safe = FALSE)
  
  if (!is.null(fit$mode$mode.status) && fit$mode$mode.status != 0)
    warning("mode.status = ", fit$mode$mode.status)
  if (length(fit$mode$theta) != 7) fit$mode$theta <- theta_start   # chunks 6-7 read this
  stopifnot(length(fit$mode$theta) == 7)
  saveRDS(fit, fit_path, compress = "xz")
  
  th <- fit$mode$theta
  hp <- if (!is.null(fit$summary.hyperpar) && nrow(fit$summary.hyperpar) > 0)
    cbind(parameter = rownames(fit$summary.hyperpar), fit$summary.hyperpar) else
      data.frame(parameter = c("log_prec_gaussian", "log_range_static", "log_sd_static",
                               "log_prec_rw2", "log_range_field", "log_sd_field", "rho_intern_field"),
                 theta = th,
                 natural = c(exp(th[1:6]), tanh(th[7] / 2)))
  write.csv(hp, file.path(forecast_dir, paste0(prefix, "_forecast_hyperparameters.csv")), row.names = FALSE)
  rm(A_field, A_static, stk); invisible(gc(verbose = FALSE))
}
print(fit$summary.hyperpar)
print(fit$summary.fixed[, c("mean", "sd", "0.025quant", "0.975quant")])

#  POSTERIOR SAMPLING + PREDICTION 2000-2030 + BACKUP (no re-fitting)
# Reference threshold for p_below: SDG 3.2.1 under-five target = 25 per 1,000
fe_names <- c("Intercept", cov_names)  # if continou from starting remove it 
ref_threshold <- 0.025
n_draws       <- 500
post_seed     <- 456
ras_dir       <- historical_raster_dir

selection <- make_selection(fe_names, n_sp * n_years_all,
                            extra = list(static = 1:n_sp, year_id = 1:n_years_all))
set.seed(post_seed)
post <- inla.posterior.sample(n_draws, fit, selection = selection)
lat_names <- rownames(post[[1]]$latent)

fe_match <- vapply(fe_names, find_latent_name, character(1), all_names = lat_names)
if (anyNA(fe_match)) stop("Unmatched fixed effects: ", paste(fe_names[is.na(fe_match)], collapse = ", "))
fe_draws <- sapply(post, function(p) p$latent[fe_match, 1]); rownames(fe_draws) <- fe_names
print(round(cbind(mean = rowMeans(fe_draws), sd = apply(fe_draws, 1, sd)), 4))

field_rows  <- grep("^field(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$",   lat_names)
static_rows <- grep("^static(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$",  lat_names)
ye_rows     <- grep("^year_id(\\[[0-9]+\\]|:[0-9]+|\\.[0-9]+)$", lat_names)
stopifnot(length(field_rows) == n_sp * n_years_all, length(static_rows) == n_sp,
          length(ye_rows) == n_years_all)

static_draws <- vapply(post, function(d) as.numeric(d$latent[static_rows, 1]), numeric(n_sp))
ye_draws     <- t(vapply(post, function(d) as.numeric(d$latent[ye_rows, 1]), numeric(n_years_all)))

rate_draws_for <- function(X, xy, yr_idx) {
  yr_idx <- as.integer(yr_idx)
  A   <- inla.spde.make.A(mesh, loc = as.matrix(xy))
  blk <- field_rows[((yr_idx - 1) * n_sp + 1):(yr_idx * n_sp)]
  Fm  <- vapply(post, function(d) as.numeric(d$latent[blk, 1]), numeric(n_sp))
  eta <- X %*% fe_draws + as.matrix(A %*% Fm) + as.matrix(A %*% static_draws)
  eta <- eta + rep(ye_draws[, yr_idx], each = nrow(X))
  plogis(eta)
}
summ <- function(R) {
  q <- t(apply(R, 1, quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE))
  data.frame(mean = rowMeans(R, na.rm = TRUE), median = q[, 2], lower95 = q[, 1], upper95 = q[, 3],
             sd = apply(R, 1, sd, na.rm = TRUE))
}

predict_year <- function(yr) {
  cat("Predicting", yr, "\n")
  pd <- extract_covariates_year(yr, grid_cells); pd$Intercept <- 1
  X <- as.matrix(pd[, fe_names]); good <- complete.cases(X)
  Rg  <- rate_draws_for(X[good, , drop = FALSE], grid_xy[good, , drop = FALSE], year_index_all[as.character(yr)])
  s_g <- summ(Rg); s_g$p_below <- rowMeans(Rg <= ref_threshold, na.rm = TRUE)
  s <- as.data.frame(matrix(NA_real_, nrow(X), ncol(s_g), dimnames = list(NULL, names(s_g))))
  s[good, ] <- s_g
  list(px = cbind(cell = pd$cell, year = yr, s), nat = colMeans(Rg, na.rm = TRUE))
}

res <- lapply(years_all, predict_year)
px  <- bind_rows(lapply(res, `[[`, "px"))
px$type <- ifelse(px$year > 2024, "forecast", "estimate")
write.csv(forecast_cov_log, file.path(forecast_dir, paste0(prefix, "_forecast_covariate_source.csv")), row.names = FALSE)

write.csv(px, gzfile(file.path(forecast_dir, paste0(prefix, "_pixel_estimates_2000_2030_forecast.csv.gz"))), row.names = FALSE)
nat <- do.call(rbind, lapply(res, `[[`, "nat"))
nat_tbl <- data.frame(year = years_all, type = ifelse(years_all > 2024, "forecast", "estimate"),
                      mean_per1000 = 1000 * rowMeans(nat),
                      lower95_per1000 = 1000 * apply(nat, 1, quantile, 0.025),
                      upper95_per1000 = 1000 * apply(nat, 1, quantile, 0.975))
write.csv(nat_tbl, file.path(forecast_dir, paste0(prefix, "_national_summary_forecast.csv")), row.names = FALSE)
write.csv(px %>% filter(year %in% 2025:2030),
          gzfile(file.path(forecast_dir, paste0(prefix, "_forecast_2025_2030_forecast.csv.gz"))), row.names = FALSE)
print(nat_tbl)

for (stat_col in c("median", "lower95", "upper95", "sd")) {
  lyr <- lapply(years_all, function(yr) {
    r <- rast(template, nlyrs = 1); values(r) <- px[[stat_col]][px$year == yr]
    names(r) <- sprintf("%s_rate_%s_%d", prefix, stat_col, yr)
    writeRaster(r, file.path(ras_dir, paste0(names(r), ".tif")), overwrite = TRUE); r
  })
  writeRaster(rast(lyr), file.path(ras_dir, sprintf("%s_rate_%s_2000_2030.tif", prefix, stat_col)), overwrite = TRUE)
}

# backup of stage-2 objects  
backup_dir <- file.path(forecast_dir, "backup_first_stage")
dir.create(backup_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(dat_fit,  file.path(backup_dir, "dat_fit_first_stage.rds"))
saveRDS(mesh,     file.path(backup_dir, "mesh.rds"))
saveRDS(hist_all, file.path(backup_dir, "hist_all.rds"))
saveRDS(px,       file.path(backup_dir, "px_pixel_estimates.rds"))
saveRDS(nat,      file.path(backup_dir, "nat_draws_unweighted.rds"))
saveRDS(list(grid_cells = grid_cells, grid_xy = grid_xy, cov_names = cov_names,
             year_index_all = year_index_all, years_all = years_all, n_sp = n_sp,
             n_years_all = n_years_all, field_rows = field_rows, static_rows = static_rows,
             ye_rows = ye_rows, sdg_target = ref_threshold, n_draws = n_draws, post_seed = post_seed),
        file.path(backup_dir, "model_index_objects.rds"))
saveRDS(post, file.path(backup_dir, "post_500_draws.rds"), compress = "xz")
writeLines(capture.output(sessionInfo()), file.path(backup_dir, "sessionInfo.txt"))
writeLines(c(paste("INLA version:", as.character(packageVersion("INLA"))), paste("R:", R.version.string),
             paste("Seed:", post_seed), paste("n_draws:", n_draws), paste("threshold:", ref_threshold),
             paste("mesh nodes:", mesh$n), paste("covariates:", paste(cov_names, collapse = ", ")),
             paste("Saved:", Sys.time())), file.path(backup_dir, "run_info.txt"))
chk <- readRDS(file.path(backup_dir, "dat_fit_first_stage.rds"))
stopifnot(nrow(chk) == nrow(dat_fit), identical(names(chk), names(dat_fit)))
stopifnot(readRDS(file.path(backup_dir, "mesh.rds"))$n == mesh$n)
cat("\nDone. Tables:", forecast_dir, "| Rasters:", ras_dir, "\n")

#  VALIDATION + RELEASE PIPELINE (U5M, 23 covariates, 2000-2030 model)
# Run in a FRESH R session AFTER chunk 5. New cache folder (U5M_v2): the old U5M
# cached CV fits belong to the old 11-covariate model without interaction.

suppressPackageStartupMessages({ library(INLA); library(terra); library(sf); library(dplyr); library(tidyr) })
inla.setOption(blas.num.threads = 1L)
inla.setOption(num.threads      = "1:1")
prefix              <- "U5M"
diag_verbose        <- FALSE
copy_fit_to_release <- TRUE

base_dir              <- file.path(getwd(), "mortality_outputs")
template_path         <- file.path(base_dir, "template_5km.tif")
output_dir            <- file.path(base_dir, "SAE_under5_2000_2024")
historical_raster_dir <- file.path(output_dir, "model", "rasters")
forecast_dir          <- file.path(output_dir, "forecast")
backup_dir            <- file.path(forecast_dir, "backup_first_stage")
release_dir           <- file.path(forecast_dir, "FINAL_RELEASE")
val_dir               <- file.path(release_dir, "05_validation")
cv_cache              <- file.path(base_dir, "covariate", "RESAM_metadata", "cv_cache", paste0(prefix, "_v2"))

need <- c(file.path(backup_dir, c("dat_fit_first_stage.rds", "mesh.rds", "px_pixel_estimates.rds",
                                  "model_index_objects.rds")),
          file.path(forecast_dir, paste0(prefix, "_forecast_fit.rds")), template_path)
miss <- need[!file.exists(need)]
if (length(miss)) stop("Missing saved files:\n", paste(miss, collapse = "\n"))

release_dirs <- file.path(release_dir, c(
  "01_rasters", "01_rasters/p_below", paste0("01_rasters/", prefix, "_2000_2030"),
  "02_tables", "03_metadata", "04_model", "05_validation", "05_validation/cv_loyo",
  "05_validation/cv_kfold", "05_validation/cv_random_split", "05_validation/calibration",
  "05_validation/coefficient_stability", "05_validation/sensitivity", "05_validation/region_agreement",
  "06_reproducibility", "07_documentation"))
for (d in c(release_dir, release_dirs, cv_cache)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

dat_fit <- readRDS(file.path(backup_dir, "dat_fit_first_stage.rds"))
mesh    <- readRDS(file.path(backup_dir, "mesh.rds"))
px      <- readRDS(file.path(backup_dir, "px_pixel_estimates.rds"))
idx_obj <- readRDS(file.path(backup_dir, "model_index_objects.rds"))
list2env(idx_obj, envir = globalenv())      # cov_names, years_all, n_sp, sdg_target, ...
stopifnot(exists("sdg_target"), length(cov_names) == 23)

fit <- readRDS(file.path(forecast_dir, paste0(prefix, "_forecast_fit.rds")))
theta_main      <- fit$mode$theta
fit_mode_status <- fit$mode$mode.status
stopifnot(length(theta_main) == 7, nrow(fit$summary.random$static) == n_sp, mesh$n == n_sp,
          all(cov_names %in% rownames(fit$summary.fixed)))
rm(fit); invisible(gc(verbose = FALSE))

dataset_version <- "v1.0.0"
dataset_title   <- "Ethiopia 5-km Under-Five Mortality Estimates and Forecasts, 2000-2030"
estimate_years  <- 2000:2024
forecast_years  <- 2025:2030
template_final  <- rast(template_path)
n_years_all     <- length(years_all)

px <- px %>% mutate(type = case_when(year %in% estimate_years ~ "estimate",
                                     year %in% forecast_years ~ "forecast", TRUE ~ NA_character_))
stopifnot(all(!is.na(px$type)))

spde <- inla.spde2.pcmatern(mesh = mesh, alpha = 2, prior.range = c(50000, 0.5), prior.sigma = c(1, 0.5))
stopifnot(spde$n.spde == n_sp)

# CV settings 
cv_test_max      <- 2000
cv_frac_default  <- 0.10
## fits that crashed at 0.10 in the earlier U5M run use 5% of cells (stored in train_cell_frac).
## With 23 covariates other fits may crash too; add their keys here if so.
cv_frac_override <- c(loyo_2024 = 0.05, kfold_3 = 0.05, random_split = 0.05)
frac_for <- function(key) if (key %in% names(cv_frac_override)) unname(cv_frac_override[key]) else cv_frac_default
cv_loyo_seed     <- 1
cv_loyo_years    <- c(2000, 2008, 2016, 2024)
cv_kfold_K       <- 3
cv_kfold_seed    <- 1
cv_kfold_block_m <- 100000
cv_rs_train_frac <- 0.80
cv_rs_seed       <- 1

sens_drop_covs <- intersect(c("educ", "ntl", "built", "pm25"), cov_names)
sens_scenarios <- list(baseline = list(), prec_cap_99 = list(prec_cap_q = 0.99), prec_cap_95 = list(prec_cap_q = 0.95))
for (cvn in sens_drop_covs) sens_scenarios[[paste0("drop_", cvn)]] <- list(drop_cov = cvn)

cat("Loaded | pixel-years:", nrow(dat_fit), "| mesh nodes:", mesh$n, "| mode status:", fit_mode_status,
    "| covariates:", length(cov_names), "| threshold:", sdg_target, "\n")

#  helpers  
`%||%` <- function(a, b) if (is.null(a)) b else a

make_formula <- function(covs_use, spde_obj) {
  f <- as.formula(paste(
    "Y ~ -1 + Intercept +", paste(covs_use, collapse = " + "),
    "+ f(static, model = spde)",
    "+ f(year_id, model = 'rw2', values = 1:", n_years_all,
    ", constr = TRUE, scale.model = TRUE,",
    "  hyper = list(prec = list(prior = 'pc.prec', param = c(1, 0.01))))",
    "+ f(field, model = spde, group = field.group, ngroup =", n_years_all, ",",
    "  control.group = list(model = 'ar1'))"))
  env <- new.env(parent = globalenv()); env$spde <- spde_obj
  environment(f) <- env
  f
}
safe_inla <- function(args) do.call(inla, args)

thin_train <- function(d, frac, seed = 1) {
  if (frac >= 1) return(d)
  set.seed(seed); cl <- unique(d$cell)
  d[d$cell %in% sample(cl, ceiling(frac * length(cl))), ]
}
plot_pit <- function(pit, file, title) {
  pit <- pit[is.finite(pit)]; if (length(pit) < 5) return(invisible(NULL))
  png(file, width = 800, height = 600)
  hist(pit, breaks = 20, col = "steelblue", main = title, xlab = "PIT")
  abline(h = length(pit) / 20, col = "red", lty = 2); dev.off()
}

refit_eval <- function(d_train, d_test, mesh_use = mesh, spde_use = spde, covs_use = cov_names,
                       test_max = cv_test_max, return_rows = TRUE, seed = 1) {
  if (nrow(d_test) > test_max) { set.seed(seed); d_test <- d_test[sample(nrow(d_test), test_max), ] }
  n_sp_use <- spde_use$n.spde
  fi <- inla.spde.make.index("field",  n.spde = n_sp_use, n.group = n_years_all)
  si <- inla.spde.make.index("static", n.spde = n_sp_use)
  
  xy_tr <- as.matrix(d_train[, c("x", "y")])
  stack_tr <- inla.stack(
    data = list(Y = d_train$logit_rate),
    A = list(inla.spde.make.A(mesh_use, loc = xy_tr, group = d_train$year_id, n.group = n_years_all),
             inla.spde.make.A(mesh_use, loc = xy_tr), 1),
    effects = list(fi, si, d_train[, c("Intercept", covs_use, "year_id"), drop = FALSE]), tag = "train")
  xy_te <- as.matrix(d_test[, c("x", "y")])
  stack_te <- inla.stack(
    data = list(Y = rep(NA_real_, nrow(d_test))),
    A = list(inla.spde.make.A(mesh_use, loc = xy_te, group = d_test$year_id, n.group = n_years_all),
             inla.spde.make.A(mesh_use, loc = xy_te), 1),
    effects = list(fi, si, d_test[, c("Intercept", covs_use, "year_id"), drop = FALSE]), tag = "test")
  stack_all <- inla.stack(stack_tr, stack_te)
  scale_all <- c(d_train$precision, rep(1, nrow(d_test)))
  rm(stack_tr, stack_te); invisible(gc(verbose = FALSE))
  
  fit_obj <- safe_inla(list(
    formula = make_formula(covs_use, spde_use), family = "gaussian", scale = scale_all,
    data = inla.stack.data(stack_all),
    control.predictor = list(A = inla.stack.A(stack_all), compute = TRUE),
    control.compute = list(config = FALSE, dic = FALSE, waic = FALSE, cpo = FALSE, save.memory = TRUE),
    control.inla = list(strategy = "gaussian", int.strategy = "eb"),
    control.mode = list(theta = theta_main, fixed = TRUE),
    verbose = diag_verbose, num.threads = "1:1", safe = FALSE))
  
  idx_te   <- inla.stack.index(stack_all, "test")$data
  mu_logit <- fit_obj$summary.fitted.values$mean[idx_te]
  sd_logit <- fit_obj$summary.fitted.values$sd[idx_te]
  lo_logit <- fit_obj$summary.fitted.values$`0.025quant`[idx_te]
  hi_logit <- fit_obj$summary.fitted.values$`0.975quant`[idx_te]
  mu <- plogis(mu_logit); lo <- plogis(lo_logit); hi <- plogis(hi_logit)
  
  y_obs <- d_test$median_rate
  pit   <- pnorm(qlogis(y_obs), mean = mu_logit, sd = sd_logit)
  fixed <- data.frame(parameter = rownames(fit_obj$summary.fixed), fit_obj$summary.fixed, check.names = FALSE)
  
  ok     <- is.finite(mu) & is.finite(y_obs)
  pit_ok <- pit[ok & is.finite(pit)]
  ks <- if (length(pit_ok) > 5) suppressWarnings(ks.test(pit_ok, "punif")) else list(statistic = NA_real_, p.value = NA_real_)
  cov_at <- function(level) {
    z <- qnorm(0.5 + level / 2); yl <- qlogis(y_obs)
    mean(yl[ok] >= (mu_logit - z * sd_logit)[ok] & yl[ok] <= (mu_logit + z * sd_logit)[ok])
  }
  metrics <- data.frame(
    n = sum(ok), bias_per1000 = 1000 * mean(mu[ok] - y_obs[ok]), MAE_per1000 = 1000 * mean(abs(mu[ok] - y_obs[ok])),
    RMSE_per1000 = 1000 * sqrt(mean((mu[ok] - y_obs[ok])^2)), CRPS_per1000 = NA_real_,
    cov50 = cov_at(0.50), cov80 = cov_at(0.80), cov95 = mean(y_obs[ok] >= lo[ok] & y_obs[ok] <= hi[ok]),
    pit_mean = mean(pit_ok), pit_var = var(pit_ok), pit_ks = unname(ks$statistic), pit_ks_p = unname(ks$p.value),
    row.names = NULL)
  
  out <- list(metrics = metrics, pit = pit, fixed = fixed, rows = NULL)
  if (return_rows) out$rows <- data.frame(cell = d_test$cell, year = d_test$year, obs = y_obs, pred = mu, lo = lo, hi = hi)
  rm(fit_obj, stack_all); invisible(gc(verbose = FALSE))
  out
}

val_status <- data.frame(key = character(), status = character(), train_cell_frac = numeric(), stringsAsFactors = FALSE)
log_status <- function(key, status, frac) val_status[nrow(val_status) + 1, ] <<- list(key, status, frac)

run_cached <- function(key, fn) {
  f <- file.path(cv_cache, paste0(key, ".rds"))
  if (file.exists(f)) {
    message("[cache] ", key); out <- readRDS(f)
    log_status(key, "cached", out$metrics$train_cell_frac[1] %||% NA_real_); return(out)
  }
  message("[run] ", key, "  ", format(Sys.time(), "%H:%M:%S"))
  out <- tryCatch(fn(), error = function(e) { message("[FAILED] ", key, ": ", conditionMessage(e)); NULL })
  if (!is.null(out)) { saveRDS(out, f); log_status(key, "ok", out$metrics$train_cell_frac[1]) }
  else log_status(key, "FAILED", frac_for(key))
  invisible(gc(verbose = FALSE)); out
}

eval_scheme <- function(key, d_train_full, d_test, seed = 1, test_max = cv_test_max, return_rows = TRUE, ...) {
  frac <- frac_for(key)
  r <- refit_eval(thin_train(d_train_full, frac = frac, seed = seed), d_test,
                  test_max = test_max, return_rows = return_rows, seed = seed, ...)
  r$metrics$train_cell_frac <- frac; r
}
cat("Helpers loaded OK\n")

#  temporal backtest 
message("\n=== TEMPORAL BACKTEST ===")
bt_train_end <- 2019
r_bt <- run_cached("backtest_2019", function()
  eval_scheme("backtest_2019", dat_fit[dat_fit$year <= bt_train_end, ], dat_fit[dat_fit$year > bt_train_end, ],
              test_max = 5000))
if (!is.null(r_bt)) {
  bt <- r_bt$rows %>% mutate(horizon = year - bt_train_end)
  bt_sum <- bt %>% group_by(horizon) %>%
    summarise(year = first(year), bias_per1000 = 1000 * mean(pred - obs, na.rm = TRUE),
              MAE_per1000 = 1000 * mean(abs(pred - obs), na.rm = TRUE),
              RMSE_per1000 = 1000 * sqrt(mean((pred - obs)^2, na.rm = TRUE)),
              coverage95 = mean(obs >= lo & obs <= hi, na.rm = TRUE),
              n = sum(complete.cases(obs, pred, lo, hi)), .groups = "drop")
  write.csv(bt, file.path(val_dir, paste0(prefix, "_backtest_pixel_results_2020_2024.csv")), row.names = FALSE)
  write.csv(bt_sum, file.path(val_dir, paste0(prefix, "_backtest_2020_2024.csv")), row.names = FALSE)
  print(bt_sum)
}

#   LOYO  
message("\n=== LEAVE-ONE-YEAR-OUT CV ===")
loyo_res <- list()
for (yr in cv_loyo_years) {
  key <- paste0("loyo_", yr); t0 <- Sys.time()
  loyo_res[[as.character(yr)]] <- run_cached(key, function() {
    r <- eval_scheme(key, dat_fit[dat_fit$year != yr, ], dat_fit[dat_fit$year == yr, ], seed = cv_loyo_seed)
    r$metrics$year <- yr; r })
  cat("   ", yr, " done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min\n", sep = "")
}
loyo_res <- loyo_res[!vapply(loyo_res, is.null, logical(1))]
if (length(loyo_res) > 0) {
  loyo_tab <- bind_rows(lapply(loyo_res, function(x) x$metrics))
  write.csv(loyo_tab, file.path(val_dir, "cv_loyo", "cv_loyo_metrics.csv"), row.names = FALSE)
  loyo_fixed <- bind_rows(lapply(names(loyo_res), function(y) cbind(year = as.integer(y), loyo_res[[y]]$fixed)))
  write.csv(loyo_fixed, file.path(val_dir, "cv_loyo", "cv_loyo_fixed_effects.csv"), row.names = FALSE)
  plot_pit(unlist(lapply(loyo_res, function(x) x$pit)), file.path(val_dir, "cv_loyo", "cv_loyo_pit.png"), "LOYO CV - PIT")
  print(loyo_tab)
}

#   spatial block k-fold 
message("\n=== K-FOLD SPATIAL CV ===")
set.seed(cv_kfold_seed)
xy_all     <- as.matrix(dat_fit[, c("x", "y")])
block_id   <- paste(floor(xy_all[, 1] / cv_kfold_block_m), floor(xy_all[, 2] / cv_kfold_block_m), sep = "_")
blocks     <- unique(block_id)
block_fold <- sample(rep(seq_len(cv_kfold_K), length.out = length(blocks))); names(block_fold) <- blocks
fold_vec   <- as.integer(block_fold[block_id]); rm(xy_all, block_id)

kfold_res <- list()
for (k in seq_len(cv_kfold_K)) {
  key <- paste0("kfold_", k); t0 <- Sys.time()
  kfold_res[[as.character(k)]] <- run_cached(key, function() {
    r <- eval_scheme(key, dat_fit[fold_vec != k, ], dat_fit[fold_vec == k, ], seed = cv_kfold_seed)
    r$metrics$fold <- k; r })
  cat("   fold ", k, " done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min\n", sep = "")
}
kfold_res <- kfold_res[!vapply(kfold_res, is.null, logical(1))]
if (length(kfold_res) > 0) {
  kfold_tab <- bind_rows(lapply(kfold_res, function(x) x$metrics))
  write.csv(kfold_tab, file.path(val_dir, "cv_kfold", "cv_kfold_metrics.csv"), row.names = FALSE)
  plot_pit(unlist(lapply(kfold_res, function(x) x$pit)), file.path(val_dir, "cv_kfold", "cv_kfold_pit.png"), "K-fold CV - PIT")
  print(kfold_tab)
}

#   random split  
message("\n=== RANDOM-SPLIT CV ===")
set.seed(cv_rs_seed)
cells_all   <- unique(dat_fit$cell)
cells_train <- sample(cells_all, size = floor(cv_rs_train_frac * length(cells_all)))
mask_train  <- dat_fit$cell %in% cells_train
rs_res <- run_cached("random_split", function()
  eval_scheme("random_split", dat_fit[mask_train, ], dat_fit[!mask_train, ], seed = cv_rs_seed))
if (!is.null(rs_res)) {
  write.csv(rs_res$metrics, file.path(val_dir, "cv_random_split", "cv_random_split_metrics.csv"), row.names = FALSE)
  plot_pit(rs_res$pit, file.path(val_dir, "cv_random_split", "cv_random_split_pit.png"), "Random-split CV - PIT")
  print(rs_res$metrics)
}

#   calibration + coefficient stability 
cal_rows <- list()
if (exists("loyo_tab"))  cal_rows[["loyo"]]         <- loyo_tab
if (exists("kfold_tab")) cal_rows[["kfold"]]        <- kfold_tab
if (!is.null(rs_res))    cal_rows[["random_split"]] <- rs_res$metrics
if (length(cal_rows) > 0) {
  cal_all <- bind_rows(cal_rows, .id = "scheme")
  write.csv(cal_all, file.path(val_dir, "calibration", "calibration_all_schemes.csv"), row.names = FALSE)
  cal_summary <- cal_all %>% group_by(scheme) %>%
    summarise(n_mean = mean(n, na.rm = TRUE), bias_mean = mean(bias_per1000, na.rm = TRUE),
              MAE_mean = mean(MAE_per1000, na.rm = TRUE), RMSE_mean = mean(RMSE_per1000, na.rm = TRUE),
              cov50_mean = mean(cov50, na.rm = TRUE), cov80_mean = mean(cov80, na.rm = TRUE),
              cov95_mean = mean(cov95, na.rm = TRUE), pit_ks_mean = mean(pit_ks, na.rm = TRUE), .groups = "drop")
  write.csv(cal_summary, file.path(val_dir, "calibration", "calibration_summary.csv"), row.names = FALSE)
  print(cal_summary)
}
if (exists("loyo_fixed") && nrow(loyo_fixed) > 0) {
  coef_stab <- loyo_fixed %>% group_by(parameter) %>%
    summarise(mean_est = mean(mean, na.rm = TRUE), sd_est = sd(mean, na.rm = TRUE),
              min_est = min(mean, na.rm = TRUE), max_est = max(mean, na.rm = TRUE), .groups = "drop")
  write.csv(coef_stab, file.path(val_dir, "coefficient_stability", "cv_loyo_coefficient_stability.csv"), row.names = FALSE)
  print(coef_stab)
}

#   sensitivity 
message("\n=== SENSITIVITY ANALYSIS ===")
sens_eval <- function(scenario_name, cfg) {
  key <- paste0("sens_", scenario_name)
  run_cached(key, function() {
    covs_use  <- setdiff(cov_names, cfg$drop_cov %||% character(0))
    d_tr_full <- dat_fit[dat_fit$year <= 2019, ]
    d_te      <- dat_fit[dat_fit$year >  2019, ]
    if (!is.null(cfg$prec_cap_q)) {
      cap <- quantile(d_tr_full$precision, cfg$prec_cap_q, na.rm = TRUE)
      d_tr_full$precision <- pmin(d_tr_full$precision, cap)
    }
    r <- eval_scheme(key, d_tr_full, d_te, seed = 1, test_max = 2000, covs_use = covs_use)
    r$metrics$scenario <- scenario_name; r })
}
sens_res <- list()
for (nm in names(sens_scenarios)) { cat("  scenario:", nm, "\n"); sens_res[[nm]] <- sens_eval(nm, sens_scenarios[[nm]]) }
sens_res <- sens_res[!vapply(sens_res, is.null, logical(1))]
if (length(sens_res) > 0) {
  sens_tab <- bind_rows(lapply(sens_res, function(x) x$metrics))
  write.csv(sens_tab, file.path(val_dir, "sensitivity", "sensitivity_metrics.csv"), row.names = FALSE)
  print(sens_tab)
}

#   national agreement + consolidated  
summ_rows <- function(r, label) r$rows %>% summarise(
  scheme = label, nat_obs = mean(obs, na.rm = TRUE), nat_pred = mean(pred, na.rm = TRUE),
  nat_bias = nat_pred - nat_obs, n = sum(complete.cases(obs, pred)))
reg_rows <- list()
for (y in names(loyo_res))  if (!is.null(loyo_res[[y]]$rows))  reg_rows[[paste0("loyo_", y)]]  <- summ_rows(loyo_res[[y]],  paste0("loyo_", y))
for (k in names(kfold_res)) if (!is.null(kfold_res[[k]]$rows)) reg_rows[[paste0("kfold_", k)]] <- summ_rows(kfold_res[[k]], paste0("kfold_", k))
if (length(reg_rows) > 0) {
  reg_tab <- bind_rows(reg_rows)
  write.csv(reg_tab, file.path(val_dir, "region_agreement", "region_agreement.csv"), row.names = FALSE)
  print(reg_tab)
}
val_summary <- list()
if (exists("loyo_tab"))  val_summary[["LOYO"]]         <- loyo_tab
if (exists("kfold_tab")) val_summary[["K-fold"]]       <- kfold_tab
if (!is.null(rs_res))    val_summary[["Random split"]] <- rs_res$metrics
if (length(val_summary) > 0) {
  consolidated <- bind_rows(lapply(names(val_summary), function(nm) {
    df <- val_summary[[nm]]
    data.frame(scheme = nm, n_fits = nrow(df), n_mean = mean(df$n), bias_per1000 = mean(df$bias_per1000),
               MAE_per1000 = mean(df$MAE_per1000), RMSE_per1000 = mean(df$RMSE_per1000), cov50 = mean(df$cov50),
               cov80 = mean(df$cov80), cov95 = mean(df$cov95), pit_ks = mean(df$pit_ks), stringsAsFactors = FALSE)
  }))
  write.csv(consolidated, file.path(val_dir, "validation_summary_all_schemes.csv"), row.names = FALSE)
  print(consolidated)
}
write.csv(val_status, file.path(val_dir, "validation_status.csv"), row.names = FALSE)
print(val_status)

#  rasters + tables -> release 
dst_forecast_dir <- file.path(release_dir, "01_rasters", paste0(prefix, "_2000_2030"))
ff <- list.files(historical_raster_dir, pattern = paste0("^", prefix, "_rate_.*\\.tif$"), full.names = TRUE)
if (length(ff)) {
  for (f in ff) file.copy(f, file.path(dst_forecast_dir, basename(f)), overwrite = TRUE)
  cat("Copied", length(ff), "rasters\n")
  if (length(ff) != 128) warning("Expected 128 rasters (4 stats x 31 years + 4 stacks); found ", length(ff))
} else warning("No ", prefix, "_rate_*.tif found in ", historical_raster_dir)

pb_dir  <- file.path(release_dir, "01_rasters", "p_below")
thr_lab <- sprintf("%dper1000", round(sdg_target * 1000))
for (yr in years_all) {
  r <- rast(template_final, nlyrs = 1); values(r) <- px$p_below[px$year == yr]
  names(r) <- sprintf("%s_p_below_%s_%d", prefix, thr_lab, yr)
  writeRaster(r, file.path(pb_dir, paste0(names(r), ".tif")), overwrite = TRUE)
}
src_tables <- c(list.files(file.path(output_dir, "model"), pattern = "\\.csv(\\.gz)?$", full.names = TRUE),
                list.files(forecast_dir, pattern = "\\.csv(\\.gz)?$", full.names = TRUE))
for (f in src_tables) file.copy(f, file.path(release_dir, "02_tables", basename(f)), overwrite = TRUE)
if (copy_fit_to_release)
  file.copy(file.path(forecast_dir, paste0(prefix, "_forecast_fit.rds")),
            file.path(release_dir, "04_model", paste0(prefix, "_forecast_fit.rds")), overwrite = TRUE)

message("\nPIPELINE FINISHED | Completed: ", sum(val_status$status != "FAILED"),
        " | Failed: ", sum(val_status$status == "FAILED"), " | Release: ", release_dir)

#  ADJUSTED CALIBRATION (adds observation noise) + RELEASE ASSEMBLER
#    Run AFTER chunk 6 (needs its CV cache).

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(jsonlite) })
if (!requireNamespace("writexl", quietly = TRUE)) install.packages("writexl")
library(writexl)

prefix          <- "U5M"
dataset_title   <- "Ethiopia 5-km Under-Five Mortality Estimates and Forecasts, 2000-2030"
dataset_version <- "v1.0.0"
country         <- "Ethiopia"

base_dir     <- file.path(getwd(), "mortality_outputs")
output_dir   <- file.path(base_dir, "SAE_under5_2000_2024")
forecast_dir <- file.path(output_dir, "forecast")
backup_dir   <- file.path(forecast_dir, "backup_first_stage")
release_dir  <- file.path(forecast_dir, "FINAL_RELEASE")
val_dir      <- file.path(release_dir, "05_validation")
meta_dir     <- file.path(release_dir, "03_metadata")
cv_cache     <- file.path(base_dir, "covariate", "RESAM_metadata", "cv_cache", paste0(prefix, "_v2"))
dir.create(file.path(val_dir, "calibration"), recursive = TRUE, showWarnings = FALSE)
dir.create(meta_dir, recursive = TRUE, showWarnings = FALSE)

## adjusted calibration 
files <- list.files(cv_cache, "\\.rds$", full.names = TRUE)
if (!length(files)) stop("CV cache empty: ", cv_cache, " - run chunk 6 first.")
cat("Found", length(files), "cached CV fits\n")

dat_fit <- readRDS(file.path(backup_dir, "dat_fit_first_stage.rds"))
prec    <- dat_fit[, c("cell", "year", "precision")]
fit     <- readRDS(file.path(forecast_dir, paste0(prefix, "_forecast_fit.rds")))
tau     <- exp(fit$mode$theta[1])                 # Gaussian observation precision
rm(fit, dat_fit)

recalc <- function(f) {
  r <- readRDS(f); if (is.null(r$rows)) return(NULL)
  d  <- left_join(r$rows, prec, by = c("cell", "year"))
  ok <- is.finite(d$obs) & d$obs > 0 & d$obs < 1 & is.finite(d$precision)
  mu    <- qlogis(d$pred)
  s_lat <- (qlogis(d$hi) - qlogis(d$lo)) / (2 * qnorm(0.975))
  s     <- sqrt(s_lat^2 + 1 / (tau * d$precision))
  y     <- qlogis(d$obs)
  cov   <- function(l) mean((abs(y - mu) <= qnorm(0.5 + l / 2) * s)[ok])
  pit   <- pnorm(y, mu, s)[ok]
  data.frame(key = sub("\\.rds$", "", basename(f)), n = sum(ok), cov50 = cov(0.5), cov80 = cov(0.8),
             cov95 = cov(0.95), pit_var = var(pit),
             pit_ks = unname(suppressWarnings(ks.test(pit, "punif"))$statistic))
}
adj <- bind_rows(lapply(files, recalc))
adj$scheme <- case_when(grepl("^loyo", adj$key) ~ "loyo", grepl("^kfold", adj$key) ~ "kfold",
                        adj$key == "random_split" ~ "random_split", adj$key == "backtest_2019" ~ "backtest",
                        TRUE ~ "sensitivity")
adj_sum <- adj %>% group_by(scheme) %>%
  summarise(n_fits = n(), cov50 = mean(cov50), cov80 = mean(cov80), cov95 = mean(cov95),
            pit_var = mean(pit_var), .groups = "drop")
print(adj); print(adj_sum)
write.csv(adj,     file.path(val_dir, "calibration", "calibration_adjusted.csv"), row.names = FALSE)
write.csv(adj_sum, file.path(val_dir, "calibration", "calibration_adjusted_summary.csv"), row.names = FALSE)

##  release assembler 
idx        <- readRDS(file.path(backup_dir, "model_index_objects.rds"))
cov_names  <- idx$cov_names; n_cov <- length(cov_names)
n_mesh     <- idx$n_sp; ref_thr <- idx$sdg_target
n_draws    <- idx$n_draws; post_seed <- idx$post_seed; n_years <- idx$n_years_all
thr_lab    <- sprintf("%d per 1,000", round(ref_thr * 1000))

read_csv_safe <- function(path) if (!file.exists(path)) NULL else tryCatch(read.csv(path, stringsAsFactors = FALSE), error = function(e) NULL)

tbl_status      <- read_csv_safe(file.path(val_dir, "validation_status.csv"))
tbl_backtest    <- read_csv_safe(file.path(val_dir, paste0(prefix, "_backtest_2020_2024.csv")))
tbl_loyo        <- read_csv_safe(file.path(val_dir, "cv_loyo", "cv_loyo_metrics.csv"))
tbl_kfold       <- read_csv_safe(file.path(val_dir, "cv_kfold", "cv_kfold_metrics.csv"))
tbl_rsplit      <- read_csv_safe(file.path(val_dir, "cv_random_split", "cv_random_split_metrics.csv"))
tbl_cal_summary <- read_csv_safe(file.path(val_dir, "calibration", "calibration_summary.csv"))
tbl_cal_adj     <- read_csv_safe(file.path(val_dir, "calibration", "calibration_adjusted.csv"))
tbl_cal_adj_sum <- read_csv_safe(file.path(val_dir, "calibration", "calibration_adjusted_summary.csv"))
tbl_consolid    <- read_csv_safe(file.path(val_dir, "validation_summary_all_schemes.csv"))
tbl_coefstab    <- read_csv_safe(file.path(val_dir, "coefficient_stability", "cv_loyo_coefficient_stability.csv"))
tbl_sens        <- read_csv_safe(file.path(val_dir, "sensitivity", "sensitivity_metrics.csv"))
tbl_natagr      <- read_csv_safe(file.path(val_dir, "region_agreement", "region_agreement.csv"))
tbl_national    <- read_csv_safe(file.path(forecast_dir, paste0(prefix, "_national_summary_forecast.csv")))
tbl_hyper       <- read_csv_safe(file.path(forecast_dir, paste0(prefix, "_forecast_hyperparameters.csv")))
tbl_covsrc      <- read_csv_safe(file.path(forecast_dir, paste0(prefix, "_forecast_covariate_source.csv")))

tmpl     <- terra::rast(file.path(base_dir, "template_5km.tif"))
crs_info <- terra::crs(tmpl, describe = TRUE)
crs_txt  <- if (!is.na(crs_info$code)) paste0(crs_info$authority, ":", crs_info$code) else terra::crs(tmpl, proj = TRUE)
res_txt  <- as.character(terra::res(tmpl)[1])
res_unit <- if (terra::is.lonlat(tmpl)) "degrees" else "metres"

completed_keys <- if (!is.null(tbl_status)) tbl_status$key[tbl_status$status != "FAILED"] else character(0)
failed_keys    <- if (!is.null(tbl_status)) tbl_status$key[tbl_status$status == "FAILED"] else character(0)
reduced_keys   <- if (!is.null(tbl_status)) tbl_status$key[tbl_status$status != "FAILED" & tbl_status$train_cell_frac < 0.10] else character(0)
held_covs      <- if (!is.null(tbl_covsrc)) sort(unique(tbl_covsrc$variable[grepl("^held", tbl_covsrc$source)])) else character(0)
fc_cov_note    <- if (!is.null(tbl_covsrc)) {
  if (length(held_covs)) paste0("Forecast years 2025-2030: covariates held at 2024 values for: ",
                                paste(held_covs, collapse = ", "), " (others from rasters).")
  else "Forecast years 2025-2030 use covariate rasters for all covariates."
} else "Forecast covariate source not recorded."

metadata_sheet <- data.frame(
  field = c("prefix", "dataset_title", "dataset_version", "country", "resolution", "resolution_unit", "crs",
            "temporal_estimate", "temporal_forecast", "n_years", "n_draws", "post_seed", "mesh_nodes",
            "n_covariates", "covariates", "reference_threshold", "validation_truth", "theta_during_CV",
            "cv_test_max", "cv_frac_default", "cv_reduced_frac_keys", "forecast_covariates",
            "fits_total", "fits_completed", "fits_failed", "failed_keys", "cache_folder", "license", "generated_on"),
  value = c(prefix, dataset_title, dataset_version, country, res_txt, res_unit, crs_txt,
            "2000-2024", "2025-2030", as.character(n_years), as.character(n_draws), as.character(post_seed),
            as.character(n_mesh), as.character(n_cov), paste(cov_names, collapse = ", "),
            paste0(ref_thr, " (", thr_lab, "); SDG 3.2.1 under-five target"),
            "first-stage posterior median rasters (not survey data)", "fixed at full-data mode",
            "2000 (5000 for backtest)", "0.10", if (length(reduced_keys)) paste(reduced_keys, collapse = ", ") else "none",
            fc_cov_note,
            as.character(if (!is.null(tbl_status)) nrow(tbl_status) else NA),
            as.character(length(completed_keys)), as.character(length(failed_keys)),
            if (length(failed_keys)) paste(failed_keys, collapse = ", ") else "none",
            cv_cache, "CC-BY-4.0 (data)", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  stringsAsFactors = FALSE)

sheets <- list("Metadata" = metadata_sheet, "Validation_Status" = tbl_status, "Backtest" = tbl_backtest,
               "LOYO_Metrics" = tbl_loyo, "Kfold_Metrics" = tbl_kfold, "RandomSplit_Metrics" = tbl_rsplit,
               "Calibration_Summary" = tbl_cal_summary, "Calibration_Adjusted" = tbl_cal_adj,
               "Calibration_Adj_Summary" = tbl_cal_adj_sum, "Consolidated" = tbl_consolid,
               "Coefficient_Stab" = tbl_coefstab, "Sensitivity" = tbl_sens, "National_Agreement" = tbl_natagr,
               "National_Summary" = tbl_national, "Hyperparameters" = tbl_hyper, "Forecast_Cov_Source" = tbl_covsrc)
sheets <- sheets[!vapply(sheets, is.null, logical(1))]
xlsx_path <- file.path(release_dir, paste0(prefix, "_validation_summary.xlsx"))
writexl::write_xlsx(sheets, xlsx_path)
file.copy(xlsx_path, file.path(val_dir, basename(xlsx_path)), overwrite = TRUE)
readme_lines <- c(
  paste0("# ", dataset_title), "",
  paste0("**Version:** ", dataset_version), paste0("**Country:** ", country),
  paste0("**Generated:** ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), "",
  "## Contents",
  paste0("- `01_rasters/", prefix, "_2000_2030/` - yearly rasters 2000-2030 (median, lower95, upper95, sd; plus stacks)"),
  "  - Values are probabilities on the [0,1] scale, not per 1000",
  paste0("- `01_rasters/p_below/` - posterior probability that the U5M rate is <= ", thr_lab),
  "- `02_tables/` - national summary, hyperparameters, fixed effects, pixel tables",
  "- `03_metadata/` - this README, release_metadata.json",
  "- `04_model/` - INLA fit object", "- `05_validation/` - CV metrics, PIT, calibration, sensitivity, workbook", "",
  "## Model",
  "- Stage 1: binomial INLA on DHS pixel-years, SPDE-Matern x AR(1), 23 covariates",
  "- Stage 2: Gaussian on logit(stage-1 median), known precision from stage-1 SD (delta method)",
  "- Stage 2 terms: static SPDE + RW2 on year + SPDE x AR(1) space-time interaction",
  "- SPDE: PC-Matern, alpha = 2, prior.range = (50000, 0.5), prior.sigma = (1, 0.5)",
  paste0("- Mesh (stage 2): ", n_mesh, " nodes (max.edge = (50000, 200000), cutoff = 25000, offset = (15000, 60000))"),
  paste0("- ", n_cov, " covariates: ", paste(cov_names, collapse = ", ")),
  paste0("- Posterior: ", n_draws, " draws (seed ", post_seed, ")"), "",
  "## Temporal coverage", "- Estimation: 2000-2024", "- Forecast: 2025-2030", paste0("- ", fc_cov_note), "",
  "## Validation",
  "- Truth: stage-1 posterior median rasters (not survey observations)",
  "- Theta fixed at full-data mode during CV",
  paste0("- Completed: ", if (length(completed_keys)) paste(completed_keys, collapse = ", ") else "none"),
  paste0("- Failed: ", if (length(failed_keys)) paste(failed_keys, collapse = ", ") else "none"),
  paste0("- Trained on 5% of cells (others 10%): ", if (length(reduced_keys)) paste(reduced_keys, collapse = ", ") else "none"), "",
  "## Calibration (observation noise included)",
  if (!is.null(tbl_cal_adj_sum))
    paste0("- ", tbl_cal_adj_sum$scheme, ": cov50=", round(tbl_cal_adj_sum$cov50, 2),
           ", cov80=", round(tbl_cal_adj_sum$cov80, 2), ", cov95=", round(tbl_cal_adj_sum$cov95, 2)),
  "- Raw CV-table coverage compares the observation with the latent posterior only and understates coverage.", "",
  "## Known limitations",
  "- Validation truth is stage-1 output, not survey data",
  "- Theta fixed at full-data mode, so CV is not fully out-of-sample",
  "- CV fits used 5-10% of cells; point-accuracy metrics are probably pessimistic",
  if (length(failed_keys)) paste0("- Fits that failed (INLA crash) are not reported: ", paste(failed_keys, collapse = ", ")),
  "- National means are unweighted pixel means, not population- or birth-weighted",
  "- Forecasts extrapolate the fitted trend; covariate scenario uncertainty is not propagated", "",
  "## Software", paste0("- ", R.version.string),
  paste0("- R-INLA ", as.character(packageVersion("INLA"))), paste0("- terra ", as.character(packageVersion("terra"))), "",
  "## License", "CC-BY-4.0 (data)", "", paste0("*Generated on ", Sys.Date(), "*"))
writeLines(readme_lines, file.path(meta_dir, "README.md"))

meta_json <- list(
  title = dataset_title, version = dataset_version, generated_on = as.character(Sys.time()),
  country = country, prefix = prefix, resolution = res_txt, resolution_unit = res_unit, crs = crs_txt,
  temporal = list(estimate = "2000-2024", forecast = "2025-2030"),
  model = list(family = "gaussian on logit(mortality), known per-observation precision",
               spde = "PC-Matern (alpha=2)", temporal = "RW2 on year + AR1 on SPDE field group",
               n_mesh_nodes = n_mesh, n_covariates = n_cov, covariates = cov_names,
               n_years = n_years, n_draws = n_draws, post_seed = post_seed, forecast_covariates = fc_cov_note),
  validation = list(truth = "first-stage posterior median rasters (not survey data)", theta = "fixed at full-data mode",
                    completed = completed_keys, failed = failed_keys, frac_default = 0.10, reduced_frac_keys = reduced_keys),
  files = list(rasters = paste0("01_rasters/", prefix, "_2000_2030/"), p_below = "01_rasters/p_below/",
               tables = "02_tables/", metadata = "03_metadata/", model = "04_model/", validation = "05_validation/",
               workbook = paste0(prefix, "_validation_summary.xlsx")),
  sdg_indicator = list(target = "SDG 3.2.1", threshold = ref_thr, threshold_per1000 = ref_thr * 1000,
                       output = paste0("p_below per pixel-year = posterior P(rate <= ", ref_thr, ")")),
  license = "CC-BY-4.0 (data)")
writeLines(jsonlite::toJSON(meta_json, pretty = TRUE, auto_unbox = TRUE, null = "null"),
           file.path(meta_dir, "release_metadata.json"))
cat("\nDONE\nWorkbook:", xlsx_path, "\nREADME  :", file.path(meta_dir, "README.md"), "\n")
