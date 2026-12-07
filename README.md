# SAE-ChildMort: 5-km annual covariates, births, population denominators and child mortality estimates and forecasts in R

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24953517.svg)](https://doi.org/10.5281/zenodo.24953517)

**Version:** 1.0.0  
**Author:** Bayuh Asmamaw Hailu, Research Center for Inclusive Development in Africa (RIDA) and Wollo University, Ethiopia  
**ORCID:** [0000-0002-7810-2774](https://orcid.org/0000-0002-7810-2774) · **E-mail:** bayuhasmamaw@gmail.com · **GitHub:** [Bayuh23](https://github.com/Bayuh23)  
**Licence:** MIT (code), see `LICENSE`  
**Software DOI:** [10.5281/zenodo.24953517](https://doi.org/10.5281/zenodo.24953517)

---

## 1. Overview

SAE-ChildMort is an open R workflow that produces, on one shared 5-km grid and for every year from 2000 to 2030:

1. **A standardized covariate stack:** climate, terrain, vegetation, air quality, settlement, night-time light, malaria and access layers, completed to 2030 and put on one comparable scale.
2. **Births and population denominators:** under-1, under-5 and women aged 15–49, and annual live births with 95% uncertainty bounds, consistent with UN World Population Prospects 2024 national totals and calibrated to DHS regional fertility.
3. **Child mortality:** neonatal (NM), post-neonatal (PNM) and under-five (U5M) mortality rates with 95% uncertainty bounds, estimated from Demographic and Health Survey (DHS) birth histories to 2024 and forecast to 2030, with out-of-sample validation and maps of the probability of meeting reference thresholds.

Because the three products share one grid, the mortality rates can be combined directly with the births to give expected deaths per cell, and summed to any administrative level.

The workflow is written for **any country with geocoded DHS data, alone or several together**. Ethiopia is the worked example, and its outputs are published as open data records (section 9).

### What the workflow adds

- **One grid for covariates, denominators and mortality**, so rates, births and deaths are consistent by construction.
- **Cross-survey record linkage** of DHS birth histories (Fellegi–Sunter, `fastLink`) and **survival-model handling of right censoring** before modelling.
- **A two-stage Bayesian model** (R-INLA): pixel-year binomial models fitted to DHS data, then a model on the logit of the stage-1 estimates with covariates, a spatial SPDE field, an RW2 year trend and an SPDE × AR(1) space-time field, used to forecast to 2030.
- **Model selection by comparison**, not by assumption: nine models for mortality and seven for births, each against simple baselines.
- **Validation built in:** backtest (fit to 2019, predict 2020–2024), leave-one-year-out, spatial-block K-fold, random split, PIT and interval coverage; leave-one-survey-out checks for births.
- **No computer paths and no saved secrets:** inputs are downloaded into R's temporary folder; DHS and GBD data stay in memory.

---

## 2. Files

| Script | What it does | Main objects left in memory |
| --- | --- | --- |
| `01_covariates_5km.R` | Builds the 5-km template; downloads climate (ERA5, CHIRPS, SPI-3), terrain, settlement (GHSL), night-time light, NDVI, MERRA-2 air quality, Malaria Atlas Project and access layers (or the ready Ethiopia files from Zenodo); resamples, fills gaps, forecasts to 2030, transforms and standardizes | `template_5km`, `all_standardized`, `CHIRPS_*_standardized`, `GHSL_*_z`, `all_standardized_ntl`, `ndvi_standardized`, `all_standardized_merra2`, `all_standardized_static`, `MAP_5km`, `FC`, `cov_raster()` |
| `02_births_5km.R` | Under-1, under-5 and women 15–49 from WorldPop; births through a general-fertility-rate model (seven candidate models, spatial and cross-year validation, 10% gain rule); raking to UN WPP 2024; calibration to DHS regional fertility with a leave-one-survey-out check | `rel` (rasters), `nat`, `scale_tab`, `model_choice`, `cal_factors`, `loso` |
| `03_DHS_management.R` | Reads DHS birth recode and GPS data; cross-survey record linkage; survival-model adjustment for right censoring; GBD covariates; downloads the covariates and ITN use / IRS coverage from Zenodo and standardizes them; builds the admin-2 zone-year panel | `Final_dhs`, `frozen_covariates`, `dhs_zone_year_panel`, `all_standardized`, `*_standardized`, `itn_irs_standardized` |
| `04_mortality_5km.R` | Zone-level BYM2 models and sensitivity analyses; nine-model comparison; two-stage R-INLA estimation and forecasting to 2030; validation; release folders | `mortality_outputs/` folder |
| `README.md` | This file | |
| `LICENSE` | MIT licence | |
| `CITATION.cff` | Citation metadata | |

---

## 3. Quick start

Run the scripts in **one R session, in order**:

```r
source("01_covariates_5km.R", echo = TRUE)                     # optional for Ethiopia (covariates are on Zenodo)
source("02_births_5km.R", echo = TRUE)
dhs_file <- "path/to/your/dhs_all.rds"; gbd_root <- "path/to/your/GBD/folder"   # section 5
source("03_DHS_management.R", echo = TRUE)
source("04_mortality_5km.R", echo = TRUE)
```

- **Ethiopia:** 01 and 02 can be skipped or run on their own. 02 and 03 download the published covariates from Zenodo, so 01 is not needed first. Running all four scripts in one session needs more memory than most computers have.
- **Another country:** see section 8.

Each script prints short reports (routes used, years loaded, national means, check results) and stops with a clear message if a check fails.

---

## 4. Requirements

- **R** ≥ 4.3 on Windows, macOS or Linux, with internet access.
- **R-INLA** (not on CRAN):

  ```r
  install.packages("INLA", repos = c(getOption("repos"),
                   INLA = "https://inla.r-inla-download.org/R/stable"), dep = TRUE)
  ```

- **CRAN packages** (each script installs any that are missing): `terra`, `sf`, `spdep`, `fmesher`, `geodata`, `malariaAtlas`, `ncdf4`, `data.table`, `dplyr`, `tidyr`, `tibble`, `fastLink`, `survival`, `randomForestSRC`, `gbm`, `ranger`, `lightgbm`, `glmnet`, `mgcv`, `MASS`, `car`, `quadprog`, `Matrix`, `httr`, `curl`, `jsonlite`, `archive`, `openxlsx`, `writexl`, `reticulate`.
- **Optional:** `dbarts` (BART births model; skipped if absent); `rgee` with Python `earthengine-api` (only for downloading ERA5 or NDVI from Google Earth Engine).
- **Memory:** 16 GB RAM for 01 and 02; 32 GB recommended for 04.
- **Time:** downloads for 02 take 1–2 hours depending on the connection; the stage-2 fit for neonatal mortality takes many hours. Saved fits in `mortality_outputs/` are reused on later runs.

---

## 5. Data

### 5.1 Data you must provide (cannot be redistributed)

Set these **two paths in the R console** before running `03_DHS_management.R`. The scripts contain no paths; 03 stops with a clear message if either is missing.

1. **DHS.** Register at <https://dhsprogram.com>, request access to the surveys for your country (Ethiopia: EDHS 2000, 2005, 2011, 2016, EMDHS 2019, DHS 2024), download the Births Recode (BR) and GPS (GE) files, and combine them into one R data file.
2. **GBD.** Download the GBD covariate rasters from IHME (<https://ghdx.healthdata.org>) under its user agreement into one folder.

```r
dhs_file <- "path/to/your/dhs_all.rds"   # your combined DHS file
gbd_root <- "path/to/your/GBD/folder"    # your GBD folder
source("03_DHS_management.R", echo = TRUE)
```

DHS and GBD data are read into memory and **never written to disk** by the scripts. The published mortality rasters (section 9) can be used without DHS access.

### 5.2 Data downloaded automatically

All other inputs go to R's temporary folder (`tempdir()`) and are deleted when R closes.

| Data | Source | Licence / terms |
| --- | --- | --- |
| Covariates and ITN use / IRS coverage (Ethiopia) | Zenodo record [24542787](https://doi.org/10.5281/zenodo.24542787) | CC BY 4.0 |
| ERA5 climate | Copernicus / Google Earth Engine | Copernicus licence |
| CHIRPS rainfall | Climate Hazards Center | CC BY 4.0 |
| Terrain | SRTM | public domain |
| Built-up surface, settlement class | GHSL (European Commission JRC) | CC BY 4.0 |
| Night-time light | harmonized DMSP–VIIRS (figshare) | CC BY 4.0 |
| NDVI | MODIS | NASA open data |
| Air quality | MERRA-2 (NASA GES DISC) | NASA open data |
| Malaria indicators | Malaria Atlas Project (`malariaAtlas`) | CC BY 4.0 |
| Births, age-sex structures | WorldPop (doi:10.5258/SOTON/WP00086, WP00328; Global1, Global2 R2025A) | CC BY 4.0 |
| National demographic indicators | UN World Population Prospects 2024 | CC BY 3.0 IGO |
| Regional GFR and TFR | DHS Program API | DHS Program terms |
| Administrative boundaries | GADM 4.1 via `geodata` | free for academic use; not redistributed |

### 5.3 Accounts: TRUE / FALSE switches in 01

No account is needed to run the workflow. Each data chunk of `01_covariates_5km.R` has one switch: **TRUE** downloads from the original source (any country); **FALSE** uses the ready Ethiopia 5-km files from Zenodo (no account).

| Chunk | Switch | TRUE needs |
| --- | --- | --- |
| 2. ERA5 | `has_gee_account` + `gee_project` | free Google Earth Engine project |
| 3. Terrain, 4. GHSL | always direct | no account |
| 5. CHIRPS, SPI-3 | `chirps_direct_download` | no account |
| 6. Night-time light | `ntl_direct_download` | no account |
| 7. NDVI | `has_gee_account` + `gee_project` | free Google Earth Engine project |
| 8. MERRA-2 | `has_nasa_account` | free NASA Earthdata token |
| 9. Malaria Atlas Project | `MAP_use_live` | no account |

- Google Earth Engine: register a free non-commercial project at <https://code.earthengine.google.com/register>, then set `gee_project <- "ee-yourname"`.
- NASA Earthdata: create an account at <https://urs.earthdata.nasa.gov>, approve *NASA GESDISC DATA ARCHIVE* under *Applications → Authorized Apps*, and generate a token (valid 90 days); the chunk asks for it when it runs.

### 5.4 Covariates in 02: from Zenodo or from memory

One setting at the top of section 2 of `02_births_5km.R`:

```r
COVARIATE_SOURCE <- "zenodo"   # "zenodo" (default) or "memory"
```

- `"zenodo"`: downloads the published covariates and standardizes them in 02; runs on an ordinary computer without 01.
- `"memory"`: takes the covariates from 01 in the same session with `cov_raster()`; needs much more memory.

---

## 6. Methods in brief

- **Covariates (01, 03):** annual aggregation; resampling to the 5-km template (bilinear, cell average or nearest neighbour by variable); gap filling; forecasts to 2030 (R-INLA spatio-temporal models, model comparison for night-time light, historical-analog scenarios for rainfall); transform chosen by skewness (raw or log1p); one pooled z-score per covariate over its baseline years. ITN use and IRS coverage are standardized the same way in 03.
- **Births (02):** WorldPop age-sex layers joined at 2015 and scaled to UN WPP 2024; log GFR modelled with seven candidates (national GFR, pixel GFR, INLA-SPDE, BART, LightGBM, GAM, quantile random forest) under 12-fold validation (2 cross-year, 10 spatial-block); a model is selected only if it is at least 10% better than a national GFR; births raked to UN WPP; regional birth shares calibrated to DHS regional GFR and checked by leaving one survey out.
- **DHS preparation (03):** cross-survey record linkage (Fellegi–Sunter, `fastLink`); survival models (Cox, random survival forest, GBM) for right censoring; GBD covariates; admin-2 zone-year panel.
- **Mortality (04):** zone-level BYM2 + AR(1) binomial models with sensitivity analyses; a nine-model comparison (persistence, INLA-SPDE, stacking, LightGBM, BYM2 + RW2, trend, random forest, elastic net, GAM) to justify the forecast model; stage 1, binomial INLA SPDE × AR(1) on DHS pixel-years; stage 2, Gaussian model on the logit of the stage-1 median with known precision (delta method), static SPDE + RW2 + SPDE × AR(1), forecast to 2030; 500 posterior draws; probability of being below reference thresholds (NM 12 per 1,000, U5M 25 per 1,000).
- **Validation (04):** backtest (2000–2019 → 2020–2024), leave-one-year-out (2000, 2008, 2016, 2024), 3-fold 100-km spatial blocks, 80/20 random split, PIT, and coverage with and without observation noise.

Full details are in the data descriptors and the methods paper (section 10).

---

## 7. Outputs

- **01–03** keep results in memory as `terra` rasters and `data.table` tables. To save a layer:

  ```r
  terra::writeRaster(ndvi_standardized, "ndvi_standardized_2000_2030.tif",
                     datatype = "FLT4S", gdal = "COMPRESS=LZW")
  ```

  Standardized layers are named `<ISO3>_<variable>_<year>[_<transform>]_standardized` (for example `ETH_ntl_2015_log1p_standardized`). Each 01 chunk keeps a table of the transform, mean and SD it used (`ERA5_std_table`, `CHIRPS_std_table`, …), so new data can be put on the same scale.

- **02** results are in `rel`: `under1`, `under5`, `women`, `births_mean`, `births_lower95`, `births_upper95`, `births_sd`, `GFR` (31 layers each, 2000–2030).

- **04** writes to `mortality_outputs/` in the working folder. Each indicator (`NM`, `PNM`, `U5M`) gets a `FINAL_RELEASE` folder with rasters (median, lower95, upper95, SD; 2000–2030), threshold-probability maps, tables, metadata (README and JSON), the model object, validation results and an Excel validation workbook.

---

## 8. Using another country (or several)

1. In 01 and 02, set `area` to the ISO3 code (for example `"KEN"`) and the template definition (`TARGET_CRS`, rows, columns, origin, resolution).
2. In 01, use the direct routes (TRUE switches); the Zenodo files cover Ethiopia only.
3. Set `dhs_file` and `gbd_root` for your country before running 03.
4. Edit the Ethiopia-specific steps:
   - conversion of Ethiopian-calendar birth years to Gregorian (03);
   - the DHS survey list (03);
   - region name keys for DHS regional calibration (02);
   - WorldPop paths, the UN filter (`ETH`) and the DHS country code (`ET`) (02).
5. The births model needs WorldPop births rasters, which exist only for some countries.

---

## 9. Reproducibility and reference results

- Random seeds: `20260829` (01), `20261124` (02); seeds for 03 and 04 are set in their headers.
- Model selection and every check are computed in the run; nothing is hard-coded.
- Re-running a chunk in the same session reuses downloads already in the temporary folder.

**Births, reference run of 3 December 2026 (Ethiopia):**

| Check | Result |
| --- | --- |
| Selected model | quantile random forest; RMSE of log GFR 0.691 vs 0.935 for a national GFR (26.2% better) |
| National births vs UN WPP 2024 | 0% difference in every year |
| Leave one DHS survey out (Spearman), calibrated | 0.80–0.99 (uncalibrated: −0.05 to 0.90) |
| Final verdict | 11 PASS, 6 IN-SAMPLE, 2 REVIEW, 1 NOT AVAILABLE, 0 FAIL |

**Data produced with this software (Ethiopia, 5 km, 2000–2030):**

| Record | DOI |
| --- | --- |
| Covariates | [10.5281/zenodo.24542787](https://doi.org/10.5281/zenodo.24542787) |
| Births and population denominators | [10.5281/zenodo.24543984](https://doi.org/10.5281/zenodo.24543984) |
| NM, PNM and U5M rates | [10.5281/zenodo.24543356](https://doi.org/10.5281/zenodo.24543356) |

---

## 10. Known issues

- Births: random forest intervals use one out-of-bag variance for every cell, so before calibration some cells have a mean above the upper bound; the calibration step orders the bounds. The two REVIEW rows (under-1 and under-5 per birth) concern mainly Afar and Somali.
- DHS 2024 reports new regions. For calibration, the former SNNP region is represented by the DHS "SNNPR" row; the rows for Sidama, South West, Central and South Ethiopia are not used (the average of the five differs by about 2% and does not change the ranking).
- If SSL or certificate errors appear behind a proxy, un-comment `httr::set_config(httr::config(ssl_verifypeer = 0L))` in sections 3 and 4 of 02.
- Make the plot window large when running 02; in a small window the reliability plots are skipped with a message, and the checks still run.

---

## 11. How to cite

> Hailu BA (2026). *SAE-ChildMort: an open R workflow for 5-km annual covariates, births, population denominators and child mortality estimates and forecasts* (Version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.24953517

Please also cite the data records you use (section 9) and the original data sources (section 5.2).

---

## 12. Changelog

- **v1.0.0** (2026): first public release. Four scripts, no computer paths, inputs downloaded into the temporary folder, DHS and GBD data kept in memory. 02: download timeout of 3,600 s; median weight floor in prediction; plots that cannot stop the checks; objects from an earlier run cleared before section 7; covariates from Zenodo or memory; GBD education removed from the births model. 03: covariates and ITN/IRS from Zenodo; admin-2 zone-year panel. 04: inputs from memory; nine-model comparison; validation workbook.

---

## 13. Code metadata

| | |
| --- | --- |
| Current code version | v1.0.0 |
| Permanent link to code | https://doi.org/10.5281/zenodo.24953517 |
| Code repository | https://github.com/Bayuh23/SAE-ChildMort |
| Legal code licence | MIT |
| Code versioning system | git |
| Languages, tools and services | R (≥ 4.3), R-INLA |
| Requirements and dependencies | section 4 |
| Documentation | this README; script headers |
| Support e-mail | bayuhasmamaw@gmail.com |

## Contact

Questions and bug reports are welcome by e-mail or as GitHub issues.

