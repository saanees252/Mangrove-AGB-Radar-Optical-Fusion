# Mangrove-AGB-Radar-Optical-Fusion
Spatiotemporal dynamics of mangrove aboveground biomass (AGB) and canopy degradation mapping via harmonized multi-sensor radar-optical data fusion, grouped 5-fold spatial LOTO cross-validation, and post-hoc Explainable AI (%IncMSE / SHAP) architectures.

## Overview
This repository contains the Google Earth Engine (GEE) scripts, field inventory and multi-sensor predictor datasets, paired out-of-fold validation ledger, and RStudio modeling and visualization pipelines required to replicate and verify the landscape aboveground biomass (AGB) and canopy degradation metrics across the Sungai Santi catchment in Johor, Malaysia (2015–2026).

## 🚀 Key Framework Architecture
* **Google Earth Engine (GEE):** Executes multi-scene median compositing across 2015, 2020, and 2026, relative Pseudo-Invariant Feature (PIF) radiometric normalization (`N = 202` calibration / `N = 98` holdout points; `−21.49%` multi-band reflectance RMSE reduction), `14 m` circular buffer extraction, 34-variable multi-sensor covariate stack generation at `10 m` spatial resolution, and independent ecological mask accuracy validation (`N = 500` stratified points; Overall Accuracy = `77.6%`, Cohen's Kappa = `0.552`).
* **RStudio Core Engine:** Executes a grouped 5-fold spatially blocked Leave-One-Transect-Group-Out (LOTO) cross-validation protocol (`N = 54` plots; `T1–T4` as Blocks 1–4 and co-located interior core transects `T5–T9` grouped as Block 5) to mitigate neighborhood spatial data leakage, contrasting Ensemble Random Forest (`R²_pred = 0.2296`, `RMSE = 104.678 Mg ha⁻¹`, `MAE = 84.106 Mg ha⁻¹`) against Gradient Boosted XGBoost (`R²_pred = 0.0837`, `RMSE = 114.163 Mg ha⁻¹`, `MAE = 90.251 Mg ha⁻¹`).

## 📂 Repository Contents
* `1_GEE_Feature_Extraction_14m_2026.js`: GEE script for multi-sensor Sentinel-1/Sentinel-2/SRTM compositing, 34-variable feature engineering, and `14 m` circular plot buffer extraction (`ee.Geometry.Point.buffer(14)`).
* `2_GEE_PIF_and_Mask_Validation.js`: GEE script for 2015-to-2020 Pseudo-Invariant Feature (PIF) radiometric harmonization (`N = 300` PIFs) and independent accuracy assessment of the deterministic ecological mangrove mask (`CMRI > 0.12`, `Elevation < 15 m`; `N = 500` reference points).
* `Sungai_Santi_54Plots_Features_R4.csv`: Authoritative 54-plot field biometric inventory (`Plot_1` to `Plot_54`; block/transect IDs, coordinates, mean DBH, observed AGB in `Mg ha⁻¹`, and all 34 extracted multi-sensor predictors).
* `Final_Paired_LOTO_Ledger_R4.csv`: Paired out-of-fold predictions and residuals (`Observed − Predicted`) for Ensemble Random Forest and Gradient Boosted XGBoost across all 54 plots (`Supplementary Table S2`).
* `LOTO_Validation_and_XAI_Analysis.R`: R script reproducing the grouped 5-fold spatial LOTO validation, paired bootstrap 95% confidence intervals, block-level error summaries, ungrouped 9-transect sensitivity test, sensor ablation baselines, unscaled XAI feature attribution (`%IncMSE` vs. `mean |SHAP|`), and `Final_Paired_LOTO_Ledger_R4.csv`.

## 🛠️ Execution Instructions
1. **Google Earth Engine (Optional / Upstream Extraction):** Open `1_GEE_Feature_Extraction_14m_2026.js` and `2_GEE_PIF_and_Mask_Validation.js` in the [Google Earth Engine Code Editor](https://google.com) to inspect or reproduce the 10 m multi-sensor covariate stack, `14 m` plot buffer extraction, PIF radiometric normalization, ecological mask validation.
2. **Statistical Modeling & XAI (`R >= 4.2`):** Install required packages (`randomForest`, `xgboost`, `dplyr`, `ggplot2`, `tidyr`, `patchwork`), set your working directory to the cloned repository folder, and run `source("LOTO_Validation_and_XAI_Analysis.R")` to reproduce all grouped 5-fold LOTO accuracy metrics, ablation tables, XAI rankings, and `Final_Paired_LOTO_Ledger_R4.csv`.
