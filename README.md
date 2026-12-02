# Mangrove-AGB-Radar-Optical-Fusion
Spatiotemporal dynamics of mangrove aboveground biomass (AGB) and canopy degradation mapping via harmonized multi-sensor radar-optical data fusion, grouped 5-fold spatial LOTO cross-validation, and post-hoc Explainable AI (%IncMSE / SHAP) architectures.

## Overview
This repository contains the cloud-computing scripts, field inventory data, paired out-of-fold validation predictions, and machine learning pipelines required to replicate and verify the landscape aboveground biomass (AGB) and canopy degradation metrics across the Sungai Santi catchment in Johor, Malaysia (2015–2026).

## 🚀 Key Framework Architecture
* **Google Earth Engine (GEE):** Executes annualized median compositing, relative Pseudo-Invariant Feature (PIF) normalization, 14 m circular buffer extraction, and 34-variable multi-sensor covariate stack generation at 10 m spatial resolution.
* **RStudio Core Engine:** Executes a grouped 5-fold spatially blocked Leave-One-Transect-Out (LOTO) cross-validation protocol (`N = 54` plots) to eliminate neighborhood spatial data leakage, contrasting Ensemble Random Forest (`R²_pred = 0.2296`, `RMSE = 104.678 Mg ha⁻¹`) against Gradient Boosted XGBoost (`R²_pred = 0.0837`, `RMSE = 114.163 Mg ha⁻¹`).
* **Explainable AI (XAI) & Spatial Autocorrelation:** Contrasts Random Forest out-of-bag permutation importance (`%IncMSE`) against native Gradient Boosted XGBoost `SHAP` contribution matrices, paired with two-sided Global Moran's `I` diagnostics across Epoch 1 (2015–2020) and Epoch 2 (2020–2026).

## 📂 Repository Contents
* `AGB_field_plots 54 PLOTS.csv`: Authoritative plot-level field biometric inventory (`Plot_1` to `Plot_54`; coordinates, mean DBH, and observed AGB in `Mg ha⁻¹`).
* `LOTO_Paired_OOF_Predictions_54_Plots.csv`: Paired out-of-fold predictions and residuals for both Ensemble Random Forest and Gradient Boosted XGBoost across all 54 plots (`Supplementary Table S2`).
* `AGB_Estimation_Loss/`: GEE JavaScript and RStudio scripts for multi-sensor feature engineering, grouped 5-fold LOTO cross-validation, XAI attribution (`%IncMSE` and `SHAP`), and Global Moran's `I` diagnostics.

## 🛠️ Execution Instructions
1. Open the GEE scripts inside `AGB_Estimation_Loss/` in the Google Earth Engine Code Editor to generate the 10 m multi-sensor covariate stack and extract the 14 m circular plot buffers.
2. Load `AGB_field_plots 54 PLOTS.csv` and the extracted covariate matrix into RStudio to run the grouped 5-fold spatial LOTO validation (`R²_pred = 1 - [N × RMSE² / SST]`) and generate `LOTO_Paired_OOF_Predictions_54_Plots.csv`.
3. Run the post-hoc XAI and spatial autocorrelation routines to reproduce the `%IncMSE`, `SHAP`, and Global Moran's `I` diagnostics.
