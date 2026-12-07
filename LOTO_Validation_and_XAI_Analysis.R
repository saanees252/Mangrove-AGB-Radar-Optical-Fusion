

library(randomForest)
library(xgboost)
library(dplyr)

df <- read.csv("Sungai_Santi_54Plots_Features_R4.csv")

optical_vars <- c("B2","B3","B4","B5","B6","B7","B8","B8A","B11","B12","NDVI","NDRE","NDMI","MNDWI","SAVI","CMRI")
radar_vars   <- c("VV","VH","VHdB","VV_VH_Ratio","log_VV","log_VH","VH_asm","VH_contrast","VH_corr","VH_ent","VH_idm","VH_diss","VH_savg","VH_var")
terrain_vars <- c("Elevation","Slope","Aspect")
all_vars     <- c(optical_vars, radar_vars, terrain_vars, "CHT")

calc_metrics <- function(obs, pred) {
  N       <- length(obs)
  rmse    <- sqrt(mean((obs - pred)^2))
  mae     <- mean(abs(obs - pred))
  sst     <- sum((obs - mean(obs))^2)
  r2_pred <- 1 - (N * rmse^2 / sst)
  r2_line <- cor(obs, pred)^2
  c(R2_pred = round(r2_pred, 4), R2_trendline = round(r2_line, 4),
    RMSE = round(rmse, 3), MAE = round(mae, 3))
}

run_cv <- function(data, feat_cols, fold_col) {
  folds <- sort(unique(data[[fold_col]]))
  rf_p <- rep(NA, nrow(data))
  xgb_p <- rep(NA, nrow(data))
  for (f in folds) {
    tr <- which(data[[fold_col]] != f)
    va <- which(data[[fold_col]] == f)
    X_tr <- as.matrix(data[tr, feat_cols]); y_tr <- data$AGB_Actual[tr]
    X_va <- as.matrix(data[va, feat_cols])
    
    set.seed(42)
    rf_m <- randomForest(x = X_tr, y = y_tr, ntree = 400, mtry = max(1, floor(length(feat_cols)/6)),
                         nodesize = 2, sampsize = ceiling(0.70 * length(y_tr)), replace = TRUE)
    rf_p[va] <- predict(rf_m, newdata = X_va)
    
    set.seed(42)
    xgb_m <- xgb.train(
      params = list(objective="reg:squarederror", eta=0.05, max_depth=3, min_child_weight=2,
                    subsample=0.70, colsample_bytree=0.80, lambda=1.5),
      data = xgb.DMatrix(X_tr, label=y_tr), nrounds = 55, verbose = 0
    )
    xgb_p[va] <- predict(xgb_m, xgb.DMatrix(X_va))
  }
  list(rf = rf_p, xgb = xgb_p)
}

# 1. Primary Grouped 5-Fold LOTO (Full 34 Variables)
res_5fold <- run_cv(df, all_vars, "Block")
df$RF_Pred  <- round(res_5fold$rf, 2)
df$XGB_Pred <- round(res_5fold$xgb, 2)

print("=== 1. GROUPED 5-FOLD LOTO (FULL 34 VARIABLES) ===")
print("RF:");  print(calc_metrics(df$AGB_Actual, df$RF_Pred))
print("XGB:"); print(calc_metrics(df$AGB_Actual, df$XGB_Pred))

# Paired Bootstrap 95% CI on RMSE Difference (RF - XGB)
set.seed(42)
boot_diff <- replicate(1000, {
  idx <- sample(1:nrow(df), replace = TRUE)
  sqrt(mean((df$AGB_Actual[idx] - df$RF_Pred[idx])^2)) -
    sqrt(mean((df$AGB_Actual[idx] - df$XGB_Pred[idx])^2))
})
print("Bootstrap RMSE Diff (RF - XGB) Mean & 95% CI:")
print(round(c(Mean = mean(boot_diff), quantile(boot_diff, c(0.025, 0.975))), 3))

# 2. Block-Level Error Breakdown (Blocks 1-5)
print("=== 2. BLOCK-LEVEL ERRORS (BLOCKS 1-5) ===")
block_err <- df %>% group_by(Block) %>% summarise(
  n = n(),
  Obs_Mean = round(mean(AGB_Actual), 2),
  RF_RMSE  = round(sqrt(mean((AGB_Actual - RF_Pred)^2)), 2),
  RF_Bias  = round(mean(RF_Pred - AGB_Actual), 2),
  XGB_RMSE = round(sqrt(mean((AGB_Actual - XGB_Pred)^2)), 2),
  XGB_Bias = round(mean(XGB_Pred - AGB_Actual), 2)
)
print(as.data.frame(block_err))

# 3. Sensitivity Check: Ungrouped 9-Transect LOTO
res_9fold <- run_cv(df, all_vars, "Transect")
print("=== 3. SENSITIVITY: UNGROUPED 9-TRANSECT LOTO ===")
print("RF (9-fold):");  print(calc_metrics(df$AGB_Actual, res_9fold$rf))
print("XGB (9-fold):"); print(calc_metrics(df$AGB_Actual, res_9fold$xgb))

# 4. Sensor Ablation Baselines (Grouped 5-Fold LOTO)
print("=== 4. SENSOR ABLATION BASELINES (GROUPED 5-FOLD) ===")
for (nm in c("Optical_Only", "Radar_Only", "Terrain_Only")) {
  cols <- switch(nm, Optical_Only=optical_vars, Radar_Only=radar_vars, Terrain_Only=terrain_vars)
  r_ab <- run_cv(df, cols, "Block")
  print(paste(nm, "- RF:"));  print(calc_metrics(df$AGB_Actual, r_ab$rf))
  print(paste(nm, "- XGB:")); print(calc_metrics(df$AGB_Actual, r_ab$xgb))
}

# 5. Consistent Feature Attribution: OOB Permutation (%IncMSE) vs. Raw Mean(|SHAP|) (Mg/ha)
set.seed(42)
rf_full <- randomForest(x = as.matrix(df[, all_vars]), y = df$AGB_Actual, ntree = 400,
                        mtry = 5, nodesize = 2, importance = TRUE)
perm_imp <- sort(importance(rf_full)[, "%IncMSE"], decreasing = TRUE)[1:8]

set.seed(42)
xgb_full <- xgb.train(
  params = list(objective="reg:squarederror", eta=0.05, max_depth=3, min_child_weight=2,
                subsample=0.70, colsample_bytree=0.80, lambda=1.5),
  data = xgb.DMatrix(as.matrix(df[, all_vars]), label=df$AGB_Actual), nrounds = 55, verbose = 0
)
shap_mat <- predict(xgb_full, as.matrix(df[, all_vars]), predcontrib = TRUE)[, all_vars]
mean_shap <- sort(colMeans(abs(shap_mat)), decreasing = TRUE)[1:8]

print("=== 5. TOP 8 PREDICTORS: RF PERMUTATION (%IncMSE) VS. XGBOOST RAW MEAN(|SHAP|) [Mg/ha] ===")
print(round(perm_imp, 2))
print(round(mean_shap, 2))

# 6. Export Final Paired Out-of-Fold Predictions CSV for GitHub & Table S2
df$RF_Residual  <- round(df$AGB_Actual - df$RF_Pred, 2)
df$XGB_Residual <- round(df$AGB_Actual - df$XGB_Pred, 2)
write.csv(df[, c("Plot_ID","Site_Name","Block","Transect","Lat","Lon","Mean_DBH_cm",
                 "AGB_Actual","RF_Pred","RF_Residual","XGB_Pred","XGB_Residual")],
          "Final_Paired_LOTO_Ledger_R4.csv", row.names = FALSE)
