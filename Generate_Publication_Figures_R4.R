

library(ggplot2)
library(dplyr)
library(tidyr)
library(randomForest)
library(xgboost)
library(patchwork)

# Register Times New Roman on Windows RStudio
if (.Platform$OS.type == "windows") {
  windowsFonts(Times = windowsFont("Times New Roman"))
  font_fam <- "Times"
} else {
  font_fam <- "Times New Roman"
}

ledger <- read.csv("Final_Paired_LOTO_Ledger_R4.csv")
df     <- read.csv("Sungai_Santi_54Plots_Features_R4.csv")

pub_theme <- theme_bw(base_size = 15, base_family = font_fam) +
  theme(
    plot.title   = element_text(size = 16, face = "bold", hjust = 0.5, color = "black"),
    axis.title   = element_text(size = 15, face = "bold", color = "black"),
    axis.text    = element_text(size = 13.5, color = "black"),
    legend.text  = element_text(size = 14, color = "black"),
    legend.title = element_text(size = 14, face = "bold", color = "black"),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 0.9)
  )

# --- FIGURE 4: Grouped 5-Fold Residual Distribution (600 DPI, Times New Roman) ---
fig4_df <- ledger %>%
  select(Plot_ID, Block, RF_Residual, XGB_Residual) %>%
  pivot_longer(cols = c(RF_Residual, XGB_Residual), names_to = "Model", values_to = "Residual") %>%
  mutate(Model = recode(Model, "RF_Residual" = "Ensemble Random Forest (Bagging)",
                        "XGB_Residual" = "Gradient Boosted XGBoost (Boosting)"),
         Block = factor(Block))

p4 <- ggplot(fig4_df, aes(x = Block, y = Residual, fill = Model)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.8) +
  geom_boxplot(alpha = 0.85, outlier.shape = NA, width = 0.65, position = position_dodge(width = 0.75)) +
  geom_jitter(aes(color = Model), position = position_jitterdodge(jitter.width = 0.14, dodge.width = 0.75),
              size = 2.2, alpha = 0.9, show.legend = FALSE) +
  scale_fill_manual(values = c("#1b9e77", "#d95f02")) +
  scale_color_manual(values = c("#00441b", "#7f2704")) +
  labs(x = "Spatial Validation Fold (Blocks 1–5)",
       y = expression(bold("Prediction Residual Error (Observed − Predicted, Mg ha"^{-1}*")")),
       fill = NULL) +
  pub_theme +
  theme(legend.position = "top")

ggsave("Fig4_Revised_Residuals_600dpi.png", p4, width = 9.0, height = 5.8, dpi = 600)

# --- FIGURE 5: Observed vs. Out-of-Fold Predicted AGB (600 DPI, Times New Roman) ---
p5 <- ggplot(ledger, aes(x = AGB_Actual, y = RF_Pred)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.8) +
  geom_point(color = "#1b9e77", size = 3.6, alpha = 0.9) +
  geom_smooth(method = "lm", se = TRUE, color = "#d95f02", fill = "#fdb863", alpha = 0.22, linewidth = 1.0) +
  annotate("text", x = 18, y = 395, hjust = 0, vjust = 1, size = 4.6, family = font_fam, fontface = "bold",
           label = "Grouped 5-Fold LOTO (Random Forest, N = 54)\nR²_pred = 0.2296 (OLS trendline r² = 0.2321)\nRMSE = 104.678 Mg ha⁻¹ | MAE = 84.106 Mg ha⁻¹") +
  coord_cartesian(xlim = c(0, 440), ylim = c(0, 420)) +
  labs(x = expression(bold("Field-Estimated Aboveground Biomass (Mg ha"^{-1}*")")),
       y = expression(bold("Out-of-Fold Predicted Aboveground Biomass (Mg ha"^{-1}*")"))) +
  pub_theme

ggsave("Fig5_Revised_Scatter_600dpi.png", p5, width = 8.5, height = 6.0, dpi = 600)

# --- FIGURE 12: Consistent XAI Attribution (600 DPI, Times New Roman) ---
all_vars <- c("B2","B3","B4","B5","B6","B7","B8","B8A","B11","B12",
              "NDVI","NDRE","NDMI","MNDWI","SAVI","CMRI",
              "VV","VH","VHdB","VV_VH_Ratio","log_VV","log_VH",
              "Elevation","Slope","Aspect","CHT",
              "VH_asm","VH_contrast","VH_corr","VH_ent","VH_idm","VH_diss","VH_savg","VH_var")

set.seed(42)
rf_full <- randomForest(x = as.matrix(df[, all_vars]), y = df$AGB_Actual, ntree = 400, mtry = 5, nodesize = 2, importance = TRUE)
rf_imp <- data.frame(Variable = rownames(importance(rf_full)), Score = importance(rf_full)[, "%IncMSE"]) %>%
  arrange(desc(Score)) %>% slice(1:15)

set.seed(42)
xgb_full <- xgb.train(
  params = list(objective="reg:squarederror", eta=0.05, max_depth=3, min_child_weight=2,
                subsample=0.70, colsample_bytree=0.80, lambda=1.5),
  data = xgb.DMatrix(as.matrix(df[, all_vars]), label=df$AGB_Actual), nrounds = 55, verbose = 0
)
shap_mat <- predict(xgb_full, as.matrix(df[, all_vars]), predcontrib = TRUE)[, all_vars]
xgb_imp <- data.frame(Variable = colnames(shap_mat), Score = colMeans(abs(shap_mat))) %>%
  arrange(desc(Score)) %>% slice(1:15)

p12a <- ggplot(rf_imp, aes(x = reorder(Variable, Score), y = Score)) +
  geom_segment(aes(xend = Variable, y = 0, yend = Score), color = "#1b9e77", linewidth = 1.1) +
  geom_point(color = "#00441b", size = 3.5) +
  coord_flip() +
  labs(title = "(a) Random Forest OOB Permutation", x = NULL,
       y = "Permutation Importance (%IncMSE)") +
  pub_theme

p12b <- ggplot(xgb_imp, aes(x = reorder(Variable, Score), y = Score)) +
  geom_segment(aes(xend = Variable, y = 0, yend = Score), color = "#d95f02", linewidth = 1.1) +
  geom_point(color = "#7f2704", size = 3.5) +
  coord_flip() +
  labs(title = "(b) Gradient Boosted XGBoost SHAP", x = NULL,
       y = expression(bold("Mean |SHAP| Contribution (Mg ha"^{-1}*")"))) +
  pub_theme

p12 <- p12a + p12b
ggsave("Fig12_Revised_XAI_600dpi.png", p12, width = 11.5, height = 6.5, dpi = 600)
print("Successfully exported all three 600 DPI Times New Roman figures!")
