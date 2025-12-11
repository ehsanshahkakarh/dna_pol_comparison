# =============================================================================
# AI-GENERATED SCRIPT
# =============================================================================
# DNA Polymerase Regression Analysis
# =============================================================================
# PURPOSE:
#   Evaluate whether compositional variables collectively predict thermostability
#   and fidelity using multiple regression and ridge regression.
#
# RESPONSE VARIABLES:
#   - Thermostability: Encoded from organism type (Mesophile=1, Thermo=2, Hyper=3)
#   - Fidelity: Encoded from error rate data (-log10 scale, higher = better)
#
# USAGE:
#   setwd("path/to/DNA_POL")
#   source("visualization/R_scripts/regression_analysis.R")
# =============================================================================

# Load required libraries
if (!require("glmnet")) install.packages("glmnet", repos = "https://cloud.r-project.org")
if (!require("ggplot2")) install.packages("ggplot2", repos = "https://cloud.r-project.org")
if (!require("corrplot")) install.packages("corrplot", repos = "https://cloud.r-project.org")

library(glmnet)
library(ggplot2)
library(corrplot)

# =============================================================================
# DATA LOADING AND PREPARATION
# =============================================================================

data_raw <- read.csv("DNApol_comprehensive_data.csv", row.names = 1,
                     stringsAsFactors = FALSE, check.names = FALSE)
data_t <- as.data.frame(t(data_raw))
data_t$Polymerase <- rownames(data_t)

# Create numeric response variables
thermostability_score <- c(Ecoli_PolA=1, Ecoli_PolB=1, Taq=2, Tth=2, KOD1=3, Pfu=3)
fidelity_score <- c(Ecoli_PolA=6.0, Ecoli_PolB=6.5, Taq=4.5, Tth=4.5, KOD1=5.6, Pfu=6.0)

data_t$Thermostability <- thermostability_score[rownames(data_t)]
data_t$Fidelity <- fidelity_score[rownames(data_t)]

# =============================================================================
# PREPARE PREDICTOR MATRIX
# =============================================================================

predictor_cols <- c(
  "Protein_Length_aa", "GC_percent", "Aliphatic_Index",
  "Charged_Fraction", "Pos_Charged_Fraction", "Neg_Charged_Fraction",
  "Polar_Fraction", "Hydrophobic_Fraction", "Aromatic_Fraction",
  "VILA_total_pct", "KRED_total_pct", "FYW_total_pct",
  "P_pct", "G_pct", "C_pct", "Arg_Lys_Ratio"
)

X <- as.matrix(sapply(data_t[, predictor_cols], as.numeric))
rownames(X) <- rownames(data_t)
X_scaled <- scale(X)

y_thermo <- data_t$Thermostability
y_fidelity <- data_t$Fidelity

cat("\n========================================\n")
cat("DNA POLYMERASE REGRESSION ANALYSIS\n")
cat("========================================\n")
cat("\nSample size:", nrow(X), "polymerases\n")
cat("Number of predictors:", ncol(X), "\n")

# =============================================================================
# CORRELATION ANALYSIS
# =============================================================================

cat("\n--- Correlation Matrix (subset) ---\n")
cor_matrix <- cor(X_scaled)
print(round(cor_matrix[1:5, 1:5], 2))

pdf("visualization/R_scripts/correlation_plot.pdf", width = 10, height = 10)
corrplot(cor_matrix, method = "color", type = "upper",
         tl.col = "black", tl.cex = 0.8,
         title = "Predictor Correlation Matrix", mar = c(0, 0, 2, 0))
dev.off()
cat("\nCorrelation plot saved: visualization/R_scripts/correlation_plot.pdf\n")

# =============================================================================
# MULTIPLE LINEAR REGRESSION (Reduced models due to small n)
# =============================================================================

cat("\n========================================\n")
cat("MULTIPLE LINEAR REGRESSION\n")
cat("========================================\n")

cat("\n--- Thermostability Model ---\n")
thermo_df <- data.frame(
  Thermostability = y_thermo,
  Aliphatic_Index = as.numeric(data_t$Aliphatic_Index),
  KRED_total = as.numeric(data_t$KRED_total_pct),
  Charged_Frac = as.numeric(data_t$Charged_Fraction)
)
lm_thermo <- lm(Thermostability ~ Aliphatic_Index + KRED_total + Charged_Frac,
                data = thermo_df)
print(summary(lm_thermo))

cat("\n--- Fidelity Model ---\n")
fidelity_df <- data.frame(
  Fidelity = y_fidelity,
  Aromatic_Frac = as.numeric(data_t$Aromatic_Fraction),
  C_pct = as.numeric(data_t$C_pct),
  Arg_Lys = as.numeric(data_t$Arg_Lys_Ratio)
)
lm_fidelity <- lm(Fidelity ~ Aromatic_Frac + C_pct + Arg_Lys, data = fidelity_df)
print(summary(lm_fidelity))

# =============================================================================
# RIDGE REGRESSION (handles p > n problem)
# =============================================================================

cat("\n========================================\n")
cat("RIDGE REGRESSION ANALYSIS\n")
cat("========================================\n")

cat("\n--- Ridge: Thermostability ---\n")
set.seed(42)
cv_thermo <- cv.glmnet(X_scaled, y_thermo, alpha = 0, nfolds = 3)
cat("Optimal lambda:", cv_thermo$lambda.min, "\n")
ridge_thermo <- glmnet(X_scaled, y_thermo, alpha = 0, lambda = cv_thermo$lambda.min)

coef_thermo <- as.matrix(coef(ridge_thermo))
coef_thermo_df <- data.frame(Predictor = rownames(coef_thermo),
                              Coefficient = round(coef_thermo[,1], 4))
coef_thermo_df <- coef_thermo_df[order(abs(coef_thermo_df$Coefficient),
                                        decreasing = TRUE), ]
cat("\nRidge coefficients (sorted by magnitude):\n")
print(coef_thermo_df)

cat("\n--- Ridge: Fidelity ---\n")
set.seed(42)
cv_fidelity <- cv.glmnet(X_scaled, y_fidelity, alpha = 0, nfolds = 3)
cat("Optimal lambda:", cv_fidelity$lambda.min, "\n")
ridge_fidelity <- glmnet(X_scaled, y_fidelity, alpha = 0, lambda = cv_fidelity$lambda.min)

coef_fidelity <- as.matrix(coef(ridge_fidelity))
coef_fidelity_df <- data.frame(Predictor = rownames(coef_fidelity),
                                Coefficient = round(coef_fidelity[,1], 4))
coef_fidelity_df <- coef_fidelity_df[order(abs(coef_fidelity_df$Coefficient),
                                            decreasing = TRUE), ]
cat("\nRidge coefficients (sorted by magnitude):\n")
print(coef_fidelity_df)


# =============================================================================
# VISUALIZATION: COEFFICIENT PLOTS
# =============================================================================

cat("\n--- Generating Coefficient Plots ---\n")

# Thermostability coefficient plot
coef_thermo_plot <- coef_thermo_df[coef_thermo_df$Predictor != "(Intercept)", ]
coef_thermo_plot$Predictor <- factor(coef_thermo_plot$Predictor,
                                      levels = coef_thermo_plot$Predictor)

p1 <- ggplot(coef_thermo_plot, aes(x = Coefficient, y = Predictor)) +
  geom_col(aes(fill = Coefficient > 0)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  scale_fill_manual(values = c("firebrick", "steelblue"), guide = "none") +
  labs(title = "Ridge Regression: Thermostability Predictors",
       subtitle = "Positive = associated with higher thermostability",
       x = "Standardized Coefficient", y = "") +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 10))

ggsave("visualization/R_scripts/ridge_thermostability_coefficients.pdf", p1,
       width = 8, height = 6)

# Fidelity coefficient plot
coef_fidelity_plot <- coef_fidelity_df[coef_fidelity_df$Predictor != "(Intercept)", ]
coef_fidelity_plot$Predictor <- factor(coef_fidelity_plot$Predictor,
                                        levels = coef_fidelity_plot$Predictor)

p2 <- ggplot(coef_fidelity_plot, aes(x = Coefficient, y = Predictor)) +
  geom_col(aes(fill = Coefficient > 0)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  scale_fill_manual(values = c("firebrick", "steelblue"), guide = "none") +
  labs(title = "Ridge Regression: Fidelity Predictors",
       subtitle = "Positive = associated with higher fidelity",
       x = "Standardized Coefficient", y = "") +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 10))

ggsave("visualization/R_scripts/ridge_fidelity_coefficients.pdf", p2,
       width = 8, height = 6)

cat("Coefficient plots saved to visualization/R_scripts/\n")

# =============================================================================
# SUMMARY TABLE
# =============================================================================

cat("\n========================================\n")
cat("SUMMARY: TOP PREDICTORS\n")
cat("========================================\n")

cat("\nTop 5 predictors for THERMOSTABILITY:\n")
print(head(coef_thermo_df[coef_thermo_df$Predictor != "(Intercept)", ], 5))

cat("\nTop 5 predictors for FIDELITY:\n")
print(head(coef_fidelity_df[coef_fidelity_df$Predictor != "(Intercept)", ], 5))

# Save results to CSV
results_summary <- data.frame(
  Predictor = coef_thermo_df$Predictor,
  Thermo_Coef = coef_thermo_df$Coefficient,
  Fidelity_Coef = coef_fidelity_df$Coefficient[match(coef_thermo_df$Predictor,
                                                      coef_fidelity_df$Predictor)]
)
write.csv(results_summary, "visualization/R_scripts/regression_coefficients.csv",
          row.names = FALSE)

cat("\nResults saved to visualization/R_scripts/regression_coefficients.csv\n")

cat("\n========================================\n")
cat("ANALYSIS COMPLETE\n")
cat("========================================\n")
cat("\nNOTE: With only 6 samples and 16 predictors, interpret with caution.\n")
cat("Ridge regression helps with p > n, but validation on larger data recommended.\n")