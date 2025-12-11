# =============================================================================
# AI-GENERATED SCRIPT
# =============================================================================
# Figure 2: Thermostability Multi-Panel Scatter Plots
# =============================================================================
# PURPOSE:
#   Create multi-panel scatter plots showing relationship between optimal
#   temperature and key compositional features predicted to contribute
#   to thermostability.
#
# Y-AXIS: Optimal Temperature (°C)
# X-AXES: Key thermostability predictors
#
# USAGE:
#   setwd("path/to/DNA_POL")
#   source("visualization/R_scripts/figure2_thermostability_scatter.R")
# =============================================================================

if (!require("ggplot2")) install.packages("ggplot2", repos = "https://cloud.r-project.org")
if (!require("patchwork")) install.packages("patchwork", repos = "https://cloud.r-project.org")

library(ggplot2)
library(patchwork)

# =============================================================================
# DATA LOADING AND PREPARATION
# =============================================================================

data_raw <- read.csv("DNApol_comprehensive_data.csv", row.names = 1,
                     stringsAsFactors = FALSE, check.names = FALSE)
data_t <- as.data.frame(t(data_raw))
data_t$Polymerase <- rownames(data_t)

# Convert optimal temperature to numeric (use midpoint of range)
opt_temp_numeric <- c(
  Ecoli_PolA = 37,
  Ecoli_PolB = 37,
  Taq = 74,        # midpoint of 68-80
  Tth = 72,        # midpoint of 70-74
  KOD1 = 73.5,     # midpoint of 72-75
  Pfu = 76         # midpoint of 72-80
)

data_t$Opt_Temp <- opt_temp_numeric[rownames(data_t)]

# Add organism type
organism_type <- c(
  Ecoli_PolA = "Mesophile", Ecoli_PolB = "Mesophile",
  Taq = "Thermophile", Tth = "Thermophile",
  KOD1 = "Hyperthermophile", Pfu = "Hyperthermophile"
)
data_t$Organism_Type <- factor(organism_type[rownames(data_t)],
  levels = c("Mesophile", "Thermophile", "Hyperthermophile"))

# Convert key columns to numeric
data_t$Charged_Fraction <- as.numeric(data_t$Charged_Fraction)
data_t$Aliphatic_Index <- as.numeric(data_t$Aliphatic_Index)
data_t$KRED_total_pct <- as.numeric(data_t$KRED_total_pct)
data_t$Arg_Lys_Ratio <- as.numeric(data_t$Arg_Lys_Ratio)
data_t$Polar_Fraction <- as.numeric(data_t$Polar_Fraction)
data_t$C_pct <- as.numeric(data_t$C_pct)

# Color palette
thermo_colors <- c(
  "Mesophile" = "#4575b4",
  "Thermophile" = "#fee090",
  "Hyperthermophile" = "#d73027"
)

# =============================================================================
# CREATE INDIVIDUAL SCATTER PLOTS
# =============================================================================

# Common theme
scatter_theme <- theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 10),
    legend.position = "none",
    panel.grid.minor = element_blank()
  )

# Panel A: Charged Fraction (salt bridges)
pA <- ggplot(data_t, aes(x = Charged_Fraction, y = Opt_Temp, color = Organism_Type)) +
  geom_point(size = 4) +
  geom_smooth(method = "lm", se = FALSE, color = "gray50", linetype = "dashed") +
  geom_text(aes(label = Polymerase), hjust = -0.2, vjust = 0.5, size = 3) +
  scale_color_manual(values = thermo_colors) +
  labs(title = "A) Charged Residues", x = "Charged Fraction", y = "Optimal Temp (°C)") +
  scatter_theme +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.3)))

# Panel B: Aliphatic Index (hydrophobic packing)
pB <- ggplot(data_t, aes(x = Aliphatic_Index, y = Opt_Temp, color = Organism_Type)) +
  geom_point(size = 4) +
  geom_smooth(method = "lm", se = FALSE, color = "gray50", linetype = "dashed") +
  geom_text(aes(label = Polymerase), hjust = -0.2, vjust = 0.5, size = 3) +
  scale_color_manual(values = thermo_colors) +
  labs(title = "B) Aliphatic Index", x = "Aliphatic Index", y = "Optimal Temp (°C)") +
  scatter_theme +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.3)))

# Panel C: KRED total (charged aa %)
pC <- ggplot(data_t, aes(x = KRED_total_pct, y = Opt_Temp, color = Organism_Type)) +
  geom_point(size = 4) +
  geom_smooth(method = "lm", se = FALSE, color = "gray50", linetype = "dashed") +
  geom_text(aes(label = Polymerase), hjust = -0.2, vjust = 0.5, size = 3) +
  scale_color_manual(values = thermo_colors) +
  labs(title = "C) KRED Charged Residues", x = "KRED Total (%)", y = "Optimal Temp (°C)") +
  scatter_theme +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.3)))

# Panel D: Polar Fraction (expected to decrease)
pD <- ggplot(data_t, aes(x = Polar_Fraction, y = Opt_Temp, color = Organism_Type)) +
  geom_point(size = 4) +
  geom_smooth(method = "lm", se = FALSE, color = "gray50", linetype = "dashed") +
  geom_text(aes(label = Polymerase), hjust = -0.2, vjust = 0.5, size = 3) +
  scale_color_manual(values = thermo_colors) +
  labs(title = "D) Polar Residues", x = "Polar Fraction", y = "Optimal Temp (°C)") +
  scatter_theme +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.3)))

# Panel E: Arg/Lys Ratio
pE <- ggplot(data_t, aes(x = Arg_Lys_Ratio, y = Opt_Temp, color = Organism_Type)) +
  geom_point(size = 4) +
  geom_smooth(method = "lm", se = FALSE, color = "gray50", linetype = "dashed") +
  geom_text(aes(label = Polymerase), hjust = -0.2, vjust = 0.5, size = 3) +
  scale_color_manual(values = thermo_colors) +
  labs(title = "E) Arg/Lys Ratio", x = "Arg/Lys Ratio", y = "Optimal Temp (°C)") +
  scatter_theme +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.3)))

# Panel F: Cysteine (expected to decrease - oxidation)
pF <- ggplot(data_t, aes(x = C_pct, y = Opt_Temp, color = Organism_Type)) +
  geom_point(size = 4) +
  geom_smooth(method = "lm", se = FALSE, color = "gray50", linetype = "dashed") +
  geom_text(aes(label = Polymerase), hjust = -0.2, vjust = 0.5, size = 3) +
  scale_color_manual(values = thermo_colors) +
  labs(title = "F) Cysteine Content", x = "Cysteine (%)", y = "Optimal Temp (°C)") +
  scatter_theme +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.3)))


# =============================================================================
# COMBINE INTO MULTI-PANEL FIGURE
# =============================================================================

# Create a shared legend
legend_plot <- ggplot(data_t, aes(x = Charged_Fraction, y = Opt_Temp, color = Organism_Type)) +
  geom_point(size = 4) +
  scale_color_manual(values = thermo_colors, name = "Organism Type") +
  theme_minimal() +
  theme(legend.position = "bottom", legend.title = element_text(face = "bold"))

# Extract legend
get_legend <- function(p) {
  tmp <- ggplot_gtable(ggplot_build(p))
  leg <- which(sapply(tmp$grobs, function(x) x$name) == "guide-box")
  if (length(leg) > 0) tmp$grobs[[leg]] else NULL
}
shared_legend <- get_legend(legend_plot)

# Combine panels using patchwork
fig2 <- (pA | pB | pC) / (pD | pE | pF) +
  plot_annotation(
    title = "Figure 2: Compositional Features vs Optimal Growth Temperature",
    subtitle = "Key thermostability predictors in DNA polymerases",
    theme = theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 11)
    )
  )

# Save figure
ggsave("visualization/R_scripts/figure2_thermostability_scatter.pdf",
       fig2, width = 14, height = 9)
ggsave("visualization/R_scripts/figure2_thermostability_scatter.png",
       fig2, width = 14, height = 9, dpi = 300)

cat("\n=== Figure 2 Generation Complete ===\n")
cat("Saved: figure2_thermostability_scatter.pdf/.png\n")

# =============================================================================
# PRINT CORRELATION STATISTICS
# =============================================================================

cat("\n--- Correlation with Optimal Temperature ---\n")
correlations <- data.frame(
  Variable = c("Charged_Fraction", "Aliphatic_Index", "KRED_total_pct",
               "Polar_Fraction", "Arg_Lys_Ratio", "C_pct"),
  Correlation = c(
    cor(data_t$Charged_Fraction, data_t$Opt_Temp),
    cor(data_t$Aliphatic_Index, data_t$Opt_Temp),
    cor(data_t$KRED_total_pct, data_t$Opt_Temp),
    cor(data_t$Polar_Fraction, data_t$Opt_Temp),
    cor(data_t$Arg_Lys_Ratio, data_t$Opt_Temp),
    cor(data_t$C_pct, data_t$Opt_Temp)
  )
)
correlations$Correlation <- round(correlations$Correlation, 3)
correlations <- correlations[order(abs(correlations$Correlation), decreasing = TRUE), ]
print(correlations)

