# =============================================================================
# AI-GENERATED SCRIPT
# =============================================================================
# Figure 1: Barplot of Compositional Categories
# =============================================================================
# PURPOSE:
#   Create a grouped barplot comparing amino acid compositional categories
#   across DNA polymerases, grouped by thermostability.
#
# USAGE:
#   setwd("path/to/DNA_POL")
#   source("visualization/R_scripts/figure1_compositional_barplot.R")
# =============================================================================

# Install packages if needed
if (!require("ggplot2")) install.packages("ggplot2", repos = "https://cloud.r-project.org")
if (!require("tidyr")) install.packages("tidyr", repos = "https://cloud.r-project.org")
if (!require("dplyr")) install.packages("dplyr", repos = "https://cloud.r-project.org")

library(ggplot2)
library(tidyr)
library(dplyr)

# =============================================================================
# DATA LOADING
# =============================================================================

data_raw <- read.csv("DNApol_comprehensive_data.csv", row.names = 1,
                     stringsAsFactors = FALSE, check.names = FALSE)
data_t <- as.data.frame(t(data_raw))
data_t$Polymerase <- rownames(data_t)

# =============================================================================
# PREPARE DATA FOR PLOTTING
# =============================================================================

# Select compositional categories for the barplot
comp_categories <- c(
  "Charged_Fraction", "Polar_Fraction", "Hydrophobic_Fraction", 
  "Aromatic_Fraction", "Small_Fraction"
)

# Create long-format data for ggplot
plot_data <- data_t %>%
  select(Polymerase, all_of(comp_categories)) %>%
  mutate(across(all_of(comp_categories), as.numeric)) %>%
  pivot_longer(cols = all_of(comp_categories), 
               names_to = "Category", 
               values_to = "Fraction")

# Add organism type for grouping
organism_type <- c(
  Ecoli_PolA = "Mesophile", Ecoli_PolB = "Mesophile",
  Taq = "Thermophile", Tth = "Thermophile",
  KOD1 = "Hyperthermophile", Pfu = "Hyperthermophile"
)
plot_data$Organism_Type <- organism_type[plot_data$Polymerase]

# Order factors for plotting
plot_data$Polymerase <- factor(plot_data$Polymerase, 
  levels = c("Ecoli_PolA", "Ecoli_PolB", "Taq", "Tth", "KOD1", "Pfu"))

plot_data$Organism_Type <- factor(plot_data$Organism_Type,
  levels = c("Mesophile", "Thermophile", "Hyperthermophile"))

# Clean category names for display
plot_data$Category <- gsub("_Fraction", "", plot_data$Category)
plot_data$Category <- factor(plot_data$Category,
  levels = c("Charged", "Polar", "Hydrophobic", "Aromatic", "Small"))

# =============================================================================
# FIGURE 1A: Grouped Barplot by Category
# =============================================================================

# Color palette for polymerases (cool to warm = mesophile to hyperthermophile)
pol_colors <- c(
  "Ecoli_PolA" = "#4575b4",  # Blue - mesophile

  "Ecoli_PolB" = "#74add1",  # Light blue - mesophile
  "Taq" = "#fee090",         # Yellow - thermophile
  "Tth" = "#fdae61",         # Orange - thermophile
  "KOD1" = "#f46d43",        # Red-orange - hyperthermophile
  "Pfu" = "#d73027"          # Red - hyperthermophile
)

fig1a <- ggplot(plot_data, aes(x = Category, y = Fraction, fill = Polymerase)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), 
           width = 0.7, color = "black", linewidth = 0.3) +
  scale_fill_manual(values = pol_colors) +
  labs(
    title = "Figure 1A: Amino Acid Compositional Categories",
    subtitle = "Comparison across DNA polymerases by thermal adaptation",
    x = "Compositional Category",
    y = "Fraction of Total Amino Acids",
    fill = "Polymerase"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
    legend.position = "right",
    panel.grid.major.x = element_blank()
  ) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 0.55))

ggsave("visualization/R_scripts/figure1a_compositional_barplot.pdf", 
       fig1a, width = 10, height = 6)
ggsave("visualization/R_scripts/figure1a_compositional_barplot.png", 
       fig1a, width = 10, height = 6, dpi = 300)

cat("Figure 1A saved to visualization/R_scripts/\n")

# =============================================================================
# FIGURE 1B: Faceted by Organism Type
# =============================================================================

fig1b <- ggplot(plot_data, aes(x = Category, y = Fraction, fill = Polymerase)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), 
           width = 0.7, color = "black", linewidth = 0.3) +
  facet_wrap(~Organism_Type, ncol = 3) +
  scale_fill_manual(values = pol_colors) +
  labs(
    title = "Figure 1B: Compositional Categories by Thermal Group",
    x = "Compositional Category",
    y = "Fraction",
    fill = "Polymerase"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(face = "bold", size = 12),
    legend.position = "bottom",
    panel.grid.major.x = element_blank()
  ) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 0.55))

ggsave("visualization/R_scripts/figure1b_compositional_faceted.pdf", 
       fig1b, width = 12, height = 5)
ggsave("visualization/R_scripts/figure1b_compositional_faceted.png", 
       fig1b, width = 12, height = 5, dpi = 300)

cat("Figure 1B saved to visualization/R_scripts/\n")

cat("\n=== Figure 1 Generation Complete ===\n")

