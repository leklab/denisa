# 2d_heatmap.r
#
# This script processes the MLS-SGCA variant count file to generate a 2D heatmap.
# Edit: LOW-confidence-only cells are colored using the LOW-confidence mean and marked with a red cross.
# Usage: Rscript 2d_heatmap.r --input <input_file> --codon_segment <codon_segment_size> --output <output_prefix>
#

library(ggplot2)
library(dplyr)
library(cowplot)
library(svglite)
library(argparse)

parse_args <- function() {
  parser <- ArgumentParser(description = 'Generate 2D heatmap from MLS-SGCA variant count file.')
  parser$add_argument('-i', '--input', required = TRUE, help = 'Input MLS-SGCA variant count file')
  parser$add_argument('-c', '--codon_segment', type = 'integer', default = 100, help = 'Number of codons per segment')
  parser$add_argument('-o', '--output', required = TRUE, help = 'Output file prefix')
  return(parser$parse_args())
}

args <- parse_args()

df <- read.delim(args$input)

# Define blocks
breaks <- c(-Inf, 205, 444, 683, 922, Inf)
labels <- c("blk1", "blk2", "blk3", "blk4", "blk5")
df$block <- cut(df$site, breaks = breaks, labels = labels)

# Filter data
df <- df[df$classification == "Missense",]
df$gnomad4[is.na(df$gnomad4)] <- 0

# Split by confidence
df_high_conf <- df %>%
  filter(classification == "Missense") %>%
  filter(confidence == "HIGH")

df_low_conf <- df %>%
  filter(classification == "Missense") %>%
  filter(confidence == "LOW")

# Define amino acid groups
nonpolar_aliphatic <- c("G", "A", "V", "L", "M", "I")
polar_uncharged <- c("S", "T", "C", "P", "N", "Q")
positively_charged <- c("K", "R", "H")
negatively_charged <- c("D", "E")
nonpolar_aromatic <- c("F", "Y", "W")

# Assign amino acid groups
df_high_conf <- df_high_conf %>%
  mutate(AA_Group = case_when(
    Variant_AA %in% nonpolar_aliphatic ~ "Nonpolar, aliphatic",
    Variant_AA %in% polar_uncharged ~ "Polar, uncharged",
    Variant_AA %in% positively_charged ~ "Positively charged",
    Variant_AA %in% negatively_charged ~ "Negatively charged",
    Variant_AA %in% nonpolar_aromatic ~ "Nonpolar, aromatic",
    TRUE ~ NA_character_
  )) %>%
  mutate(codon = as.factor(codon))

df_low_conf <- df_low_conf %>%
  mutate(AA_Group = case_when(
    Variant_AA %in% nonpolar_aliphatic ~ "Nonpolar, aliphatic",
    Variant_AA %in% polar_uncharged ~ "Polar, uncharged",
    Variant_AA %in% positively_charged ~ "Positively charged",
    Variant_AA %in% negatively_charged ~ "Negatively charged",
    Variant_AA %in% nonpolar_aromatic ~ "Nonpolar, aromatic",
    TRUE ~ NA_character_
  )) %>%
  mutate(codon = as.factor(codon))

# Aggregate high-confidence fitness scores
summary_high <- df_high_conf %>%
  group_by(codon, AA_Group) %>%
  summarise(mean_fitness_high = mean(fitness_normalized, na.rm = TRUE), .groups = "drop")

# Aggregate low-confidence fitness scores
summary_low <- df_low_conf %>%
  group_by(codon, AA_Group) %>%
  summarise(mean_fitness_low = mean(fitness_normalized, na.rm = TRUE), .groups = "drop")

# Define wild-type amino acid groups
wt_df <- df_high_conf %>%
  distinct(codon, WT_AA) %>%
  mutate(AA_Group_wt = case_when(
    WT_AA %in% nonpolar_aliphatic ~ "Nonpolar, aliphatic",
    WT_AA %in% polar_uncharged ~ "Polar, uncharged",
    WT_AA %in% positively_charged ~ "Positively charged",
    WT_AA %in% negatively_charged ~ "Negatively charged",
    WT_AA %in% nonpolar_aromatic ~ "Nonpolar, aromatic",
    TRUE ~ NA_character_
  ))

# Add missing codon and amino acid group combinations
template_df <- expand.grid(
  codon = unique(c(summary_high$codon, summary_low$codon)),
  AA_Group = unique(c(summary_high$AA_Group, summary_low$AA_Group))
)

summary_df <- template_df %>%
  left_join(summary_high, by = c("codon", "AA_Group")) %>%
  left_join(summary_low, by = c("codon", "AA_Group")) %>%
  left_join(wt_df, by = "codon")

summary_df$wt_match <- ifelse(summary_df$AA_Group == summary_df$AA_Group_wt, TRUE, FALSE)
summary_df$low_confidence <- !is.na(summary_df$mean_fitness_low)

# Define plotted fitness scores
summary_df <- summary_df %>%
  mutate(mean_fitness_plot = ifelse(!is.na(mean_fitness_high), mean_fitness_high, mean_fitness_low))

summary_df <- summary_df %>%
  mutate(mean_fitness_plot = pmax(pmin(mean_fitness_plot, 2), -2))

summary_df$codon <- as.character(summary_df$codon)
summary_df$codon <- factor(summary_df$codon, levels = sort(unique(as.numeric(as.character(summary_df$codon)))))

order_groups <- c("Negatively charged", "Positively charged", "Polar, uncharged", "Nonpolar, aromatic", "Nonpolar, aliphatic")
summary_df$AA_Group <- factor(summary_df$AA_Group, levels = order_groups)

# Generate 2D heatmap segment
plot_segment <- function(data, start, end) {
  ggplot(data, aes(x = codon, y = AA_Group, fill = mean_fitness_plot)) +
    geom_tile(color = "white") +
    geom_point(aes(size = ifelse(wt_match, "wt_dot", "no_dot")), shape = 16, color = "black") +
    geom_point(data = subset(data, is.na(mean_fitness_high) & low_confidence),
               aes(x = codon, y = AA_Group),
               shape = 4, size = 3, color = "red") +
    scale_size_manual(values = c(wt_dot = 1, no_dot = NA), guide = "none") +
    coord_equal() +
    scale_fill_gradient2(low = "#B30000", mid = "#9dfa96", high = "#006400",
                         midpoint = 0, limits = c(-2, 2),
                         name = "Mean missense score") +
    scale_x_discrete(breaks = seq(start, end, by = 20)) +
    scale_y_discrete(expand = c(0, 0), limits = rev(order_groups)) +
    theme_classic() +
    labs(x = "",
         y = "") +
    theme(panel.border = element_rect(colour = "black", fill = NA, size = 0.5),
          axis.text.x = element_text(angle = 90, hjust = 1, size = 8),
          axis.title.x = element_text(size = 16),
          plot.margin = unit(c(-0.5, 0, -0.5, 0), "cm"),
          legend.position = "none")
}

# Define codon segments
codons_per_segment <- args$codon_segment
num_codons <- max(as.numeric(as.character(summary_df$codon)))
num_segments <- ceiling(num_codons / codons_per_segment)

# Generate plots for each segment
plots <- list()
for (i in 1:num_segments) {
  start <- (i - 1) * codons_per_segment + 1
  end <- min(i * codons_per_segment, num_codons)
  
  segment_df <- summary_df %>%
    filter(as.numeric(as.character(codon)) >= start & as.numeric(as.character(codon)) <= end)
  
  plots[[i]] <- plot_segment(segment_df, start, end)
}

# Combine plots
combined_plot <- plot_grid(plotlist = plots, ncol = 1)

# Extract legend
legend <- get_legend(
  ggplot(summary_df, aes(x = codon, y = AA_Group, fill = mean_fitness_plot)) +
    geom_tile(color = "white") +
    coord_equal() +
    scale_fill_gradient2(low = "#B30000", mid = "#9dfa96", high = "#006400",
                         midpoint = 0, limits = c(-2, 2),
                         name = "Mean missense score") +
    theme(legend.position = "bottom",
          legend.title = element_text(size = 12),
          legend.text = element_text(size = 10),
          legend.key.size = unit(1, "lines"),
          legend.spacing.x = unit(0.5, "lines"))
)

# Generate final plot
final_plot <- plot_grid(combined_plot, legend, ncol = 1, rel_heights = c(12, 1))

# Save plot
output_png <- paste0(args$output, ".png")
ggsave(output_png, plot = final_plot, device = "png", width = 20, height = 10, dpi = 600, bg = "white")