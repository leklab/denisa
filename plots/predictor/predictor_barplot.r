# predictor_barplot.r
#
# This script processes the MLS-SGCA variant count file to generate an absolute Spearman rho bar plot for variant effect predictors.
# Usage: Rscript predictor_barplot.r --input <input_file> --output <output_prefix>
#

library(dplyr)
library(ggplot2)
library(tibble)
library(argparse)

parse_args <- function() {
  parser <- ArgumentParser(description = 'Generate absolute Spearman rho predictor bar plot from MLS-SGCA variant count file.')
  parser$add_argument('-i', '--input', required = TRUE, help = 'Input MLS-SGCA variant count file')
  parser$add_argument('-o', '--output', required = TRUE, help = 'Output file prefix')
  return(parser$parse_args())
}

args <- parse_args()

df <- read.delim(args$input, stringsAsFactors = FALSE)

# Define blocks
breaks <- c(-Inf, 205, 444, 683, 922, Inf)
labels <- c("blk1", "blk2", "blk3", "blk4", "blk5")
df$block <- cut(df$site, breaks = breaks, labels = labels)

# Filter data
df <- df[df$classification == "Missense",]
df <- df[df$confidence == "HIGH",]

# Define predictor columns
predictor_cols <- c("alphamissense",
                    "primateAI_3D",
                    "revel_score",
                    "MutScore",
                    "esm1b",
                    "cadd",
                    "Maverick_RecScore",
                    "meta_svm_score",
                    "mvp_rankscore")

required_cols <- c("fitness_normalized", predictor_cols)

missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Prepare predictor scores
df <- df %>%
  mutate(across(all_of(required_cols), ~ ifelse(is.na(.), 0, .))) %>%
  mutate(across(all_of(required_cols), as.numeric)) %>%
  filter(alphamissense != 0 &
           primateAI_3D != 0 &
           revel_score != 0 &
           MutScore != 0 &
           esm1b != 0 &
           cadd != 0 &
           Maverick_RecScore != 0 &
           meta_svm_score != 0 &
           mvp_rankscore != 0 &
           fitness_normalized != 0)

# Calculate absolute Spearman correlations
calc_abs_spearman <- function(x, y) {
  abs(as.numeric(cor.test(x, y, method = "spearman", exact = FALSE)$estimate))
}

rho_df <- tibble(
  Gene = "SGCA",
  Predictor = c("AlphaMissense",
                "PrimateAI-3D",
                "REVEL",
                "MutScore",
                "ESM1b",
                "CADD",
                "MAVERICK",
                "metaSVM",
                "MVP"),
  rho = c(calc_abs_spearman(df$alphamissense, df$fitness_normalized),
          calc_abs_spearman(df$primateAI_3D, df$fitness_normalized),
          calc_abs_spearman(df$revel_score, df$fitness_normalized),
          calc_abs_spearman(df$MutScore, df$fitness_normalized),
          calc_abs_spearman(df$esm1b, df$fitness_normalized),
          calc_abs_spearman(df$cadd, df$fitness_normalized),
          calc_abs_spearman(df$Maverick_RecScore, df$fitness_normalized),
          calc_abs_spearman(df$meta_svm_score, df$fitness_normalized),
          calc_abs_spearman(df$mvp_rankscore, df$fitness_normalized))
)

# Define predictor order
predictor_order <- c("AlphaMissense",
                     "PrimateAI-3D",
                     "REVEL",
                     "MutScore",
                     "ESM1b",
                     "CADD",
                     "MAVERICK",
                     "metaSVM",
                     "MVP")

rho_df$Predictor <- factor(rho_df$Predictor, levels = predictor_order)
rho_df$Gene <- factor(rho_df$Gene, levels = "SGCA")

# Define colors
predictor_colors <- c("AlphaMissense" = "#FDE2E0",
                      "PrimateAI-3D" = "#800080",
                      "REVEL" = "#1AFF00",
                      "MutScore" = "#F8B6C1",
                      "ESM1b" = "#0B7A36",
                      "CADD" = "#CFCFCF",
                      "MAVERICK" = "#4D4D4D",
                      "metaSVM" = "#A9D8E6",
                      "MVP" = "#D9DBF6")

# Generate Spearman rho bar plot
plot <- ggplot(rho_df, aes(x = Predictor, y = rho, fill = Predictor)) +
  geom_col(width = 0.72,
           color = "black",
           linewidth = 1.1) +
  scale_fill_manual(values = predictor_colors, drop = FALSE) +
  scale_y_continuous(limits = c(0, 0.8),
                     breaks = seq(0, 0.8, 0.2),
                     expand = c(0, 0)) +
  labs(x = "SGCA",
       y = "Absolute Spearman's rho",
       fill = NULL) +
  theme_classic(base_size = 18) +
  theme(axis.line = element_line(color = "black", linewidth = 1.2),
        axis.ticks = element_line(color = "black", linewidth = 1.2),
        axis.ticks.length = unit(0.18, "cm"),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.y = element_text(color = "black", size = 16, face = "bold"),
        axis.title.y = element_text(color = "black", size = 20, face = "bold", margin = margin(r = 10)),
        axis.title.x = element_text(color = "black", size = 22, face = "bold.italic", margin = margin(t = 8)),
        legend.position = "right",
        legend.text = element_text(size = 15, color = "black"),
        legend.key.size = unit(0.45, "cm"),
        plot.margin = margin(15, 20, 15, 25)) +
  guides(fill = guide_legend(override.aes = list(color = "black", linewidth = 1.1)))

# Save plot
ggsave(paste0(args$output, ".png"),
       plot = plot,
       width = 6.2,
       height = 4.2,
       units = "in",
       dpi = 600)

ggsave(paste0(args$output, ".pdf"),
       plot = plot,
       width = 6.2,
       height = 4.2,
       units = "in",
       device = cairo_pdf)