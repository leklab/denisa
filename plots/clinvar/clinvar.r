# clinvar.r
#
# This script processes the MLS-SGCA variant count file to generate a ClinVar interpretation violin plot.
# Usage: Rscript clinvar.r --input <input_file> --output <output_file>
#

library(ggplot2)
library(dplyr)
library(argparse)

parse_args <- function() {
  parser <- ArgumentParser(description = 'Generate ClinVar interpretation violin plot from MLS-SGCA variant count file.')
  parser$add_argument('-i', '--input', required = TRUE, help = 'Input MLS-SGCA variant count file')
  parser$add_argument('-o', '--output', required = TRUE, help = 'Output PDF')
  return(parser$parse_args())
}

args <- parse_args()

df <- read.delim(args$input)

# Define blocks
breaks <- c(-Inf, 205, 444, 683, 922, Inf)
labels <- c("blk1", "blk2", "blk3", "blk4", "blk5")
df$block <- cut(df$site, breaks = breaks, labels = labels)

# Filter data
df <- df[df$codon <= 316,]
df <- df[df$functional_score != 0,]
df$gnomad4[is.na(df$gnomad4)] <- 0
df$fitness_normalized <- log2(df$functional_score)

all_blocks <- df

# Filter ClinVar variants
all_blocks_clinvar <- all_blocks[!is.na(all_blocks$Clinvar_clinical_significance) &
                                   all_blocks$Clinvar_clinical_significance != "Conflicting classifications of pathogenicity" &
                                   all_blocks$Clinvar_clinical_significance != "no interpretation for the single variant",]

# Define ClinVar order
level_order <- c("Benign", "Likely benign", "Uncertain significance", "Likely pathogenic",
                 "Pathogenic/Likely pathogenic", "Pathogenic")

simplified_labels <- c("B", "LB", "VUS", "LP", "P/LP", "P")

give.n <- function(x) {
  return(c(y = 3.4, label = length(x), size = 10))
}

variant_count_number <- nrow(all_blocks_clinvar)

# Generate ClinVar violin plot
plot <- ggplot(all_blocks_clinvar, aes(x = factor(Clinvar_clinical_significance, level_order),
                                       y = fitness_normalized,
                                       color = Clinvar_clinical_significance)) +
  geom_violin(lwd = 0.6) +
  geom_boxplot(width = 0.1, outlier.size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", size = 0.5) +
  stat_summary(fun.data = give.n, geom = "text", fun.y = median, position = position_dodge(width = 0.75)) +
  scale_color_manual(values = c("darkgreen", "darkgreen", "red", "red", "red", "lightblue")) +
  scale_y_continuous("SMuRF score") +
  scale_x_discrete(name = "", labels = simplified_labels) +
  labs(title = "SGCA", subtitle = paste(variant_count_number, "variants")) +
  theme_bw() +
  theme(legend.position = "none",
        panel.background = element_rect(fill = "white"),
        plot.background = element_rect(fill = "white"),
        panel.border = element_rect(color = "black", size = 1.5),
        panel.grid.major = element_line(colour = "white", size = 0.5),
        panel.grid.minor = element_line(colour = "white", size = 0.5),
        axis.text.y = element_text(size = 18, colour = "black"),
        axis.title.y = element_text(size = 18, colour = "black", vjust = 1.5),
        axis.text.x = element_text(size = 18, colour = "black"),
        axis.title.x = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(size = 20),
        plot.subtitle = element_text(size = 18),
        plot.margin = unit(c(0.5, 1, 1, 1), "cm"))

# Save plot
ggsave(filename = args$output, plot = plot, width = 7)