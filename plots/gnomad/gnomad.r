# gnomad.r
#
# This script processes the MLS-SGCA variant count file to generate a gnomAD allele frequency scatter plot.
# Usage: Rscript gnomad.r --input <input_file> --output <output_file>
#

library(ggplot2)
library(scales)
library(RColorBrewer)
library(dplyr)
library(argparse)

parse_args <- function() {
  parser <- ArgumentParser(description = 'Generate gnomAD allele frequency scatter plot from MLS-SGCA variant count file.')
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
df <- df[!df$block == "blk5",]

# Filter data
df$gnomad4[is.na(df$gnomad4)] <- 0
df$gnomad_v4_genome_exome_af <- df$gnomad4

df <- df[df$gnomad_v4_genome_exome_af != 0,]
df <- df[is.finite(df$fitness_normalized),]

# Define axis limits
min_allele_freq <- min(df$gnomad_v4_genome_exome_af) - 0.06
max_allele_freq <- max(df$gnomad_v4_genome_exome_af) + 0.06

# Define colors
color_palette <- c("lightblue", "red", "darkred", "darkgreen")

# Arrange data
df <- df %>%
  arrange(factor(classification, levels = c("Missense", "Synonymous", "Nonsense", "Start-loss")))

variant_count_number <- nrow(df)

# Generate gnomAD scatter plot
plot <- ggplot(df, aes(x = gnomad_v4_genome_exome_af,
                       y = fitness_normalized,
                       color = classification)) +
  geom_jitter(size = 3, width = 0.05, height = 0.05) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", size = 1) +
  scale_x_continuous(trans = "log10",
                     limits = c(min_allele_freq, max_allele_freq),
                     labels = function(x) parse(text = format(x, scientific = FALSE))) +
  scale_color_manual(values = color_palette) +
  labs(x = "gnomAD v4 Allele Frequency",
       y = "log2(Functional Score)",
       color = "Classification",
       title = "SGCA",
       subtitle = paste(variant_count_number, "variants")) +
  theme_bw() +
  theme(panel.border = element_rect(color = "black", size = 1.5),
        axis.text.y = element_text(size = 20, colour = "black"),
        axis.title.y = element_text(size = 22, colour = "black", vjust = 1.5),
        axis.text.x = element_text(size = 20, colour = "black"),
        axis.title.x = element_text(size = 22, colour = "black", vjust = 1.5),
        panel.grid.major = element_line(colour = "white", size = 0.5),
        panel.grid.minor = element_line(colour = "white", size = 0.5),
        axis.ticks = element_blank(),
        plot.title = element_text(size = 20),
        plot.subtitle = element_text(size = 18),
        legend.text = element_text(colour = "black", size = 16),
        legend.position = c(0.84, 0.15),
        legend.title = element_text(colour = "black", size = 18),
        legend.background = element_rect(linetype = "solid", colour = "black", fill = NA)) +
  guides(fill = guide_legend(title = "Variant type"))

# Save plot
ggsave(filename = args$output, plot = plot)