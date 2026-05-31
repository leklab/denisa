# alphamis_cor.r
#
# This script processes the MLS-SGCA variant count file to generate an AlphaMissense versus MLS density plot.
# Usage: Rscript alphamis_cor.r --input <input_file> --output <output_prefix>
#

library(ggplot2)
library(argparse)

parse_args <- function() {
  parser <- ArgumentParser(description = 'Generate AlphaMissense versus MLS density plot from MLS-SGCA variant count file.')
  parser$add_argument('-i', '--input', required = TRUE, help = 'Input MLS-SGCA variant count file')
  parser$add_argument('-o', '--output', required = TRUE, help = 'Output file prefix')
  return(parser$parse_args())
}

args <- parse_args()

df <- read.delim(args$input, stringsAsFactors = FALSE)

# Filter data
df <- df[df$confidence == "HIGH",]
df <- df[df$classification == "Missense",]

df$alphamissense <- as.numeric(df$alphamissense)
df <- df[df$alphamissense != 0,]

variant_count_number <- nrow(df)

# Generate AlphaMissense density plot
plot <- ggplot(df, aes(x = alphamissense, y = fitness_normalized)) +
  geom_density_2d_filled(contour_var = "count") +
  geom_point(alpha = 0.05, color = "yellow") +
  geom_smooth(method = lm,
              se = FALSE,
              linewidth = 1,
              linetype = "dashed",
              color = "white") +
  ylab("MLS (normalized)") +
  xlab("AlphaMissense") +
  labs(title = "SGCA",
       subtitle = paste(variant_count_number, "variants")) +
  theme_bw() +
  theme(panel.background = element_rect(fill = "white"),
        plot.background = element_rect(fill = "white"),
        panel.border = element_rect(colour = "black"),
        axis.text.y = element_text(size = 14, colour = "black"),
        axis.title.y = element_text(size = 22, colour = "black"),
        axis.text.x = element_text(size = 14, colour = "black"),
        axis.title.x = element_text(size = 22, colour = "black"),
        panel.grid.major = element_line(colour = "white", linewidth = 0.5),
        panel.grid.minor = element_line(colour = "white", linewidth = 0.5),
        axis.ticks = element_blank(),
        plot.title = element_text(size = 20),
        plot.subtitle = element_text(size = 18),
        legend.text = element_text(colour = "black", size = 12.2),
        legend.position = "top",
        legend.title = element_text(colour = "black", size = 12.2),
        legend.background = element_rect(linetype = "solid", colour = "black")) +
  guides(fill = guide_legend(title = "Count"))

# Save plot
ggsave(paste0(args$output, ".png"),
       plot = plot,
       dpi = 300,
       height = 10)

ggsave(paste0(args$output, ".pdf"),
       plot = plot,
       height = 10)