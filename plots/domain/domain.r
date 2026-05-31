# domain.r
#
# This script processes the MLS-SGCA variant count file to generate a protein domain plot of nonsense variants.
# Usage: Rscript domain.r --input <input_file> --output <output_file>
#

library(ggplot2)
library(scales)
library(RColorBrewer)
library(dplyr)
library(grid)
library(colorspace)
library(argparse)

parse_args <- function() {
  parser <- ArgumentParser(description = 'Generate protein domain plot from MLS-SGCA variant count file.')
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
df <- df[df$functional_score != 0,]
df <- df[df$classification == "Nonsense",]

# Define domains
prot_len <- 387

domains <- tibble::tribble(
  ~domain,                 ~xmin, ~xmax, ~fill,
  "Signal Peptide",             1,    23, "#A9A9A9",
  "CDHL Domain",               24,   131, "#AFCBF5",
  "SEA Domain",               132,   251, "#8FD8A5",
  "TM-proximal Loop",         252,   285, "#FFE680",
  "Transmembrane Helix",      286,   315, "#66CFC4",
  "Cytoplasmic Domain",       316,   387, "#BCA6E8"
) %>%
  mutate(border_col = colorspace::darken(fill, amount = 0.35))

lab_df <- domains %>%
  mutate(x = (xmin + xmax) / 2,
         y = 0.065,
         label = domain)

# Prepare plot data
df_plot <- df %>%
  mutate(log2_fs = ifelse(is.infinite(log2(functional_score)), NA_real_, log2(functional_score)))

# Generate domain plot
plot <- ggplot() +
  geom_vline(xintercept = seq(50, prot_len, by = 50),
             colour = "grey95", linewidth = 0.35) +
  geom_rect(data = domains,
            aes(xmin = xmin, xmax = xmax,
                ymin = -0.022, ymax = 0.022, fill = domain),
            colour = NA) +
  scale_fill_manual(values = setNames(domains$fill, domains$domain), guide = "none") +
  geom_rect(data = domains[1,],
            aes(xmin = xmin, xmax = xmax, ymin = -0.022, ymax = 0.022),
            fill = NA, colour = domains$border_col[1], linewidth = 1.0) +
  geom_rect(data = domains[2,],
            aes(xmin = xmin, xmax = xmax, ymin = -0.022, ymax = 0.022),
            fill = NA, colour = domains$border_col[2], linewidth = 1.0) +
  geom_rect(data = domains[3,],
            aes(xmin = xmin, xmax = xmax, ymin = -0.022, ymax = 0.022),
            fill = NA, colour = domains$border_col[3], linewidth = 1.0) +
  geom_rect(data = domains[4,],
            aes(xmin = xmin, xmax = xmax, ymin = -0.022, ymax = 0.022),
            fill = NA, colour = domains$border_col[4], linewidth = 1.0) +
  geom_rect(data = domains[5,],
            aes(xmin = xmin, xmax = xmax, ymin = -0.022, ymax = 0.022),
            fill = NA, colour = domains$border_col[5], linewidth = 1.0) +
  geom_rect(data = domains[6,],
            aes(xmin = xmin, xmax = xmax, ymin = -0.022, ymax = 0.022),
            fill = NA, colour = domains$border_col[6], linewidth = 1.0) +
  geom_vline(xintercept = c(23, 131, 251, 285, 315, 316),
             linetype = "dashed", colour = "grey55", linewidth = 0.5) +
  geom_text(data = lab_df,
            aes(x = x, y = y, label = label),
            colour = "black", vjust = 0, size = 3.0,
            family = "Arial", fontface = "bold") +
  geom_point(data = df_plot,
             aes(x = codon, y = 0, colour = log2_fs),
             shape = 4, size = 3.0, stroke = 1.5) +
  scale_colour_gradient2(low = "#B30000", mid = "#9dfa96", high = "#006400",
                         midpoint = 0, limits = c(-3, 3), oob = squish,
                         breaks = c(-3, 0, 3), labels = c("-3.0", "0.0", "3.0"),
                         name = expression(bold(log[2]*"(Functional Score)"))) +
  guides(colour = guide_colourbar(title.position = "top", title.hjust = 0.5,
                                  barwidth = unit(3, "mm"), barheight = unit(65, "mm"),
                                  ticks = TRUE)) +
  scale_x_continuous(name = "Amino Acid Position",
                     limits = c(0, prot_len),
                     breaks = seq(0, prot_len, by = 50),
                     expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(NULL, breaks = NULL,
                     limits = c(-0.05, 0.11), expand = c(0, 0)) +
  theme_classic(base_size = 14, base_family = "Arial") +
  theme(axis.title.x = element_text(face = "bold"),
        axis.text.x = element_text(face = "bold"),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.line.y = element_blank(),
        legend.position = "right",
        legend.title = element_text(angle = 0, face = "bold"),
        legend.text = element_text(face = "bold"),
        plot.margin = margin(6, 80, 6, 8)) +
  coord_cartesian(clip = "off")

# Save plot
ggsave(args$output, plot = plot, device = "pdf", width = 14, height = 4, bg = "white")