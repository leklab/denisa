# lollipop_plot_clinvar.r
#
# This script processes the MLS-SGCA variant count file to generate ClinVar lollipop plots.
# Usage: Rscript lollipop_plot_clinvar.r --input <input_file> --with_domains_output <with_domains_output_prefix> --no_domains_output <no_domains_output_prefix>
#

library(ggplot2)
library(dplyr)
library(argparse)

parse_args <- function() {
  parser <- ArgumentParser(description = 'Generate ClinVar lollipop plots from MLS-SGCA variant count file.')
  parser$add_argument('-i', '--input', required = TRUE, help = 'Input MLS-SGCA variant count file')
  parser$add_argument('-w', '--with_domains_output', required = TRUE, help = 'Output file prefix for plot with domains')
  parser$add_argument('-n', '--no_domains_output', required = TRUE, help = 'Output file prefix for plot without domains')
  return(parser$parse_args())
}

args <- parse_args()

df <- read.delim(args$input)

# Filter data
df <- df[df$confidence == "HIGH",]

# Keep ClinVar pathogenic categories
plot_df <- df %>%
  mutate(codon = as.numeric(codon),
         Clinvar_clinical_significance = trimws(Clinvar_clinical_significance),
         clinvar_group = case_when(
           Clinvar_clinical_significance == "Pathogenic" ~ "Pathogenic",
           Clinvar_clinical_significance == "Pathogenic/Likely pathogenic" ~ "Pathogenic/Likely Pathogenic",
           Clinvar_clinical_significance == "Likely pathogenic" ~ "Likely Pathogenic",
           TRUE ~ NA_character_
         )) %>%
  filter(!is.na(codon)) %>%
  filter(!is.na(clinvar_group))

plot_df$clinvar_group <- factor(plot_df$clinvar_group,
                                levels = c("Pathogenic",
                                           "Pathogenic/Likely Pathogenic",
                                           "Likely Pathogenic"))

# Define colors
clinvar_colors <- c("Pathogenic" = "#EE7772",
                    "Pathogenic/Likely Pathogenic" = "#E9A148",
                    "Likely Pathogenic" = "#E2C842")

domain_colors <- c("Signal Peptide" = "gray55",
                   "CDHL Domain" = "#5C8FDC",
                   "SEA Domain" = "#55CC81",
                   "TM-proximal Loop" = "#F1C40F",
                   "Transmembrane Helix" = "#49D0C8",
                   "Cytoplasmic Domain" = "#9C86D8")

# Define SGCA domains
protein_length <- 387

domain_df <- data.frame(domain = c("Signal Peptide",
                                   "CDHL Domain",
                                   "SEA Domain",
                                   "TM-proximal Loop",
                                   "Transmembrane Helix",
                                   "Cytoplasmic Domain"),
                        start = c(1, 24, 132, 252, 286, 316),
                        end = c(23, 131, 251, 285, 315, 387),
                        stringsAsFactors = FALSE)

domain_df$domain <- factor(domain_df$domain, levels = domain_df$domain)

# Generate ClinVar lollipop plot
make_lollipop_plot <- function(with_domains = TRUE) {
  
  baseline_y <- 0.00
  stem_top_y <- 0.10
  point_y <- 0.10
  
  domain_ymin <- -0.030
  domain_ymax <- -0.012
  
  sgca_label_y <- 0.21
  endpoint_label_y <- -0.080
  
  left_label_x <- 2
  right_label_x <- protein_length - 2
  
  plot <- ggplot()
  
  if (with_domains) {
    plot <- plot +
      geom_rect(data = domain_df,
                aes(xmin = start,
                    xmax = end,
                    ymin = domain_ymin,
                    ymax = domain_ymax,
                    fill = domain),
                color = NA) +
      scale_fill_manual(values = domain_colors, guide = "none")
  }
  
  plot <- plot +
    geom_segment(aes(x = 1,
                     xend = protein_length,
                     y = baseline_y,
                     yend = baseline_y),
                 color = "gray60",
                 linewidth = 1.7) +
    geom_segment(data = plot_df,
                 aes(x = codon,
                     xend = codon,
                     y = baseline_y,
                     yend = stem_top_y,
                     color = clinvar_group),
                 linewidth = 0.70) +
    geom_point(data = plot_df,
               aes(x = codon,
                   y = point_y,
                   color = clinvar_group),
               size = 2.7) +
    annotate("text",
             x = 1,
             y = sgca_label_y,
             label = "SGCA",
             hjust = 0,
             vjust = 1,
             size = 9,
             color = "black") +
    annotate("text",
             x = left_label_x,
             y = endpoint_label_y,
             label = "1",
             hjust = 0,
             vjust = 1,
             size = 5.5,
             color = "black") +
    annotate("text",
             x = right_label_x,
             y = endpoint_label_y,
             label = as.character(protein_length),
             hjust = 1,
             vjust = 1,
             size = 5.5,
             color = "black") +
    scale_color_manual(values = clinvar_colors,
                       breaks = c("Pathogenic",
                                  "Pathogenic/Likely Pathogenic",
                                  "Likely Pathogenic"),
                       name = NULL) +
    scale_x_continuous(limits = c(0, protein_length + 4),
                       expand = c(0, 0)) +
    scale_y_continuous(limits = c(-0.10, 0.23),
                       expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    labs(x = NULL,
         y = NULL) +
    theme_classic() +
    theme(axis.line = element_blank(),
          axis.ticks = element_blank(),
          axis.text.x = element_blank(),
          axis.text.y = element_blank(),
          axis.title = element_blank(),
          legend.position = "bottom",
          legend.direction = "horizontal",
          legend.justification = "center",
          legend.background = element_rect(fill = "white", colour = "gray75", linewidth = 0.8),
          legend.key = element_blank(),
          legend.key.width = unit(0.65, "cm"),
          legend.key.height = unit(0.35, "cm"),
          legend.text = element_text(size = 15, colour = "black"),
          legend.box.margin = margin(t = 8, r = 0, b = 0, l = 0),
          plot.margin = margin(t = 15, r = 28, b = 10, l = 28)) +
    guides(color = guide_legend(override.aes = list(size = 5, linewidth = 1.2),
                                nrow = 1,
                                byrow = TRUE))
  
  return(plot)
}

# Generate plots
plot_with_domains <- make_lollipop_plot(with_domains = TRUE)
plot_without_domains <- make_lollipop_plot(with_domains = FALSE)

# Save plots
ggsave(paste0(args$with_domains_output, ".pdf"),
       plot = plot_with_domains,
       width = 20,
       height = 3.2,
       units = "in")

ggsave(paste0(args$with_domains_output, ".png"),
       plot = plot_with_domains,
       width = 20,
       height = 3.2,
       units = "in",
       dpi = 600)

ggsave(paste0(args$no_domains_output, ".pdf"),
       plot = plot_without_domains,
       width = 20,
       height = 3.2,
       units = "in")

ggsave(paste0(args$no_domains_output, ".png"),
       plot = plot_without_domains,
       width = 20,
       height = 3.2,
       units = "in",
       dpi = 600)