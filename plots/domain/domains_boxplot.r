# domains_boxplot.r
#
# This script processes the MLS-SGCA variant count file to generate domain-level boxplots for missense and synonymous variants.
# Usage: Rscript domains_boxplot.r --input <input_file> --missense_output <missense_output_file> --synonymous_output <synonymous_output_file>
#

library(ggplot2)
library(ggsignif)
library(argparse)

parse_args <- function() {
  parser <- ArgumentParser(description = 'Generate domain-level boxplots from MLS-SGCA variant count file.')
  parser$add_argument('-i', '--input', required = TRUE, help = 'Input MLS-SGCA variant count file')
  parser$add_argument('-m', '--missense_output', required = TRUE, help = 'Output PDF for missense variants')
  parser$add_argument('-s', '--synonymous_output', required = TRUE, help = 'Output PDF for synonymous variants')
  return(parser$parse_args())
}

args <- parse_args()

df <- read.delim(args$input)

# Filter data
df <- df[df$confidence == "HIGH",]
df$fitness_normalized <- as.numeric(df$fitness_normalized)
df$codon <- as.numeric(df$codon)

# Define SGCA domains
make_sgca_domains <- function(df) {
  signal <- subset(df, codon >= 1 & codon <= 23)
  cdhl <- subset(df, codon >= 24 & codon <= 131)
  sea <- subset(df, codon >= 132 & codon <= 251)
  tmp <- subset(df, codon >= 252 & codon <= 285)
  tmh <- subset(df, codon >= 286 & codon <= 315)
  cyto <- subset(df, codon >= 316 & codon <= 387)
  
  signal$domain <- "Signal Peptide"
  cdhl$domain <- "CDHL Domain"
  sea$domain <- "SEA Domain"
  tmp$domain <- "TM-proximal Loop"
  tmh$domain <- "Transmembrane Helix"
  cyto$domain <- "Cytoplasmic Domain"
  
  out <- rbind(signal, cdhl, sea, tmp, tmh, cyto)
  
  domain_levels <- c("Signal Peptide",
                     "CDHL Domain",
                     "SEA Domain",
                     "TM-proximal Loop",
                     "Transmembrane Helix",
                     "Cytoplasmic Domain")
  
  out$domain <- factor(out$domain, levels = domain_levels)
  return(out)
}

# Define domain colors
domain_colors <- c("Signal Peptide" = "gray45",
                   "CDHL Domain" = "#4F8FD8",
                   "SEA Domain" = "#42C982",
                   "TM-proximal Loop" = "#FFD91A",
                   "Transmembrane Helix" = "#35C9C6",
                   "Cytoplasmic Domain" = "#9E83D6")

domain_levels <- c("Signal Peptide",
                   "CDHL Domain",
                   "SEA Domain",
                   "TM-proximal Loop",
                   "Transmembrane Helix",
                   "Cytoplasmic Domain")

# Generate domain plot
make_domain_plot <- function(class_name, plot_title, output_file) {
  
  df_class <- subset(df, classification == class_name)
  df_class <- make_sgca_domains(df_class)
  df_class <- df_class[!is.na(df_class$fitness_normalized),]
  
  comparisons_list <- list(
    c("Signal Peptide", "CDHL Domain"),
    c("CDHL Domain", "SEA Domain"),
    c("SEA Domain", "TM-proximal Loop"),
    c("TM-proximal Loop", "Transmembrane Helix"),
    c("Transmembrane Helix", "Cytoplasmic Domain")
  )
  
  y_max <- max(df_class$fitness_normalized, na.rm = TRUE)
  y_min <- min(df_class$fitness_normalized, na.rm = TRUE)
  
  signif_y <- y_max + c(0.25, 0.55, 0.85, 1.15, 1.45)
  count_y <- y_min - 0.35
  
  give.n <- function(x) {
    return(c(y = count_y, label = length(x), size = 8))
  }
  
  plot <- ggplot(df_class, aes(x = factor(domain, levels = domain_levels),
                               y = fitness_normalized,
                               color = domain)) +
    theme_bw() +
    scale_color_manual(values = domain_colors) +
    geom_violin(linewidth = 0.6) +
    geom_boxplot(width = 0.1, outlier.size = 3) +
    geom_signif(comparisons = comparisons_list,
                y_position = signif_y,
                color = "black") +
    scale_y_continuous("MLS (Normalized)") +
    geom_hline(yintercept = 0,
               linetype = "dashed",
               color = "black",
               linewidth = 0.5) +
    scale_x_discrete(name = "") +
    ggtitle(plot_title) +
    stat_summary(fun.data = give.n,
                 geom = "text",
                 position = position_dodge(width = 0.75)) +
    theme(legend.position = "none",
          panel.background = element_rect(fill = "white"),
          plot.background = element_rect(fill = "white"),
          panel.border = element_rect(colour = "black", linewidth = 1.5),
          axis.text.y = element_text(size = 20, colour = "black"),
          axis.title.y = element_text(size = 25, colour = "black", vjust = 1.5),
          axis.text.x = element_text(size = 14, colour = "black", angle = 35, hjust = 1),
          axis.title.x = element_text(size = 10, colour = "black"),
          panel.grid.major = element_line(colour = "white", linewidth = 0.5),
          panel.grid.minor = element_line(colour = "white", linewidth = 0.5),
          axis.ticks = element_blank(),
          plot.title = element_text(size = 20),
          plot.subtitle = element_text(size = 11))
  
  ggsave(filename = output_file, plot = plot, width = 9, height = 6)
  
  return(plot)
}

# Generate plots
missense_plot <- make_domain_plot("Missense", "SGCA Missense Variants", args$missense_output)
synonymous_plot <- make_domain_plot("Synonymous", "SGCA Synonymous Variants", args$synonymous_output)

# Generate summary stats
missense_domains <- make_sgca_domains(subset(df, classification == "Missense"))
synonymous_domains <- make_sgca_domains(subset(df, classification == "Synonymous"))

print("Missense medians by domain:")
print(tapply(missense_domains$fitness_normalized,
             missense_domains$domain,
             median,
             na.rm = TRUE))

print("Synonymous medians by domain:")
print(tapply(synonymous_domains$fitness_normalized,
             synonymous_domains$domain,
             median,
             na.rm = TRUE))