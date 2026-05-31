# variant_class.r
#
# This script processes the MLS-SGCA variant count file to generate a variant classification violin plot.
# Usage: Rscript variant_class.r --input <input_file> --output <output_file>
#

library(ggplot2)
library(ggsignif)
library(stringr)
library(argparse)

parse_args <- function() {
  parser <- ArgumentParser(description = 'Generate variant classification violin plot from MLS-SGCA variant count file.')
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
df$gnomad4[is.na(df$gnomad4)] <- 0
df <- df[df$functional_score != 0,]
df$fitness_normalized <- log2(df$functional_score)

# Define modified classifications
df$classification_mod <- with(df, ifelse(
  classification == "Synonymous", "Synonymous",
  ifelse(classification == "Missense" & codon <= 316, "Missense: before p.317",
         ifelse(classification == "Missense" & codon > 316, "Missense: p.317 and after",
                ifelse(classification == "Nonsense" & codon <= 316, "Nonsense: before p.317",
                       ifelse(classification == "Nonsense" & codon > 316, "Nonsense: p.317 and after",
                              ifelse(classification == "Start-loss", "Start-loss", NA)))))))

# Define classification order
level_order <- c("Synonymous", "Missense: before p.317", "Missense: p.317 and after",
                 "Nonsense: before p.317", "Nonsense: p.317 and after", "Start-loss")

df <- df[df$classification_mod %in% level_order,]
df$classification_mod <- factor(df$classification_mod, levels = level_order)

# Define comparisons
comparisons <- list(
  c("Synonymous", "Missense: before p.317"),
  c("Synonymous", "Missense: p.317 and after"),
  c("Missense: before p.317", "Missense: p.317 and after"),
  c("Synonymous", "Nonsense: before p.317"),
  c("Synonymous", "Nonsense: p.317 and after"),
  c("Nonsense: before p.317", "Nonsense: p.317 and after"),
  c("Missense: before p.317", "Nonsense: before p.317"),
  c("Missense: p.317 and after", "Nonsense: p.317 and after"),
  c("Nonsense: before p.317", "Start-loss")
)

give.n <- function(x) {
  c(y = min(df$fitness_normalized) - 1, label = length(x))
}

wrap_lab <- function(x) {
  str_wrap(x, width = 14)
}

# Generate variant classification violin plot
plot <- ggplot(df, aes(classification_mod, fitness_normalized, color = classification_mod)) +
  geom_violin(lwd = 0.6) +
  geom_boxplot(width = 0.1, outlier.size = 3, fill = NA) +
  geom_signif(comparisons = comparisons,
              step_increase = 0.3,
              map_signif_level = FALSE,
              color = "black",
              test = wilcox.test,
              textsize = 3.5) +
  scale_color_manual(values = c("Synonymous" = "darkgreen",
                                "Missense: before p.317" = "lightblue",
                                "Missense: p.317 and after" = "lightblue",
                                "Nonsense: before p.317" = "red",
                                "Nonsense: p.317 and after" = "red",
                                "Start-loss" = "darkred")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", size = 0.5) +
  stat_summary(fun.data = give.n, geom = "text", position = position_dodge(width = 0.75), size = 4) +
  scale_x_discrete(labels = wrap_lab) +
  labs(title = "SGCA - All Blocks",
       subtitle = paste(nrow(df), "variants"),
       y = "log2(Functional Score)") +
  theme_bw() +
  theme(legend.position = "none",
        panel.background = element_rect(fill = "white"),
        plot.background = element_rect(fill = "white"),
        panel.border = element_rect(colour = "black", size = 1.5),
        axis.text.y = element_text(size = 12, colour = "black"),
        axis.title.y = element_text(size = 14, colour = "black", vjust = 1.5),
        axis.text.x = element_text(size = 12, colour = "black", lineheight = 0.9),
        axis.title.x = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(size = 20),
        plot.subtitle = element_text(size = 18))

# Save plot
ggsave(args$output, plot = plot, device = "pdf", width = 8, height = 6, bg = "white")