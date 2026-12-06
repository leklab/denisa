# Figure 3C

library(ggplot2)
library(argparse)

parse_args <- function() {
  parser <- ArgumentParser(description = "Generate the SGCA MAVERICK-versus-SMuRF scatter plot.")
  parser$add_argument("-i", "--input", required = TRUE, help = "Input annotated SGCA variant table")
  parser$add_argument("-o", "--output", required = TRUE, help = "Output PNG path")
  return(parser$parse_args())
}

args <- parse_args()

input_file <- args$input

df <- read.delim(input_file)
df <- subset(df, confidence == "HIGH" & classification == "Missense")

df$Maverick_RecScore <- as.numeric(df$Maverick_RecScore)
df$fitness_normalized <- as.numeric(df$fitness_normalized)
df$codon <- as.numeric(df$codon)

df <- subset(
  df,
  complete.cases(Maverick_RecScore, fitness_normalized, codon) &
    Maverick_RecScore != 0
)

domain_colors <- c(
  "Signal Peptide"      = "gray45",
  "CDHL Domain"         = "#4F8FD8",
  "SEA Domain"          = "#42C982",
  "TM-proximal Loop"    = "#FFD91A",
  "Transmembrane Helix" = "#35C9C6",
  "Cytoplasmic Domain"  = "#9E83D6"
)

domain_fills <- domain_colors
domain_fills["Transmembrane Helix"] <- NA_character_

domain_labels <- c("SP", "CDHL", "SEA", "TM-prox", "TM", "Cyt")

df$domain <- cut(
  df$codon,
  breaks = c(0, 23, 131, 251, 285, 315, 387),
  labels = names(domain_colors)
)

draw_order <- c(
  "Cytoplasmic Domain",
  "Signal Peptide",
  "CDHL Domain",
  "SEA Domain",
  "TM-proximal Loop",
  "Transmembrane Helix"
)

df <- df[order(match(df$domain, draw_order)), ]

rho <- cor(
  df$Maverick_RecScore,
  df$fitness_normalized,
  method = "spearman"
)

rho_label <- sprintf('paste("Spearman ", rho, " = %.2f")', rho)

xmin <- -0.03
xmax <- 1.03
ymin <- -3.5
ymax <- 3.5

spearman_x <- xmin + 0.04 * (xmax - xmin)
spearman_y <- ymax - 0.04 * (ymax - ymin)

plot <- ggplot(df, aes(x = Maverick_RecScore, y = fitness_normalized)) +

  geom_point(
    aes(fill = domain, color = domain),
    shape = 21,
    size = 1.5,
    stroke = 0.7,
    alpha = 0.50
  ) +

  scale_fill_manual(
    values = domain_fills,
    breaks = names(domain_colors),
    labels = domain_labels,
    name = "Protein domain"
  ) +

  scale_color_manual(values = domain_colors, guide = "none") +

  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = FALSE,
    fullrange = TRUE,
    color = "black",
    linetype = "dashed",
    linewidth = 0.75
  ) +

  annotate(
    "text",
    x = spearman_x,
    y = spearman_y,
    label = rho_label,
    parse = TRUE,
    hjust = 0,
    vjust = 1,
    size = 12 / .pt,
    family = "Arial"
  ) +

  scale_x_continuous(
    limits = c(xmin, xmax),
    breaks = seq(0, 1, by = 0.25),
    labels = function(x) sprintf("%.2f", x)
  ) +

  scale_y_continuous(breaks = -3:3) +

  coord_fixed(
    ratio = (xmax - xmin) / (ymax - ymin),
    xlim = c(xmin, xmax),
    ylim = c(ymin, ymax),
    expand = FALSE,
    clip = "off"
  ) +

  labs(
    title = "SGCA",
    subtitle = paste(nrow(df), "variants"),
    x = "MAVERICK — Recessive",
    y = "SMuRF score"
  ) +

  theme_classic(base_size = 12, base_family = "Arial") +

  theme(
    plot.title = element_text(size = 12, face = "bold"),
    plot.subtitle = element_text(size = 12),

    axis.title = element_text(color = "black"),
    axis.text = element_text(size = 12, color = "black"),
    axis.line = element_blank(),
    axis.ticks = element_line(color = "black", linewidth = 0.75),
    axis.ticks.length = grid::unit(0.18, "cm"),

    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.75),
    plot.margin = margin(30, 50, 30, 50, unit = "pt"),

    legend.position = c(0.02, 0.02),
    legend.justification = c(0, 0),
    legend.background = element_rect(fill = "white", color = "black", linewidth = 0.75),

    legend.key.width = grid::unit(0.35, "cm"),
    legend.key.height = grid::unit(0.38, "cm"),
    legend.key.spacing.y = grid::unit(1, "mm"),

    legend.title = element_text(size = 12, margin = margin(b = 2)),
    legend.text = element_text(size = 12, margin = margin(l = 0, r = 0)),
    legend.margin = margin(8, 8, 8, 8)
  ) +

  guides(
    fill = guide_legend(
      ncol = 2,
      byrow = TRUE,
      override.aes = list(
        size = 2.2,
        stroke = 0.8,
        alpha = 1,
        colour = unname(domain_colors),
        fill = unname(domain_fills)
      )
    )
  )

print(plot)

ggsave(
  filename = args$output,
  plot = plot,
  width = 7.5,
  height = 7.5,
  units = "in",
  dpi = 600,
  bg = "white"
)
