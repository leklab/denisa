library(ggplot2)
library(scales)
library(dplyr)
library(grid)
library(colorspace)
library(tibble)

df <- read.delim("../sgca_smurf_scores_mapped_anno_v3_syn3iqr_conf.tsv")

breaks <- c(-Inf, 205, 444, 683, 922, Inf)
labels <- c("blk1", "blk2", "blk3", "blk4", "blk5")
df$block <- cut(df$site, breaks = breaks, labels = labels)

df <- df[df$classification == "Nonsense", ]
df <- df[df$confidence == "HIGH", ]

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
  mutate(
    x = (xmin + xmax) / 2,
    y = 0.20,
    label = domain
  )

df_plot <- df %>%
  mutate(fit_norm = as.numeric(fitness_normalized))

dom_ymin <- -0.08
dom_ymax <-  0.08
y_limits <- c(-0.18, 0.28)

p <- ggplot() +
  
  geom_vline(
    xintercept = seq(50, prot_len, by = 50),
    colour = "grey95",
    linewidth = 0.35
  ) +
  
  # transparent filled domain bars
  geom_rect(
    data = domains,
    aes(xmin = xmin, xmax = xmax, ymin = dom_ymin, ymax = dom_ymax, fill = domain),
    colour = NA,
    alpha = 0.35
  ) +
  
  scale_fill_manual(
    values = setNames(domains$fill, domains$domain),
    guide = "none"
  ) +
  
  # domain borders
  geom_rect(
    data = domains,
    aes(xmin = xmin, xmax = xmax, ymin = dom_ymin, ymax = dom_ymax),
    fill = NA,
    colour = domains$border_col,
    linewidth = 1.0
  ) +
  
  geom_vline(
    xintercept = c(23, 131, 251, 285, 315, 316),
    linetype = "dashed",
    colour = "grey55",
    linewidth = 0.5
  ) +
  
  geom_text(
    data = lab_df,
    aes(x = x, y = y, label = label),
    colour = "black",
    vjust = 0,
    size = 3.2,
    family = "Arial",
    fontface = "bold"
  ) +
  
  # crosses (unchanged)
  geom_point(
    data = df_plot,
    aes(x = codon, y = 0, colour = fit_norm),
    shape = 4,
    size = 5.0,
    stroke = 1.5
  ) +
  
  scale_colour_gradient2(
    low      = "#B30000",
    mid      = "#9dfa96",
    high     = "#006400",
    midpoint = 0,
    limits   = c(-3, 3),
    oob      = squish,
    breaks   = c(-3, 0, 3),
    labels   = c("-3.0", "0.0", "3.0"),
    name     = "Fitness (normalized)"
  ) +
  
  guides(
    colour = guide_colourbar(
      title.position = "top",
      title.hjust = 0.5,
      barwidth = unit(3, "mm"),
      barheight = unit(65, "mm"),
      ticks = TRUE
    )
  ) +
  
  scale_x_continuous(
    name = "Amino Acid Position",
    limits = c(0, prot_len),
    breaks = seq(0, prot_len, by = 50),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  
  scale_y_continuous(
    NULL,
    breaks = NULL,
    limits = y_limits,
    expand = c(0, 0)
  ) +
  
  theme_classic(base_size = 18, base_family = "Arial") +
  theme(
    axis.title.x = element_text(face = "bold"),
    axis.text.x  = element_text(face = "bold"),
    axis.title.y = element_blank(),
    axis.text.y  = element_blank(),
    axis.line.y  = element_blank(),
    legend.position = "right",
    legend.title = element_text(angle = 0, face = "bold"),
    legend.text  = element_text(face = "bold"),
    plot.margin  = margin(6, 80, 6, 8)
  ) +
  
  coord_cartesian(clip = "off")

ggsave(
  "domain.pdf",
  plot = p,
  width = 35,
  height = 6,
  units = "in",
  device = cairo_pdf,
  limitsize = FALSE
)