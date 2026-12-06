library(ggplot2)
library(scales)
library(grid)
library(argparse)

parse_args <- function() {
  parser <- ArgumentParser(description = "Generate the SGCB DMS color-scale legend.")
  parser$add_argument("-o", "--output", required = TRUE, help = "Output file prefix")
  return(parser$parse_args())
}

args <- parse_args()

# Recommended SGCB color scale anchors
breaks_vals <- c(-1.8, -1.0, -0.5, 0.0, 0.35, 0.7)
breaks_cols <- c(
  "#8b0000",  # darkest red
  "#b22222",  # firebrick
  "#f4a3a3",  # light red
  "white",    # neutral
  "#90ee90",  # light green
  "#006400"   # dark green
)

legend_df <- data.frame(
  x = seq(min(breaks_vals), max(breaks_vals), length.out = 1000),
  y = 1
)

p <- ggplot(legend_df, aes(x = x, y = y, fill = x)) +
  geom_raster() +
  scale_fill_gradientn(
    colours = breaks_cols,
    values = rescale(breaks_vals),
    limits = c(min(breaks_vals), max(breaks_vals)),
    breaks = breaks_vals,
    labels = breaks_vals,
    name = "Mean SGCB DMS score"
  ) +
  guides(fill = guide_colorbar(
    title.position = "top",
    title.hjust = 0.5,
    barwidth = unit(14, "cm"),
    barheight = unit(0.7, "cm")
  )) +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10)
  )

ggsave(
  paste0(args$output, ".png"),
  plot = p,
  width = 7,
  height = 1.8,
  dpi = 300,
  bg = "white"
)

ggsave(
  paste0(args$output, ".pdf"),
  plot = p,
  width = 7,
  height = 1.8,
  bg = "white"
)

print(p)
