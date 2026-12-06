# ============================================================
# SGCA: COMBINED HEATMAP OF MISSENSE PREDICTORS
# ============================================================
#
# Reads the annotated SGCA variant table directly.
#
# Predictors:
# 1. SMuRF
# 2. MAVERICK (recessive)
# 3. AlphaMissense
# 4. VESM-3B
#
# All displayed in ONE aligned figure.
#
# Green = less damaging / more tolerated
# Red   = more damaging
# Gray  = missing score
#
# SMuRF: HIGH-confidence missense variants only.
# Others: all missense variants.
#
# Every score is averaged by codon.
# Native scores are preserved.
#
# ============================================================


# ============================================================
# 1. INPUTS AND LIBRARIES
# ============================================================

library(argparse)
library(ggplot2)
library(dplyr)
library(patchwork)
library(scales)
library(grid)

parse_args <- function() {
  parser <- ArgumentParser(description = "Generate the four-track SGCA predictor heatmap.")
  parser$add_argument("-i", "--input", required = TRUE, help = "Input annotated SGCA variant table")
  parser$add_argument("-o", "--output", required = TRUE, help = "Output file prefix")
  return(parser$parse_args())
}

args <- parse_args()
df_missense <- read.delim(
  args$input,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA", "NaN", ".")
)


# ============================================================
# 2. SETTINGS
# ============================================================

protein_min_coord <- 2
protein_max_coord <- 387

protein_breaks <- c(
  2, 50, 100, 150, 200,
  250, 300, 350, 387
)

# Output
output_png <- paste0(args$output, ".png")
output_pdf <- paste0(args$output, ".pdf")
output_csv <- paste0(args$output, "_codon_means.csv")

output_width <- 14
output_height <- 6.5
output_dpi <- 600


# ============================================================
# 3. COLORS
# ============================================================

damaging_color  <- "#B30000"
neutral_color   <- "#9DFA96"
tolerated_color <- "#006400"
missing_color   <- "#9E9E9E"


# ============================================================
# 4. VERIFY INPUT DATA
# ============================================================

if (!exists("df_missense")) {
  stop("df_missense does not exist. Load your dataframe first.")
}

required_columns <- c(
  "codon",
  "classification",
  "confidence",
  "fitness_normalized"
)

missing_columns <- setdiff(
  required_columns,
  names(df_missense)
)

if (length(missing_columns) > 0) {
  stop(
    "Missing columns: ",
    paste(missing_columns, collapse = ", ")
  )
}


# ============================================================
# 5. PREPARE MISSENSE DATA
# ============================================================

df_all_missense <- df_missense %>%
  mutate(
    codon = as.integer(as.character(codon))
  ) %>%
  filter(
    !is.na(codon),
    codon >= protein_min_coord,
    codon <= protein_max_coord,
    !is.na(classification),
    tolower(trimws(as.character(classification))) == "missense"
  )

df_high_missense <- df_all_missense %>%
  filter(
    !is.na(confidence),
    toupper(trimws(as.character(confidence))) == "HIGH"
  )

if (nrow(df_all_missense) == 0) {
  stop("No missense variants found.")
}

message(
  "Total missense variants: ",
  nrow(df_all_missense)
)

message(
  "HIGH-confidence missense variants: ",
  nrow(df_high_missense)
)


# ============================================================
# 6. PREDICTOR DEFINITIONS
# ============================================================
#
# Each predictor has:
#
# column: column name in df_missense
# limits: plotting score range
# midpoint: central score for color gradient
# damaging_high:
#   TRUE  = higher score is more damaging
#   FALSE = lower score is more damaging
#
# For VESM3B:
#   limits = NULL
#   because LLR scores have no fixed global range.
#
# ============================================================

predictors <- list(

  list(
    name = "SMuRF (HIGH confidence)",
    id = "SMuRF",
    column = "fitness_normalized",
    limits = c(-2, 2),
    midpoint = 0,
    breaks = c(-2, -1, 0, 1, 2),
    damaging_high = FALSE
  ),

  list(
    name = "MAVERICK (recessive)",
    id = "MAVERICK",
    column = "Maverick_RecScore",
    limits = c(0, 1),
    midpoint = 0.5,
    breaks = c(0, 0.5, 1),
    damaging_high = TRUE
  ),

  list(
    name = "AlphaMissense",
    id = "AlphaMissense",
    column = "alphamissense",
    limits = c(0, 1),
    midpoint = 0.5,
    breaks = c(0, 0.5, 1),
    damaging_high = TRUE
  ),

  list(
    name = "VESM-3B (LLR)",
    id = "VESM3B",
    column = "vesm3b",
    limits = NULL,
    midpoint = 0,
    breaks = NULL,
    damaging_high = FALSE
  )

)


# ============================================================
# 7. HELPER FUNCTIONS
# ============================================================

mean_or_na <- function(x) {

  if (all(is.na(x))) {
    return(NA_real_)
  }

  mean(x, na.rm = TRUE)
}


# Full codon coordinate template
full_coords <- data.frame(
  codon = protein_min_coord:protein_max_coord
)


# ============================================================
# 8. AGGREGATE EACH PREDICTOR BY CODON
# ============================================================

get_predictor_data <- function(spec) {

  column <- spec$column

  # If the column is missing, return a gray track.
  if (!(column %in% names(df_all_missense))) {

    warning(
      "Column missing for ",
      spec$name,
      ": ",
      column
    )

    result <- full_coords %>%
      mutate(
        mean_score = NA_real_,
        n_variants = 0L
      )

    return(result)
  }

  # SMuRF: HIGH-confidence variants only
  # All other predictors: all missense variants
  if (spec$id == "SMuRF") {

    subset_data <- df_high_missense

  } else {

    subset_data <- df_all_missense

  }

  subset_data$predictor_score <- suppressWarnings(
    as.numeric(as.character(subset_data[[column]]))
  )

  subset_data$predictor_score[
    !is.finite(subset_data$predictor_score)
  ] <- NA_real_

  codon_data <- subset_data %>%
    group_by(codon) %>%
    summarise(
      mean_score = mean_or_na(predictor_score),
      n_variants = sum(!is.na(predictor_score)),
      .groups = "drop"
    )

  result <- full_coords %>%
    left_join(
      codon_data,
      by = "codon"
    ) %>%
    mutate(
      n_variants = coalesce(n_variants, 0L)
    )

  return(result)
}


# Calculate all codon means
predictor_results <- lapply(
  predictors,
  get_predictor_data
)


# ============================================================
# 9. CALCULATE DISPLAY RANGES FOR LLR SCORES
# ============================================================
#
# VESM3B and ESM1b do not have fixed 0-1 ranges.
#
# Use the 98th percentile of absolute codon-mean scores
# to create a symmetric display range around zero.
#
# This is a visualization range, NOT score normalization.
#
# Native numeric values remain unchanged.
# Extreme values use the endpoint color.
#
# ============================================================

get_display_limits <- function(spec, values) {

  if (!is.null(spec$limits)) {
    return(spec$limits)
  }

  values <- values[is.finite(values)]

  if (length(values) == 0) {
    return(c(-5, 5))
  }

  bound <- as.numeric(
    quantile(
      abs(values),
      probs = 0.98,
      na.rm = TRUE
    )
  )

  if (!is.finite(bound) || bound < 0.01) {
    bound <- 1
  }

  c(-bound, bound)
}


# ============================================================
# 10. CREATE INDIVIDUAL HEATMAP PANELS
# ============================================================

make_predictor_plot <- function(
    spec,
    df,
    show_x_axis = FALSE
) {

  score_values <- df$mean_score[
    is.finite(df$mean_score)
  ]

  display_limits <- get_display_limits(
    spec,
    score_values
  )

  # Choose native-scale legend breaks
  if (is.null(spec$breaks)) {

    score_breaks <- c(
      display_limits[1],
      0,
      display_limits[2]
    )

  } else {

    score_breaks <- spec$breaks

  }

  # Choose gradient direction
  if (spec$damaging_high) {

    low_color  <- tolerated_color
    high_color <- damaging_color

  } else {

    low_color  <- damaging_color
    high_color <- tolerated_color

  }

  # Number of values beyond display bounds
  n_outside <- sum(
    score_values < display_limits[1] |
      score_values > display_limits[2]
  )

  if (n_outside > 0) {

    warning(
      spec$name,
      ": ",
      n_outside,
      " codon means outside display limits. ",
      "Only the colors are saturated; ",
      "native values are preserved."
    )

  }

  plot_title <- spec$name

  if (length(score_values) == 0) {
    plot_title <- paste0(
      plot_title,
      " (no available scores)"
    )
  }

  p <- ggplot(
    df,
    aes(
      x = codon,
      y = 1,
      fill = mean_score
    )
  ) +

    geom_tile(
      width = 1,
      height = 0.95,
      show.legend = TRUE
    ) +

    scale_fill_gradient2(
      low = low_color,
      mid = neutral_color,
      high = high_color,
      midpoint = spec$midpoint,
      limits = display_limits,
      breaks = score_breaks,
      labels = function(x) {
        format(
          round(x, 2),
          trim = TRUE,
          scientific = FALSE
        )
      },
      oob = scales::squish,
      na.value = missing_color,
      name = NULL,
      guide = guide_colorbar(
        direction = "horizontal",
        barwidth = unit(3.0, "cm"),
        barheight = unit(0.32, "cm"),
        title.position = "top"
      )
    ) +

    scale_x_continuous(
      limits = c(
        protein_min_coord - 0.5,
        protein_max_coord + 0.5
      ),
      breaks = protein_breaks,
      expand = c(0, 0)
    ) +

    scale_y_continuous(
      limits = c(0.5, 1.5),
      expand = c(0, 0)
    ) +

    labs(
      title = plot_title,
      x = if (show_x_axis) "SGCA codon" else NULL,
      y = NULL
    ) +

    theme_minimal(base_size = 10) +

    theme(

      panel.grid = element_blank(),

      panel.border = element_rect(
        fill = NA,
        color = "black",
        linewidth = 0.4
      ),

      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.title.y = element_blank(),

      axis.text.x = if (show_x_axis) {
        element_text(
          size = 9,
          color = "black"
        )
      } else {
        element_blank()
      },

      axis.ticks.x = if (show_x_axis) {
        element_line(
          color = "black"
        )
      } else {
        element_blank()
      },

      axis.title.x = element_text(
        size = 10
      ),

      plot.title = element_text(
        size = 10,
        face = "bold",
        hjust = 0
      ),

      legend.position = "right",

      legend.text = element_text(
        size = 7
      ),

      legend.title = element_blank(),

      aspect.ratio = 1 / 25,

      plot.margin = margin(
        t = 3,
        r = 5,
        b = 3,
        l = 5
      )

    )

  return(p)
}


# ============================================================
# 11. GENERATE ALL PLOTS
# ============================================================

n_predictors <- length(predictors)

plot_list <- vector(
  "list",
  n_predictors
)

for (i in seq_along(predictors)) {

  plot_list[[i]] <- make_predictor_plot(
    spec = predictors[[i]],
    df = predictor_results[[i]],
    show_x_axis = (i == n_predictors)
  )

}


# ============================================================
# 12. COMBINE ALL HEATMAPS INTO ONE FIGURE
# ============================================================

combined_plot <- wrap_plots(
  plot_list,
  ncol = 1,
  heights = rep(1, n_predictors)
) +

  plot_annotation(

    title = "SGCA missense variant effect predictions",

    subtitle = paste0(
      "Codons ",
      protein_min_coord,
      "-",
      protein_max_coord,
      " | Mean prediction score per codon"
    ),

    caption = paste(
      "SMuRF: HIGH-confidence missense variants only.",
      "Other predictors: all missense variants.",
      "Each row uses its own native score scale.",
      "Gray = missing prediction scores.",
      "LLR display limits are data-derived."
    )

  ) &

  theme(
    plot.background = element_rect(
      fill = "white",
      color = NA
    )
  )


# ============================================================
# 13. SAVE COMBINED FIGURE
# ============================================================

ggsave(
  filename = output_png,
  plot = combined_plot,
  width = output_width,
  height = output_height,
  units = "in",
  dpi = output_dpi,
  bg = "white",
  limitsize = FALSE
)

ggsave(
  filename = output_pdf,
  plot = combined_plot,
  width = output_width,
  height = output_height,
  units = "in",
  bg = "white",
  limitsize = FALSE
)


# ============================================================
# 14. EXPORT CODON-LEVEL MEAN SCORES
# ============================================================

df_codon_means <- full_coords

for (i in seq_along(predictors)) {

  predictor_id <- predictors[[i]]$id

  df_codon_means[[
    paste0(predictor_id, "_mean")
  ]] <- predictor_results[[i]]$mean_score

  df_codon_means[[
    paste0(predictor_id, "_n_variants")
  ]] <- predictor_results[[i]]$n_variants

}

write.csv(
  df_codon_means,
  file = output_csv,
  row.names = FALSE
)


# ============================================================
# 15. PRINT SCORE COVERAGE
# ============================================================

cat("\n====================================\n")
cat("PREDICTOR COVERAGE\n")
cat("====================================\n")

for (i in seq_along(predictors)) {

  spec <- predictors[[i]]
  df <- predictor_results[[i]]

  n_codons <- sum(
    !is.na(df$mean_score)
  )

  cat(
    sprintf(
      "%-22s : %d / %d codons\n",
      spec$name,
      n_codons,
      nrow(df)
    )
  )

}

cat("\nSaved:\n")
cat(output_png, "\n")
cat(output_pdf, "\n")
cat(output_csv, "\n")

# Display final plot in RStudio
print(combined_plot)
