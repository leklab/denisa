# ============================================================
# SGCA SMuRF score vs gnomAD v4 allele frequency
#
# Same plot/colors as original.
#
# Changes ONLY:
#   - remove gray box
#   - keep horizontal SMuRF = 0 dashed line
#   - add vertical line at highest known P/LP AF
#   - label that variant (expected: p.R77C)
# ============================================================


library(ggplot2)
library(scales)
library(RColorBrewer)
library(dplyr)
library(grid)

library(argparse)

parse_args <- function() {
  parser <- ArgumentParser(description = "Generate the SGCA gnomAD population-frequency figure.")
  parser$add_argument("-i", "--input", required = TRUE,
                      help = "Input annotated SGCA variant table")
  parser$add_argument("-o", "--output", required = TRUE,
                      help = "Output PDF path")
  return(parser$parse_args())
}

args <- parse_args()
input <- args$input
output <- args$output




# ============================================================
# READ DATA
# ============================================================

df <- read.delim(
  input,
  check.names = FALSE,
  stringsAsFactors = FALSE
)


# ============================================================
# BLOCKS
# ============================================================

breaks <- c(-Inf, 205, 444, 683, 922, Inf)

labels <- c(
  "blk1",
  "blk2",
  "blk3",
  "blk4",
  "blk5"
)

df$block <- cut(
  df$site,
  breaks = breaks,
  labels = labels
)


# ============================================================
# CLEAN AF
# ============================================================

df$gnomad4 <- suppressWarnings(
  as.numeric(df$gnomad4)
)

df$fitness_normalized <- suppressWarnings(
  as.numeric(df$fitness_normalized)
)

df$codon <- suppressWarnings(
  as.integer(df$codon)
)

df$gnomad4[is.na(df$gnomad4)] <- 0

df$gnomad_v4_exome_af <- df$gnomad4


# ============================================================
# KEEP OBSERVED VARIANTS
# ============================================================

df <- df[
  df$gnomad_v4_exome_af != 0,
]


# ============================================================
# KEEP ONLY HIGH CONFIDENCE
# ============================================================

df <- df[
  df$confidence == "HIGH",
]


# ============================================================
# OPTIONAL:
# version WITHOUT codon >=317
#
# Uncomment if needed
# ============================================================

# df <- df[df$codon < 317, ]


# ============================================================
# FIND HIGHEST-AF KNOWN P/LP VARIANT
# ============================================================

CLINVAR_COL <- "Clinvar_clinical_significance"

if (!CLINVAR_COL %in% names(df)) {
  stop(
    "Could not find column: ",
    CLINVAR_COL
  )
}


clinvar_text <- toupper(
  trimws(
    df[[CLINVAR_COL]]
  )
)


# Pathogenic / Likely pathogenic
#
# "PATHOGENIC" also matches "LIKELY PATHOGENIC".
# Exclude conflicting and benign-containing classifications.

is_plp <- (
  grepl(
    "PATHOGENIC",
    clinvar_text
  ) &
    !grepl(
      "CONFLICT",
      clinvar_text
    ) &
    !grepl(
      "BENIGN",
      clinvar_text
    ) &
    !grepl(
      "UNCERTAIN",
      clinvar_text
    )
)


plp_df <- df[
  is_plp &
    is.finite(df$gnomad_v4_exome_af) &
    df$gnomad_v4_exome_af > 0,
]


if (nrow(plp_df) == 0) {
  stop(
    "No gnomAD-observed P/LP variants found."
  )
}


max_pathogenic_AF <- max(
  plp_df$gnomad_v4_exome_af,
  na.rm = TRUE
)


max_pathogenic_variant <- plp_df[
  plp_df$gnomad_v4_exome_af ==
    max_pathogenic_AF,
]


# ============================================================
# LABEL MAX P/LP VARIANT
# ============================================================

if (
  all(
    c(
      "WT_AA",
      "Variant_AA"
    ) %in% names(max_pathogenic_variant)
  )
) {

  max_pathogenic_variant$variant_label <- paste0(
    "p.",
    max_pathogenic_variant$WT_AA,
    max_pathogenic_variant$codon,
    max_pathogenic_variant$Variant_AA
  )

} else {

  max_pathogenic_variant$variant_label <- paste0(
    "codon ",
    max_pathogenic_variant$codon
  )
}


max_variant_label <- max_pathogenic_variant$variant_label[1]


# ============================================================
# PRINT WHICH VARIANT DEFINES THE LINE
# ============================================================

cat("\n")
cat("============================================\n")
cat("MAX KNOWN P/LP VARIANT\n")
cat("============================================\n")

cat(
  "Variant:",
  max_variant_label,
  "\n"
)

cat(
  "gnomAD v4 AF:",
  format(
    max_pathogenic_AF,
    scientific = FALSE,
    digits = 6
  ),
  "\n\n"
)


print(
  max_pathogenic_variant[
    ,
    intersect(
      c(
        "codon",
        "WT_AA",
        "Variant_AA",
        CLINVAR_COL,
        "gnomad_v4_exome_af",
        "fitness_normalized"
      ),
      names(max_pathogenic_variant)
    ),
    drop = FALSE
  ],
  row.names = FALSE
)


# ============================================================
# AXIS LIMITS
# ============================================================

min_allele_freq <- min(
  df$gnomad_v4_exome_af,
  na.rm = TRUE
)

max_allele_freq <- max(
  df$gnomad_v4_exome_af,
  na.rm = TRUE
)


# ============================================================
# COLORS
#
# EXACTLY THE SAME AS YOUR ORIGINAL CODE.
# DO NOT NAME THESE COLORS.
# ============================================================

color_palette <- c(
  "lightblue",
  "red",
  "darkred",
  "darkgreen"
)


# ============================================================
# ARRANGE
#
# EXACTLY SAME AS ORIGINAL
# ============================================================

df <- df %>%
  arrange(
    factor(
      classification,
      levels = c(
        "Missense",
        "Synonymous",
        "Nonsense",
        "Start-loss"
      )
    )
  )


# ============================================================
# MAIN PLOT
# ============================================================

scatterplot <- ggplot(
  df,
  aes(
    x = gnomad_v4_exome_af,
    y = fitness_normalized,
    color = classification
  )
) +

  # Same jitter as original
  geom_jitter(
    size = 3,
    width = 0.05,
    height = 0.05
  ) +

  # SMuRF = 0 line
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "black",
    size = 1
  ) +

  # NEW:
  # max known P/LP AF line
  geom_vline(
    xintercept = max_pathogenic_AF,
    linetype = "longdash",
    color = "black",
    size = 1.2
  ) +

  scale_x_continuous(
    trans = "log10",

    # multiplicative padding only;
    # avoids negative values on log scale
    limits = c(
      min_allele_freq / 1.5,
      max_allele_freq * 1.5
    ),

    breaks = c(
      1e-06,
      1e-05,
      1e-04,
      0.001,
      0.01,
      0.1
    ),

    labels = c(
      "1e-06",
      "1e-05",
      "1e-04",
      "0.001",
      "0.01",
      "0.1"
    )
  ) +

  # EXACT original color behavior
  scale_color_manual(
    values = color_palette
  ) +

  labs(
    x = "gnomAD v4 exome Allele Frequency",
    y = "SMuRF Score",
    color = "Classification"
  ) +

  theme_minimal() +
  theme_bw()


# ============================================================
# TITLE
# ============================================================

variant_count_number <- nrow(df)

scatterplot <- scatterplot +
  labs(
    title = "SGCA",
    subtitle = paste(
      variant_count_number,
      "variants"
    )
  )


# ============================================================
# LABEL p.R77C / MAX KNOWN P/LP AF
# ============================================================

y_top <- max(
  df$fitness_normalized,
  na.rm = TRUE
)


scatterplot <- scatterplot +

  annotate(
    "text",

    x = max_pathogenic_AF,

    y = y_top,

    label = paste0(
      max_variant_label,
      "\nmax known P/LP AF = ",
      format(
        max_pathogenic_AF,
        scientific = FALSE,
        digits = 6
      )
    ),

    hjust = 0,
    vjust = 1,

    size = 5,
    color = "black"
  )


# ============================================================
# STYLE
#
# SAME AS ORIGINAL
# ============================================================

scatterplot <- scatterplot +
  theme(
    panel.border = element_rect(
      color = "black",
      size = 1.5
    )
  )


scatterplot <- scatterplot +
  theme(
    axis.text.y = element_text(
      size = 20,
      colour = "black"
    ),

    axis.title.y = element_text(
      size = 22,
      colour = "black",
      vjust = 1.5
    )
  )


scatterplot <- scatterplot +
  theme(
    axis.text.x = element_text(
      size = 20,
      colour = "black"
    ),

    axis.title.x = element_text(
      size = 22,
      colour = "black",
      vjust = 1.5
    )
  )


scatterplot <- scatterplot +
  theme(
    panel.grid.major = element_line(
      colour = "white",
      size = 0.5
    )
  )


scatterplot <- scatterplot +
  theme(
    panel.grid.minor = element_line(
      colour = "white",
      size = 0.5
    )
  )


scatterplot <- scatterplot +
  theme(
    axis.ticks.x = element_line(
      color = "black",
      size = 0.7
    ),

    axis.ticks.y = element_line(
      color = "black",
      size = 0.7
    ),

    axis.ticks.length.x = unit(
      0.18,
      "cm"
    ),

    axis.ticks.length.y = unit(
      0.18,
      "cm"
    ),

    plot.title = element_text(
      size = 20,
      hjust = 0
    ),

    plot.subtitle = element_text(
      size = 18,
      hjust = 0
    )
  )


scatterplot <- scatterplot +
  theme(
    legend.text = element_text(
      colour = "black",
      size = 16
    )
  )


scatterplot <- scatterplot +
  theme(
    legend.position = c(
      0.84,
      0.15
    ),

    legend.title = element_text(
      colour = "black",
      size = 18
    )
  )


scatterplot <- scatterplot +
  guides(
    fill = guide_legend(
      title = "Variant type"
    )
  )


scatterplot <- scatterplot +
  theme(
    legend.background = element_rect(
      linetype = "solid",
      colour = "black",
      fill = "NA"
    )
  )


# ============================================================
# DISPLAY
# ============================================================

scatterplot


# ============================================================
# SAVE
# ============================================================

ggsave(
  filename = output,

  plot = scatterplot,

  width = 8,
  height = 8
)
