# SGCA population-frequency analysis: minimal reviewer-focused version
#
# Question:
# Among HIGH-confidence missense variants observed in gnomAD (AF > 0),
# are rarer variants more likely to have worse membrane-localization scores?
#
# Analyses per region:
#   1) Fisher exact test at AF < 4e-6 (categorical reviewer question)
#   2) Logistic regression of low-score status on -log10(AF)
#      OR > 1 = higher odds of low score per 10-fold lower AF
#      Adjusted for substitution class and SGCA domain where variable
#      SEs clustered by codon
#   3) Spearman correlation of continuous score with log10(AF)
#      Positive rho = rarer variants tend to have lower scores
#
# Output:
#   ONE TSV, with one row for residues 1-315, full gene, and cytoplasmic tail.

library(argparse)

parse_args <- function() {
  parser <- ArgumentParser(description = "Calculate SGCA population-frequency statistics for the reviewer response.")
  parser$add_argument("-i", "--input", required = TRUE,
                      help = "Input annotated SGCA variant table")
  parser$add_argument("-o", "--output", required = TRUE,
                      help = "Output summary TSV")
  return(parser$parse_args())
}

args <- parse_args()
input <- args$input
output <- args$output

# -----------------------------
# SETTINGS
# -----------------------------


AF_COL    <- "gnomad4"
SCORE_COL <- "fitness_normalized"

LOW_SCORE_CUTOFF <- -0.9
RARE_AF_CUTOFF   <- 4e-6


# -----------------------------
# READ + FILTER
# -----------------------------

d <- read.delim(
  input,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA", "NaN", ".")
)

required <- c(
  "codon", "WT_nt", "Variant_nt",
  "classification", "confidence",
  AF_COL, SCORE_COL
)

missing_cols <- setdiff(required, names(d))
if (length(missing_cols)) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

d$codon <- suppressWarnings(as.integer(d$codon))
d$AF    <- suppressWarnings(as.numeric(d[[AF_COL]]))
d$score <- suppressWarnings(as.numeric(d[[SCORE_COL]]))

# Keep only variants relevant to the reviewer's question.
d <- d[
  toupper(trimws(d$confidence)) == "HIGH" &
    trimws(d$classification) == "Missense" &
    is.finite(d$codon) &
    is.finite(d$AF) &
    d$AF > 0 &
    is.finite(d$score),
]

if (!nrow(d)) stop("No eligible HIGH-confidence observed missense variants.")

d$low_score <- d$score <= LOW_SCORE_CUTOFF
d$rare      <- d$AF < RARE_AF_CUTOFF
d$rarity10  <- -log10(d$AF)


# -----------------------------
# DOMAIN + SUBSTITUTION CLASS
# -----------------------------

d$domain <- cut(
  d$codon,
  breaks = c(0, 23, 131, 251, 285, 315, 387),
  labels = c("SP", "CDHL", "SEA", "TM_proximal", "TM", "Cytoplasmic")
)

# Six strand-collapsed substitution classes.
comp <- c(A = "T", T = "A", C = "G", G = "C")

ref <- toupper(trimws(d$WT_nt))
alt <- toupper(trimws(d$Variant_nt))

flip <- ref %in% c("A", "G")
ref[flip] <- comp[ref[flip]]
alt[flip] <- comp[alt[flip]]

d$mutation_class <- factor(paste0(ref, ">", alt))


# -----------------------------
# CLUSTER-ROBUST LOGISTIC MODEL
# -----------------------------

cluster_logistic <- function(x) {

  # Do not force a binary model in sparse regions.
  if (
    nrow(x) < 20 ||
    sum(x$low_score) < 5 ||
    sum(!x$low_score) < 5 ||
    length(unique(x$AF)) < 2
  ) {
    return(c(OR = NA, CI_low = NA, CI_high = NA, p = NA))
  }

  terms <- "rarity10"

  # Adjust only for covariates that vary in this region.
  if (length(unique(x$domain)) > 1) {
    x$domain <- droplevels(factor(x$domain))
    terms <- c(terms, "domain")
  }

  if (length(unique(x$mutation_class)) > 1) {
    x$mutation_class <- droplevels(factor(x$mutation_class))
    terms <- c(terms, "mutation_class")
  }

  form <- reformulate(terms, response = "low_score")

  fit <- suppressWarnings(
    glm(form, data = x, family = binomial(), x = TRUE, y = TRUE)
  )

  if (
    !fit$converged ||
    fit$rank < ncol(fit$x) ||
    any(!is.finite(coef(fit)))
  ) {
    return(c(OR = NA, CI_low = NA, CI_high = NA, p = NA))
  }

  X  <- fit$x
  y  <- fit$y
  mu <- fitted(fit)

  # Guard against near-complete separation.
  if (any(mu < 1e-8 | mu > 1 - 1e-8)) {
    return(c(OR = NA, CI_low = NA, CI_high = NA, p = NA))
  }

  W <- as.numeric(mu * (1 - mu))
  info <- crossprod(X, X * W)

  bread <- tryCatch(solve(info), error = function(e) NULL)
  if (is.null(bread)) {
    return(c(OR = NA, CI_low = NA, CI_high = NA, p = NA))
  }

  # Cluster scores by codon.
  score_i <- X * as.numeric(y - mu)
  score_g <- rowsum(score_i, group = x$codon, reorder = FALSE)

  G <- nrow(score_g)
  n <- nrow(X)
  k <- ncol(X)

  if (G < 3 || n <= k) {
    return(c(OR = NA, CI_low = NA, CI_high = NA, p = NA))
  }

  V <- (G / (G - 1)) *
    ((n - 1) / (n - k)) *
    (bread %*% crossprod(score_g) %*% bread)

  var_beta <- V["rarity10", "rarity10"]

  if (!is.finite(var_beta) || var_beta <= 0) {
    return(c(OR = NA, CI_low = NA, CI_high = NA, p = NA))
  }

  beta <- unname(coef(fit)["rarity10"])
  se   <- sqrt(var_beta)
  z    <- beta / se

  c(
    OR      = exp(beta),
    CI_low  = exp(beta - 1.96 * se),
    CI_high = exp(beta + 1.96 * se),
    p       = 2 * pnorm(-abs(z))
  )
}


# -----------------------------
# ANALYZE ONE REGION
# -----------------------------

analyze_region <- function(x, region_name) {

  # 1) Categorical test: directly addresses the shaded interval.
  tab <- matrix(
    c(
      sum(x$rare & x$low_score),
      sum(x$rare & !x$low_score),
      sum(!x$rare & x$low_score),
      sum(!x$rare & !x$low_score)
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      AF_group = c("AF_lt_4e-6", "AF_ge_4e-6"),
      score_group = c("low_score", "other_score")
    )
  )

  fisher <- if (all(rowSums(tab) > 0) && all(colSums(tab) > 0)) {
    fisher.test(tab)
  } else {
    NULL
  }

  # 2) Binary low-score outcome with AF treated continuously.
  logit <- cluster_logistic(x)

  # 3) Continuous score-AF association.
  spear <- if (
    nrow(x) >= 4 &&
    length(unique(x$AF)) > 1 &&
    length(unique(x$score)) > 1
  ) {
    suppressWarnings(
      cor.test(
        x$score,
        log10(x$AF),
        method = "spearman",
        exact = FALSE
      )
    )
  } else {
    NULL
  }

  rare_n      <- sum(x$rare)
  less_rare_n <- sum(!x$rare)
  rare_low    <- sum(x$rare & x$low_score)
  less_low    <- sum(!x$rare & x$low_score)

  data.frame(
    region = region_name,
    n_variants = nrow(x),

    rare_low = rare_low,
    rare_total = rare_n,
    rare_low_fraction = if (rare_n) rare_low / rare_n else NA,

    less_rare_low = less_low,
    less_rare_total = less_rare_n,
    less_rare_low_fraction = if (less_rare_n) less_low / less_rare_n else NA,

    fisher_OR = if (!is.null(fisher)) unname(fisher$estimate) else NA,
    fisher_CI_low = if (!is.null(fisher)) fisher$conf.int[1] else NA,
    fisher_CI_high = if (!is.null(fisher)) fisher$conf.int[2] else NA,
    fisher_p = if (!is.null(fisher)) fisher$p.value else NA,

    logistic_OR_per_10fold_lower_AF = logit["OR"],
    logistic_CI_low = logit["CI_low"],
    logistic_CI_high = logit["CI_high"],
    logistic_p = logit["p"],

    spearman_rho = if (!is.null(spear)) unname(spear$estimate) else NA,
    spearman_p = if (!is.null(spear)) spear$p.value else NA,

    stringsAsFactors = FALSE
  )
}


# -----------------------------
# RUN THREE REGION SUMMARIES
# -----------------------------

regions <- list(
  residues_1_315 = d[d$codon >= 1 & d$codon <= 315, ],
  full_gene_1_387 = d[d$codon >= 1 & d$codon <= 387, ],
  cytoplasmic_316_387 = d[d$codon >= 316 & d$codon <= 387, ]
)

result <- do.call(
  rbind,
  Map(analyze_region, regions, names(regions))
)

rownames(result) <- NULL


# -----------------------------
# SIMPLE INTERPRETATION
# -----------------------------

result$interpretation <- vapply(
  seq_len(nrow(result)),
  function(i) {

    if (result$region[i] == "cytoplasmic_316_387" &&
        is.na(result$logistic_p[i])) {
      return("Binary low-score model sparse; interpret continuous association cautiously.")
    }

    if (
      is.finite(result$fisher_p[i]) &&
      result$fisher_p[i] >= 0.05 &&
      is.finite(result$logistic_p[i]) &&
      result$logistic_p[i] >= 0.05
    ) {
      return("No convincing enrichment of low-score variants at lower AF.")
    }

    return("Inspect effect size and continuous-score association.")
  },
  character(1)
)


# -----------------------------
# WRITE ONE TSV
# -----------------------------

num_cols <- vapply(result, is.numeric, logical(1))
result[num_cols] <- lapply(result[num_cols], function(x) signif(x, 4))

write.table(
  result,
  file = output,
  sep = "\t",
  row.names = FALSE,
  quote = FALSE,
  na = "NA"
)

cat("\nWrote:", normalizePath(output, mustWork = FALSE), "\n\n")
print(result, row.names = FALSE)
