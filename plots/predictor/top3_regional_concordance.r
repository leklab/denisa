# SGCA: Are MAVERICK predictions more concordant with SMuRF at the cytoplasmic tail?
# Usage: Rscript top3_regional_concordance.r --input <annotated_SGCA.tsv> --output <summary.tsv>
# Output: one table covering the full gene, residues 1-315, and the cytoplasmic domain.

library(argparse)

parse_args <- function() {
  parser <- ArgumentParser(description = "Compare regional concordance of MAVERICK, AlphaMissense, and VESM3B with SGCA SMuRF scores.")
  parser$add_argument("-i", "--input", required = TRUE, help = "Input annotated SGCA variant table")
  parser$add_argument("-o", "--output", required = TRUE, help = "Output regional summary TSV")
  return(parser$parse_args())
}

args <- parse_args()
input <- args$input
output <- args$output

d <- read.delim(input, check.names = FALSE, stringsAsFactors = FALSE,
                na.strings = c("", "NA", "NaN", "."))
need <- c("codon", "classification", "confidence", "fitness_normalized",
          "Maverick_RecScore", "alphamissense", "vesm3b")
missing <- setdiff(need, names(d))
if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))

for (x in c("codon", "fitness_normalized", "Maverick_RecScore", "alphamissense", "vesm3b")) {
  d[[x]] <- suppressWarnings(as.numeric(d[[x]]))
}
d <- d[trimws(d$classification) == "Missense" &
       toupper(trimws(d$confidence)) == "HIGH" &
       complete.cases(d[, need]) & d$codon >= 1 & d$codon <= 387, ]
if (nrow(d) < 50) stop("Too few complete HIGH-confidence missense variants.")

d$region <- ifelse(d$codon >= 316, "Cytoplasmic_316_387", "Residues_1_315")
rank01 <- function(x) (rank(x, ties.method = "average") - 1) / (length(x) - 1)

# All rankings are GLOBAL across the same complete-case variant set.
# Higher damage percentile = more damaging, including for SMuRF.
d$sm_dmg <- rank01(-d$fitness_normalized)
d$MAV_dmg <- rank01(d$Maverick_RecScore)
d$AM_dmg <- rank01(d$alphamissense)
d$VESM_dmg <- rank01(-d$vesm3b)   # raw VESM3B: lower = more damaging

d$preserved <- d$fitness_normalized > -0.9
methods <- c("MAVERICK", "AlphaMissense", "VESM3B")
raw_cols <- c("Maverick_RecScore", "alphamissense", "vesm3b")
rank_cols <- c("MAV_dmg", "AM_dmg", "VESM_dmg")

rows <- list()
for (region in c("Full_gene", "Residues_1_315", "Cytoplasmic_316_387")) {
  z <- if (region == "Full_gene") d else d[d$region == region, ]
  for (j in seq_along(methods)) {
    pred <- z[[rank_cols[j]]]
    # Variant-level rank error: lower = better concordance with SMuRF.
    error <- abs(pred - z$sm_dmg)
    # Compare predictor to the phenotype, NOT to a pathogenicity truth set.
    rho <- suppressWarnings(cor(pred, z$sm_dmg, method = "spearman"))
    preserved_n <- sum(z$preserved)
    # 'Top quartile among preserved' is a RELATIVE score benchmark.
    rank_discordant_n <- sum(z$preserved & pred >= .75)
    # Published native cutoffs, reported only descriptively:
    # MAVERICK recessive >0.5; AlphaMissense likely pathogenic >=0.564.
    # They are NOT equivalent calibrations of localization defects.
    native_n <- if (methods[j] == "MAVERICK") {
      sum(z$preserved & z$Maverick_RecScore > .5)
    } else if (methods[j] == "AlphaMissense") {
      sum(z$preserved & z$alphamissense >= .564)
    } else NA_integer_
    rows[[length(rows) + 1L]] <- data.frame(
      region = region, predictor = methods[j], n = nrow(z),
      Spearman_damage_vs_SMuRF = round(rho, 3),
      mean_absolute_damage_rank_error = round(mean(error), 3),
      SMuRF_preserved_n = preserved_n,
      top_quartile_predicted_damage_among_preserved_n = rank_discordant_n,
      top_quartile_predicted_damage_among_preserved_pct =
        round(100 * rank_discordant_n / preserved_n, 1),
      native_pathogenic_flag_among_preserved_n = native_n,
      native_pathogenic_flag_among_preserved_pct =
        if (is.na(native_n)) NA_real_ else round(100 * native_n / preserved_n, 1),
      stringsAsFactors = FALSE)
  }
}
result <- do.call(rbind, rows)
write.table(result, output, sep = "\t", quote = FALSE,
            row.names = FALSE, na = "NA")
print(result, row.names = FALSE)

# Codon-clustered bootstrap of paired variant-level rank error difference.
# Positive AM-minus-MAV value means MAVERICK is more concordant with SMuRF.
set.seed(123)
cat("\nMAVERICK vs AlphaMissense, paired rank-error comparison\n")
for (region in c("Full_gene", "Residues_1_315", "Cytoplasmic_316_387")) {
  z <- if (region == "Full_gene") d else d[d$region == region, ]
  errdiff <- abs(z$AM_dmg - z$sm_dmg) - abs(z$MAV_dmg - z$sm_dmg)
  by_codon <- split(seq_len(nrow(z)), z$codon)
  B <- 1000L
  boot <- replicate(B, {
    selected <- sample(seq_along(by_codon), length(by_codon), replace = TRUE)
    ids <- unlist(by_codon[selected], use.names = FALSE)
    mean(errdiff[ids])
  })
  ci <- quantile(boot, c(.025, .975))
  cat(sprintf("%s: AM - MAV mean rank error = %.3f; codon-bootstrap 95%% CI [%.3f, %.3f]\n",
              region, mean(errdiff), ci[1], ci[2]))
}
cat("\nSaved:", normalizePath(output, mustWork = FALSE), "\n")
