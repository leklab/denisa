# ============================================================
# SGCA expected recessive-genotype exposure analysis
#
# Reviewer question:
# For a recessive gene, are missense variants frequent enough
# that homozygous or compound-heterozygous genotypes involving
# them would be expected?
#
# This is NOT a direct test of selection.
# It gives an HWE/random-mating benchmark for where recessive
# genotypes become expected in a cohort the size of gnomAD.
#
# OUTPUT:
#   SGCA_recessive_exposure_summary.tsv
#
# One row each for:
#   residues 1-315
#   full gene
#   cytoplasmic 316-387
# ============================================================


library(argparse)

parse_args <- function() {
  parser <- ArgumentParser(description = "Calculate expected SGCA homozygous and compound-heterozygous genotype exposure.")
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


AF_COL      <- "gnomad4"
SCORE_COL   <- "fitness_normalized"
CLINVAR_COL <- "Clinvar_clinical_significance"

LOW_SCORE_CUTOFF <- -0.9

# Approximate number of individuals in gnomAD v4 exomes.
N_GNOMAD <- 730947


# -----------------------------
# READ DATA
# -----------------------------

all_d <- read.delim(
  input,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA", "NaN", ".")
)

required <- c(
  "codon",
  "classification",
  "confidence",
  AF_COL,
  SCORE_COL,
  CLINVAR_COL
)

missing_cols <- setdiff(required, names(all_d))

if (length(missing_cols)) {
  stop(
    "Missing required columns: ",
    paste(missing_cols, collapse = ", ")
  )
}


# -----------------------------
# CLEAN VARIABLES
# -----------------------------

all_d$codon <- suppressWarnings(
  as.integer(all_d$codon)
)

all_d$AF <- suppressWarnings(
  as.numeric(all_d[[AF_COL]])
)

all_d$score <- suppressWarnings(
  as.numeric(all_d[[SCORE_COL]])
)


# -----------------------------
# DEFINE INDEPENDENT PATHOGENIC
# ALLELE POOL FOR COMPOUND HETS
# -----------------------------

clin <- toupper(
  trimws(
    all_d[[CLINVAR_COL]]
  )
)

# Include Pathogenic / Likely pathogenic.
# Exclude conflicting classifications.
is_pathogenic <- (
  grepl("PATHOGENIC", clin) &
    !grepl("CONFLICT", clin)
)

# Only population-observed variants contribute to Q.
pathogenic_pool <- all_d[
  is_pathogenic &
    is.finite(all_d$AF) &
    all_d$AF > 0,
]

# If a variant identifier exists, remove accidental duplicate rows.
if ("variant_key_simple" %in% names(pathogenic_pool)) {

  pathogenic_pool <- pathogenic_pool[
    !duplicated(pathogenic_pool$variant_key_simple),
  ]

} else if ("variant_key" %in% names(pathogenic_pool)) {

  pathogenic_pool <- pathogenic_pool[
    !duplicated(pathogenic_pool$variant_key),
  ]
}

# Aggregate observed frequency of established P/LP SGCA alleles.
#
# IMPORTANT:
# This is a LOWER-BOUND estimate because this saturation-mutagenesis
# file contains coding SNVs and will not contain every pathogenic
# SGCA allele in the population (e.g. indels/CNVs/etc.).
Q_PATH <- sum(
  pathogenic_pool$AF,
  na.rm = TRUE
)


# -----------------------------
# THEORETICAL AF BOUNDARIES
# -----------------------------

# 1 expected homozygote:
#
# N*q^2 = 1
#
# q = 1/sqrt(N)

HOM_AF_BOUNDARY <- 1 / sqrt(N_GNOMAD)


# 1 expected biallelic genotype involving focal allele q:
#
# N * (q^2 + 2*q*Q) = 1
#
# q = sqrt(Q^2 + 1/N) - Q
#
# Here Q is the aggregate frequency of other pathogenic alleles.

BIALLELIC_AF_BOUNDARY <- (
  sqrt(
    Q_PATH^2 + 1 / N_GNOMAD
  ) -
    Q_PATH
)


# Approximate AC corresponding to the boundaries.

HOM_AC_BOUNDARY <- (
  2 * N_GNOMAD * HOM_AF_BOUNDARY
)

BIALLELIC_AC_BOUNDARY <- (
  2 * N_GNOMAD * BIALLELIC_AF_BOUNDARY
)


# -----------------------------
# FILTER TO REVIEWER DATASET
# -----------------------------

d <- all_d[
  toupper(trimws(all_d$confidence)) == "HIGH" &
    trimws(all_d$classification) == "Missense" &
    is.finite(all_d$codon) &
    is.finite(all_d$AF) &
    all_d$AF > 0 &
    is.finite(all_d$score),
]

if (!nrow(d)) {
  stop(
    "No eligible HIGH-confidence observed missense variants."
  )
}

d$low_score <- (
  d$score <= LOW_SCORE_CUTOFF
)


# -----------------------------
# EXPECTED HOMOZYGOTES
# -----------------------------

# Under HWE:
# expected homozygotes = N*q^2

d$expected_hom <- (
  N_GNOMAD * d$AF^2
)

d$hom_expected_ge1 <- (
  d$expected_hom >= 1
)


# -----------------------------
# EXPECTED COMPOUND HETS
# -----------------------------

# First determine whether each focal variant itself belongs
# to the pathogenic allele pool.

clin_d <- toupper(
  trimws(
    d[[CLINVAR_COL]]
  )
)

d$is_pathogenic_pool <- (
  grepl("PATHOGENIC", clin_d) &
    !grepl("CONFLICT", clin_d)
)

# Remove the focal allele itself from Q when appropriate.
#
# If the focal variant is already one of the P/LP alleles,
# Q_other = total pathogenic AF - focal AF.
#
# Otherwise:
# Q_other = total pathogenic AF.

d$Q_other <- ifelse(
  d$is_pathogenic_pool,
  pmax(
    Q_PATH - d$AF,
    0
  ),
  Q_PATH
)


# Approximate expected compound heterozygotes involving
# the focal allele:
#
# 2*N*q*Q_other

d$expected_comphet <- (
  2 *
    N_GNOMAD *
    d$AF *
    d$Q_other
)


# Total expected recessive genotypes involving this allele.

d$expected_biallelic <- (
  d$expected_hom +
    d$expected_comphet
)

d$biallelic_expected_ge1 <- (
  d$expected_biallelic >= 1
)


# -----------------------------
# ANALYZE ONE REGION
# -----------------------------

analyze_region <- function(x, region_name) {

  # -------------------------
  # Homozygote benchmark
  # -------------------------

  hom_below <- (
    x$expected_hom < 1
  )

  hom_above <- (
    x$expected_hom >= 1
  )

  n_hom_below <- sum(
    hom_below
  )

  n_hom_above <- sum(
    hom_above
  )

  low_hom_below <- sum(
    hom_below &
      x$low_score
  )

  low_hom_above <- sum(
    hom_above &
      x$low_score
  )


  # Fisher test only if both groups exist.

  hom_tab <- table(
    expected_hom_ge1 = x$hom_expected_ge1,
    low_score = x$low_score
  )

  hom_fisher_p <- NA

  if (
    nrow(hom_tab) == 2 &&
    ncol(hom_tab) == 2
  ) {

    hom_fisher_p <- fisher.test(
      hom_tab
    )$p.value
  }


  # -------------------------
  # Biallelic benchmark
  # -------------------------

  bi_below <- (
    x$expected_biallelic < 1
  )

  bi_above <- (
    x$expected_biallelic >= 1
  )

  n_bi_below <- sum(
    bi_below
  )

  n_bi_above <- sum(
    bi_above
  )

  low_bi_below <- sum(
    bi_below &
      x$low_score
  )

  low_bi_above <- sum(
    bi_above &
      x$low_score
  )


  bi_tab <- table(
    expected_biallelic_ge1 =
      x$biallelic_expected_ge1,

    low_score =
      x$low_score
  )

  bi_fisher_p <- NA

  if (
    nrow(bi_tab) == 2 &&
    ncol(bi_tab) == 2
  ) {

    bi_fisher_p <- fisher.test(
      bi_tab
    )$p.value
  }


  # -------------------------
  # Return one simple row
  # -------------------------

  data.frame(

    region = region_name,

    n_variants = nrow(x),

    # Homozygote benchmark
    hom_expected_lt1_n =
      n_hom_below,

    hom_expected_ge1_n =
      n_hom_above,

    hom_lt1_low_score_fraction =
      if (n_hom_below > 0)
        low_hom_below / n_hom_below
    else
      NA,

    hom_ge1_low_score_fraction =
      if (n_hom_above > 0)
        low_hom_above / n_hom_above
    else
      NA,

    hom_fisher_p =
      hom_fisher_p,


    # Homo + compound-het benchmark
    biallelic_expected_lt1_n =
      n_bi_below,

    biallelic_expected_ge1_n =
      n_bi_above,

    biallelic_lt1_low_score_fraction =
      if (n_bi_below > 0)
        low_bi_below / n_bi_below
    else
      NA,

    biallelic_ge1_low_score_fraction =
      if (n_bi_above > 0)
        low_bi_above / n_bi_above
    else
      NA,

    biallelic_fisher_p =
      bi_fisher_p,

    stringsAsFactors = FALSE
  )
}


# -----------------------------
# RUN THREE REGIONS
# -----------------------------

regions <- list(

  residues_1_315 =
    d[
      d$codon >= 1 &
        d$codon <= 315,
    ],

  full_gene_1_387 =
    d[
      d$codon >= 1 &
        d$codon <= 387,
    ],

  cytoplasmic_316_387 =
    d[
      d$codon >= 316 &
        d$codon <= 387,
    ]
)


result <- do.call(
  rbind,
  Map(
    analyze_region,
    regions,
    names(regions)
  )
)

rownames(result) <- NULL


# -----------------------------
# ADD GLOBAL BOUNDARIES
# -----------------------------

result$N_gnomAD <- N_GNOMAD

result$pathogenic_AF_pool_Q <- Q_PATH

result$AF_1_expected_hom <- (
  HOM_AF_BOUNDARY
)

result$approx_AC_1_expected_hom <- (
  HOM_AC_BOUNDARY
)

result$AF_1_expected_biallelic <- (
  BIALLELIC_AF_BOUNDARY
)

result$approx_AC_1_expected_biallelic <- (
  BIALLELIC_AC_BOUNDARY
)


# -----------------------------
# ROUND NUMBERS
# -----------------------------

num_cols <- vapply(
  result,
  is.numeric,
  logical(1)
)

result[num_cols] <- lapply(
  result[num_cols],
  function(x) signif(x, 4)
)


# -----------------------------
# WRITE ONE TSV
# -----------------------------

write.table(
  result,
  file = output,
  sep = "\t",
  row.names = FALSE,
  quote = FALSE,
  na = "NA"
)


# -----------------------------
# SIMPLE CONSOLE OUTPUT
# -----------------------------

cat("\n")
cat("============================================\n")
cat("SGCA EXPECTED RECESSIVE EXPOSURE\n")
cat("============================================\n\n")

cat(
  "gnomAD cohort N:",
  format(
    N_GNOMAD,
    big.mark = ","
  ),
  "\n\n"
)

cat(
  "Observed ClinVar P/LP allele pool Q:",
  signif(
    Q_PATH,
    4
  ),
  "\n\n"
)


cat(
  "HOMOZYGOTE-ONLY BOUNDARY\n"
)

cat(
  "AF for 1 expected homozygote:",
  signif(
    HOM_AF_BOUNDARY,
    4
  ),
  "\n"
)

cat(
  "Approximate AC:",
  round(
    HOM_AC_BOUNDARY
  ),
  "\n\n"
)


cat(
  "HOMOZYGOTE + COMPOUND-HET BOUNDARY\n"
)

cat(
  "AF for 1 expected biallelic genotype:",
  signif(
    BIALLELIC_AF_BOUNDARY,
    4
  ),
  "\n"
)

cat(
  "Approximate AC:",
  round(
    BIALLELIC_AC_BOUNDARY
  ),
  "\n\n"
)


cat(
  "FULL-GENE MISSENSE SUMMARY\n"
)

full <- result[
  result$region ==
    "full_gene_1_387",
]

cat(
  "Variants with <1 expected homozygote:",
  full$hom_expected_lt1_n,
  "\n"
)

cat(
  "Variants with >=1 expected homozygote:",
  full$hom_expected_ge1_n,
  "\n\n"
)

cat(
  "Variants with <1 expected biallelic genotype:",
  full$biallelic_expected_lt1_n,
  "\n"
)

cat(
  "Variants with >=1 expected biallelic genotype:",
  full$biallelic_expected_ge1_n,
  "\n\n"
)

cat(
  "Low-score fraction when expected biallelic <1:",
  full$biallelic_lt1_low_score_fraction,
  "\n"
)

cat(
  "Low-score fraction when expected biallelic >=1:",
  full$biallelic_ge1_low_score_fraction,
  "\n"
)

cat(
  "Fisher P:",
  full$biallelic_fisher_p,
  "\n\n"
)


cat(
  "Wrote:",
  normalizePath(
    output,
    mustWork = FALSE
  ),
  "\n"
)


cat(
  "\nIMPORTANT: the compound-heterozygote calculation is an approximation.\n"
)

cat(
  "Q only includes population-observed P/LP coding variants represented in this file,\n"
)

cat(
  "so it should be interpreted as a conservative/lower-bound estimate of the true\n"
)

cat(
  "SGCA pathogenic allele pool.\n"
)
