# 05_format_SGCA.r
#
# Combine DiMSum block outputs (fitness_singles_b1..b5.txt), merge SGCA Gargamel annotations,
# do confidence classification (sigma outliers), and normalize scores by synonymous mean per block.
#
# SGCA hardcoded blocks (1-based, inclusive):
#   blk1: 1-205   (len 205)
#   blk2: 206-444 (len 239)
#   blk3: 445-683 (len 239)
#   blk4: 684-922 (len 239)
#   blk5: 923-1161 (len 239)
#
# Usage:
#   Rscript 05_format_SGCA.r --gargamel all_blocks_func_combined_SGCA1_v2.tsv --output sgca_smurf_scores.tsv

suppressPackageStartupMessages({
  library(dplyr)
  library(argparse)
})

# ---- Hardcoded SGCA block boundaries & offsets ----
block_map <- tibble::tibble(
  Block = 1:5,
  start = c(1, 206, 445, 684, 923),
  end   = c(205, 444, 683, 922, 1161)
) %>%
  mutate(
    offset = start - 1,
    block_len = end - start + 1
  )

# ---- Args ----
parser <- ArgumentParser(description = 'SGCA: format DiMSum output, classify confidence, normalize to SMuRF scores')
parser$add_argument('-g', '--gargamel', type = 'character', required = TRUE,
                    help = 'Gargamel combined variant table for SGCA (must contain site, WT_nt, Variant_nt; plus annotations if available)')
parser$add_argument('-o', '--output', type = 'character', required = TRUE,
                    help = 'Output TSV filename')
args <- parser$parse_args()

# ---- Find fitness files ----
file_pattern <- "^fitness_singles_b([1-5])\\.txt$"
files <- list.files(pattern = file_pattern)

if (length(files) == 0) {
  stop("No fitness files found matching fitness_singles_b1.txt .. fitness_singles_b5.txt in current directory.")
}

# Order by block number
files <- files[order(as.numeric(gsub("fitness_singles_b(\\d+)\\.txt", "\\1", files)))]

# ---- Read and combine DiMSum outputs ----
dfs <- list()

for (f in files) {
  b <- as.numeric(gsub("fitness_singles_b(\\d+)\\.txt", "\\1", f))
  if (!(b %in% block_map$Block)) next

  x <- read.table(f, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)

  # Required columns in YOUR DiMSum output
  req <- c("Pos", "WT_nt", "Mut", "fitness", "sigma")
  missing <- setdiff(req, colnames(x))
  if (length(missing) > 0) {
    stop(paste0("File ", f, " is missing required column(s): ", paste(missing, collapse = ", ")))
  }

  # Assign Block from filename
  x$Block <- b

  # Enforce block demarcations: Pos must be within block length
  blen <- block_map$block_len[block_map$Block == b]
  bad <- which(x$Pos < 1 | x$Pos > blen)
  if (length(bad) > 0) {
    stop(paste0(
      "In ", f, ", found Pos outside expected range 1..", blen,
      " (based on SGCA block demarcations). Example bad Pos: ", x$Pos[bad[1]]
    ))
  }

  dfs[[length(dfs) + 1]] <- x
}

df <- dplyr::bind_rows(dfs)
if (nrow(df) == 0) stop("No rows read from fitness files after filtering blocks 1..5.")

# Uppercase to match Gargamel
df$WT_nt <- toupper(df$WT_nt)
df$Mut   <- toupper(df$Mut)

# Apply SGCA offsets to get global site
df <- df %>%
  left_join(block_map %>% select(Block, offset), by = "Block") %>%
  mutate(site = Pos + offset) %>%
  select(-offset)

# Build merge key: site:WT:Mut
df <- df %>%
  mutate(variant_key = paste(site, WT_nt, Mut, sep = ":"))

# ---- Read Gargamel combined variant file ----
original <- read.delim(args$gargamel, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)

# Minimum required columns
orig_req <- c("site", "WT_nt", "Variant_nt")
orig_missing <- setdiff(orig_req, colnames(original))
if (length(orig_missing) > 0) {
  stop(paste0("Gargamel file missing required column(s): ", paste(orig_missing, collapse = ", ")))
}

original$WT_nt <- toupper(original$WT_nt)
original$Variant_nt <- toupper(original$Variant_nt)

original <- original %>%
  mutate(variant_key = paste(site, WT_nt, Variant_nt, sep = ":"))

# ---- Merge annotations onto DiMSum results ----
merged <- df %>%
  left_join(original, by = "variant_key", suffix = c("", "_gargamel"))

# If 'classification' exists only in Gargamel, bring it into main column name
if (!("classification" %in% colnames(merged)) && ("classification_gargamel" %in% colnames(merged))) {
  merged$classification <- merged$classification_gargamel
}

# ---- Confidence classification using sigma IQR rule ----
Q1 <- quantile(merged$sigma, 0.25, na.rm = TRUE)
Q3 <- quantile(merged$sigma, 0.75, na.rm = TRUE)
IQRv <- Q3 - Q1
upper_bound <- Q3 + 1.5 * IQRv
merged <- merged %>%
  mutate(confidence = ifelse(sigma <= upper_bound, "HIGH", "LOW"))

# ---- Normalization by synonymous mean within block ----
syn <- merged %>%
  filter(!is.na(classification) & classification == "Synonymous") %>%
  mutate(fitness_normal_scale = exp(fitness))

mean_by_block <- syn %>%
  group_by(Block) %>%
  summarise(scaling_factor = mean(fitness_normal_scale, na.rm = TRUE), .groups = "drop")

merged <- merged %>%
  left_join(mean_by_block, by = "Block") %>%
  mutate(
    fitness_normalized = log(exp(fitness) / scaling_factor),
    fitness = log2(exp(fitness)),
    fitness_normalized = log2(exp(fitness_normalized))
  )

# If Gargamel Variant_nt is absent in merge for some rows, fall back to DiMSum Mut
if (!("Variant_nt" %in% colnames(merged))) {
  merged$Variant_nt <- merged$Mut
} else {
  merged$Variant_nt <- ifelse(is.na(merged$Variant_nt) | merged$Variant_nt == "", merged$Mut, merged$Variant_nt)
}

# ---- Reorder columns (using what SGCA Gargamel actually has) ----
front <- c("gene", "site", "codon", "WT_nt", "Variant_nt", "WT_AA", "Variant_AA",
           "classification", "Clinvar_clinical_significance",
           "Block", "fitness", "fitness_normalized", "sigma", "confidence")

merged <- merged %>%
  select(-variant_key) %>%
  relocate(any_of(front), .before = 1) %>%
  arrange(site, Variant_nt)

# ---- Write output ----
write.table(merged, file = args$output, row.names = FALSE, sep = "\t", quote = FALSE)
message("Wrote: ", args$output)
