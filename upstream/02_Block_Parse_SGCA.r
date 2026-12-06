# 02_Block_Parse_SGCA.r
#
# Split SGCA nt_seq variants into predefined blocks for DiMSum (hardcoded boundaries).
# Blocks (1-based, inclusive):
#   blk1: 1-205
#   blk2: 206-444
#   blk3: 445-683
#   blk4: 684-922
#   blk5: 923-1161
#
# Usage:
#   Rscript 02_Block_Parse_SGCA.r --variant sgca_variantCounts_site.txt --wildtype sgca_sequence.txt --prefix sgca
#
# Notes:
# - Assumes df$site is 1-based CDS position.
# - Adds a WT nt_seq row (sequence only) to the top of each block file.
# - Does NOT fill WT count values; if your next step expects WT counts, add them there or in a later step.

suppressPackageStartupMessages({
  library(dplyr)
  library(argparse)
})

# ---- Hardcoded SGCA block boundaries ----
block_df <- data.frame(
  block = 1:5,
  start = c(1, 206, 445, 684, 923),
  end   = c(205, 444, 683, 922, 1161)
)

# ---- Argument parsing ----
parser <- ArgumentParser(description = 'Split SGCA nucleotide sequences into predefined blocks for DiMSum')
parser$add_argument('-v', '--variant', type = 'character', required = TRUE,
                    help = 'Output from 01_Variant_Prep_SGCA.py (must contain nt_seq and site)')
parser$add_argument('-w', '--wildtype', type = 'character', required = TRUE,
                    help = 'WT nucleotide sequence file (single sequence; FASTA header lines will be ignored)')
parser$add_argument('-p', '--prefix', type = 'character', required = TRUE,
                    help = 'Output file prefix')
args <- parser$parse_args()

# ---- Read variant table ----
df <- read.delim(args$variant, stringsAsFactors = FALSE, check.names = FALSE)

required_cols <- c("nt_seq", "site")
missing <- setdiff(required_cols, colnames(df))
if (length(missing) > 0) {
  stop(paste0("Missing required column(s) in --variant file: ", paste(missing, collapse = ", ")))
}

# Ensure site numeric
df$site <- as.integer(df$site)

# ---- Read WT sequence ----
wt_lines <- readLines(args$wildtype, warn = FALSE)
# Drop FASTA headers if present
wt_lines <- wt_lines[!grepl("^>", wt_lines)]
wt <- paste(wt_lines, collapse = "")
wt <- gsub("\\s+", "", wt)

if (nchar(wt) < max(block_df$end)) {
  stop(paste0("WT sequence length (", nchar(wt), ") is shorter than required max block end (", max(block_df$end), ")."))
}

# ---- Assign each row to a block using hardcoded boundaries ----
assign_block <- function(site) {
  idx <- which(site >= block_df$start & site <= block_df$end)
  if (length(idx) == 1) return(block_df$block[idx])
  return(NA_integer_)
}

df$block <- vapply(df$site, assign_block, integer(1))

# Drop anything outside defined blocks
df_in <- df %>% filter(!is.na(block))

if (nrow(df_in) == 0) {
  stop("No variants fell into the hardcoded SGCA block boundaries. Check site numbering and WT reference.")
}

# ---- Slice sequences per block and write output files ----
for (i in block_df$block) {
  bstart <- block_df$start[block_df$block == i]
  bend   <- block_df$end[block_df$block == i]

  # WT block sequence
  wt_block <- substring(wt, bstart, bend)

  # Variants in this block
  df_block <- df_in %>%
    filter(block == i) %>%
    mutate(
      nt_seq_block = substring(nt_seq, bstart, bend)
    )

  # Basic sanity checks: block slice length should match WT block length
  expected_len <- nchar(wt_block)
  bad_len <- which(nchar(df_block$nt_seq_block) != expected_len)
  if (length(bad_len) > 0) {
    stop(paste0(
      "Found ", length(bad_len), " nt_seq entries with incorrect sliced block length in block ", i,
      ". Expected ", expected_len, " nt. This usually means nt_seq length doesn't match WT length."
    ))
  }

  # Prepare output: drop helper cols, rename block slice to nt_seq, add WT row at top
  df_out <- df_block %>%
    select(-c(site, block, nt_seq)) %>%
    rename(nt_seq = nt_seq_block) %>%
    select(nt_seq, everything()) %>%
    add_row(nt_seq = wt_block, .before = 1)

  output_file <- paste0(args$prefix, "_variantCounts_block", i, ".txt")
  write.table(df_out, file = output_file, sep = "\t", row.names = FALSE, quote = FALSE)
}

message("Done. Wrote: ", paste0(args$prefix, "_variantCounts_block1.txt ... ", args$prefix, "_variantCounts_block5.txt"))
