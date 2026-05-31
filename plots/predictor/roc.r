# roc.r
#
# This script processes the MLS-SGCA variant count file to generate ROC curves for variant effect predictors.
# Usage: Rscript roc.r --input <input_file> --output <output_file>
#

library(pROC)
library(dplyr)
library(argparse)

parse_args <- function() {
  parser <- ArgumentParser(description = 'Generate ROC curves from MLS-SGCA variant count file.')
  parser$add_argument('-i', '--input', required = TRUE, help = 'Input MLS-SGCA variant count file')
  parser$add_argument('-o', '--output', required = TRUE, help = 'Output PDF')
  return(parser$parse_args())
}

args <- parse_args()

df <- read.delim(args$input)

# Define blocks
breaks <- c(-Inf, 205, 444, 683, 922, Inf)
labels <- c("blk1", "blk2", "blk3", "blk4", "blk5")
df$block <- cut(df$site, breaks = breaks, labels = labels)

# Filter data
df <- df[df$classification == "Missense",]
df <- df[df$functional_score != 0,]
df$gnomad4[is.na(df$gnomad4)] <- 0
df$functional_score <- log2(df$functional_score)

# Define ClinVar pathogenic variants
clinvar_pos <- c("Pathogenic/Likely pathogenic", "Pathogenic", "Likely pathogenic")

# Define ROC response
df$response <- ifelse(df$Clinvar_clinical_significance %in% clinvar_pos, 1, 2)
df$response[df$gnomad4 > 1.4E-5 & !df$Clinvar_clinical_significance %in% clinvar_pos] <- 0
df <- df[!df$response == 2,]

# Prepare predictor scores
df <- df %>%
  mutate(across(c(meta_svm_score, cadd, revel_score, functional_score, mvp_rankscore,
                  MutScore, primateAI_3D, Maverick_RecScore, alphamissense),
                ~ ifelse(is.na(.), 0, .))) %>%
  mutate(across(c(meta_svm_score, cadd, revel_score, functional_score, mvp_rankscore,
                  MutScore, primateAI_3D, Maverick_RecScore, alphamissense),
                as.numeric)) %>%
  filter(meta_svm_score != 0 &
           cadd != 0 &
           revel_score != 0 &
           functional_score != 0 &
           mvp_rankscore != 0 &
           MutScore != 0 &
           primateAI_3D != 0 &
           Maverick_RecScore != 0 &
           alphamissense != 0)

# Compute ROC curves
roc_data_metaSVM <- roc(df$response, df$meta_svm_score)
roc_data_CADD <- roc(df$response, df$cadd)
roc_data_REVEL <- roc(df$response, df$revel_score)
roc_data_smurf <- roc(df$response, df$functional_score)
roc_data_gMVP_rankscore <- roc(df$response, df$mvp_rankscore)
roc_data_mutscore <- roc(df$response, df$MutScore)
roc_primateai <- roc(df$response, df$primateAI_3D)
roc_maverick <- roc(df$response, as.numeric(df$Maverick_RecScore))
roc_alphamis <- roc(df$response, as.numeric(df$alphamissense))

# Save plot
pdf(file = args$output, width = 4, height = 4)
par(bg = NA)

# Generate ROC plot
plot(roc_data_gMVP_rankscore, col = "lavender", lwd = 2, xlab = "", ylab = "")
plot(roc_data_metaSVM, col = "lightblue", lwd = 2, add = TRUE)
plot(roc_data_CADD, col = "gainsboro", lwd = 2, add = TRUE)
plot(roc_data_mutscore, col = "lightpink", lwd = 2, add = TRUE)
plot(roc_maverick, col = "black", lwd = 2, add = TRUE)
plot(roc_primateai, col = "purple", lwd = 2, add = TRUE)
plot(roc_alphamis, col = "mistyrose", lwd = 2, add = TRUE)
plot(roc_data_REVEL, col = "green", lwd = 2, add = TRUE)
plot(roc_data_smurf, col = "orange", lwd = 2, add = TRUE)

# Add legend
dddigit <- 2

legend_text <- c(paste0("MVP (AUC=", round(auc(roc_data_gMVP_rankscore), dddigit), ")"),
                 paste0("metaSVM (AUC=", round(auc(roc_data_metaSVM), dddigit), ")"),
                 paste0("CADD (AUC=", round(auc(roc_data_CADD), dddigit), ")"),
                 paste0("MutScore (AUC=", round(auc(roc_data_mutscore), dddigit), ")"),
                 paste0("MAVERICK (AUC=", round(auc(roc_maverick), dddigit), ")"),
                 paste0("PrimateAI_3D (AUC=", round(auc(roc_primateai), dddigit), ")"),
                 paste0("AlphaMissense (AUC=", round(auc(roc_alphamis), dddigit), ")"),
                 paste0("REVEL (AUC=", round(auc(roc_data_REVEL), dddigit), ")"),
                 paste0("SMuRF (AUC=", round(auc(roc_data_smurf), dddigit), ")"))

legend("bottomright",
       legend = legend_text,
       col = c("lavender", "lightblue", "gainsboro", "lightpink", "black", "purple", "mistyrose", "green", "orange"),
       lwd = 4,
       cex = 0.46)

# Add labels
title(xlab = "Specificity", line = 2.8, adj = 0.5, cex.axis = 0.8, font.axis = 2, font.lab = 2)
title(ylab = "Sensitivity", line = 1.9, adj = 0.5, cex.axis = 0.8, font.axis = 2, font.lab = 2)
title(main = "SGCA", cex.main = 0.8, line = 2.2, adj = 0.02)

dev.off()