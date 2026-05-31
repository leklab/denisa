\# MLS-SGCA Functional Score Analysis



This repository contains scripts and documentation for generating and analyzing functional scores from saturation mutagenesis data for \*\*SGCA\*\*. The workflow is largely based on the computational framework of \*\*Saturation Mutagenesis-Reinforced Functional Assays (SMuRF)\*\*, but has been adapted and optimized for the SGCA multiplexed functional assay and downstream analysis.



The SMuRF workflow was published in \*\*Cell\*\* as \*Saturation mutagenesis-reinforced functional assays for disease-related genes\* by Ma et al. The article is available here: https://www.cell.com/cell/fulltext/S0092-8674(24)00976-0. The original SMuRF framework offers a simple and cost-effective saturation mutagenesis strategy paired with streamlined functional assays to improve interpretation of unresolved variants in disease-related genes.



The computational workflow is organized across several repositories:



\* \[\*\*Balthazar repository\*\*](https://github.com/leklab/Balthazar) is used to create the oligo library needed for saturation mutagenesis and to perform quality control for the resulting construct.

\* \[\*\*Gargamel repository\*\*](https://github.com/leklab/Gargamel) is used to process raw next-generation sequencing data and quantify variant enrichment.

\* \[\*\*Azrael repository\*\*](https://github.com/leklab/Azrael/) contains the original SMuRF analysis and plotting framework.

\* \*\*This repository\*\* contains the SGCA-adapted analysis scripts used to generate normalized MLS-SGCA functional scores, assign confidence classifications, annotate variants, and produce SGCA-specific downstream analyses.



\## Requirements



\### Python



Python is required for preprocessing and formatting steps.



Tested version:



```bash

Python 2.7.16

```



\### R



R is required for score processing, normalization, confidence classification, and plotting.



Tested version:



```bash

R 4.1.2

```



\### Required R libraries



```r

ggplot2

dplyr

ggsignif

scales

RColorBrewer

pROC

ggrepel

reshape2

argparse

cowplot

svglite

colorspace

tibble

stringr

```



Additional packages may be required depending on which downstream plotting scripts are used.



\## Overview of the Workflow



The SGCA analysis workflow consists of the following major steps:



1\. Process variant count output from the sequencing pipeline.

2\. Split variant count files into SGCA blocks.

3\. Replace zero-count variants with the corresponding wild-type values.

4\. Run DiMSum to combine replicate-level variant counts and estimate variant fitness.

5\. Format DiMSum outputs.

6\. Normalize variant fitness scores using synonymous variants within each block.

7\. Assign high- and low-confidence classifications using block-calibrated sigma thresholds.

8\. Annotate variants with external datasets and computational predictor scores.

9\. Generate downstream plots and analyses.



\## SMuRF Functional Score Calculation



The functional score calculation follows the general SMuRF framework.



Enrichment of a variant (`E\_var`) in a FACS group is calculated as the ratio of the count of the variant (`c\_var`) to the total count (`c\_total`) at the variant site:



```text

E\_var = c\_var / c\_total

```



Enrichment of the wild-type sequence (`E\_WT`) is calculated separately for each block. `E\_WT` is calculated as the ratio of the number of reads without a variant (`r\_WT`) to the number of reads with one or no variant (`r\_clean`):



```text

E\_WT = r\_WT / r\_clean

```



Relative enrichment (`rE`) is calculated as the ratio of enrichment in the high-signal group to enrichment in the low-signal group:



```text

rE\_var = E\_var\_high / E\_var\_low

rE\_WT  = E\_WT\_high / E\_WT\_low

```



The functional score of a variant in one biological replicate is calculated as the ratio of its relative enrichment to the relative enrichment of the wild-type sequence in the corresponding block:



```text

Functional\_score = rE\_var / rE\_WT

```



The SMuRF-style functional score is then represented on a log2 scale:



```text

SMuRF\_score = log2(Functional\_score)

```



For the SGCA workflow, biological replicates are combined using DiMSum before downstream normalization and analysis.



\## Fitness Score Combination Using DiMSum



The DiMSum pipeline was used to process variant counts and generate fitness scores across biological replicates.



Input files were prepared by SGCA block in order to account for block-specific wild-type variant counts. Variants with a count of zero were replaced by the corresponding wild-type value. Variant counts for each replicate within each SGCA block were then processed through \[DiMSum](https://github.com/lehner-lab/DiMSum/) from the STEAM stage.



Default DiMSum settings were used, aside from the following option:



```bash

\--sequenceType noncoding

```



This setting allows scores to be calculated at the variant level rather than the amino-acid level.



DiMSum aggregates replicate-level counts to generate a fitness score for each variant. The pipeline incorporates both the frequency of each variant and the observed effects on fitness across replicates and blocks. DiMSum also applies an error modeling approach to improve the reliability of variant-level fitness estimates.



The model accounts for multiple sources of error, including:



\* Poisson-based error due to low sequencing depth.

\* Multiplicative error that scales with sequencing counts.

\* Additive error that affects variants independently of sequencing count.



These error components are summarized into a sigma (`σ`) value, which represents the estimated uncertainty of each variant-level fitness estimate.



The main DiMSum-derived outputs used in this workflow are:



1\. The DiMSum fitness score, converted to the log2 scale.

2\. The sigma (`σ`) value, representing the estimated error of the variant score.



\## Fitness Score Normalization



To normalize the SGCA functional scores, synonymous variants were used as the neutral reference. Synonymous variants are expected to have minimal functional impact and therefore serve as an internal calibration set.



For each SGCA block, synonymous variants were used to define a block-specific normalization factor. The normalization procedure was performed as follows:



1\. Fitness scores were transformed from log scale to linear scale.

2\. The mean fitness score of synonymous variants was calculated within each block.

3\. This mean synonymous score was used as the block-specific scaling factor.

4\. All variants within the same block were normalized by this scaling factor.

5\. Normalized scores were transformed back to the log2 scale.



The resulting normalized value is referred to as the \*\*MLS-SGCA score\*\*.



This block-wise synonymous normalization helps correct block-specific technical effects and allows scores to be compared more consistently across SGCA blocks.



\## Confidence Score Generation and Classification



Following the DiMSum pipeline, each variant was assigned a sigma (`σ`) value representing the estimated error of the variant fitness score. A higher sigma value indicates greater uncertainty in the variant-level measurement.



For the SGCA workflow, confidence classification was calibrated using synonymous variants within each block. This was done to account for block-specific differences in score and error distributions.



Within each block, the sigma distribution of synonymous variants was used to define a confidence threshold. The first quartile (`Q1`) and third quartile (`Q3`) of the synonymous-variant sigma distribution were calculated, and the interquartile range (`IQR`) was defined as:



```text

IQR = Q3 - Q1

```



The upper sigma threshold was then set using a 3 × IQR rule:



```text

Threshold = Q3 + 3 × IQR

```



Variants with sigma values greater than this block-specific threshold were classified as low confidence. Variants with sigma values less than or equal to this threshold were classified as high confidence.



```text

sigma > Q3 + 3 × IQR     → LOW confidence

sigma ≤ Q3 + 3 × IQR     → HIGH confidence

```



This block-calibrated confidence classification approach uses synonymous variants as the neutral reference distribution and applies a more permissive 3 × IQR threshold compared with the original 1.5 × IQR rule. Low-confidence variants are excluded from most downstream analyses to improve robustness and reduce the impact of unreliable measurements.



\## Input Files



The primary input files are tab-delimited variant count or annotated score files generated from the upstream SMuRF/Gargamel/DiMSum workflow.



Typical required columns include:



```text

site

codon

nt\_seq

classification

functional\_score

fitness\_normalized

sigma

confidence

WT\_AA

Variant\_AA

```



Additional downstream analyses may require annotation columns such as:



```text

Clinvar\_clinical\_significance

gnomad4

alphamissense

primateAI\_3D

revel\_score

MutScore

esm1b

cadd

Maverick\_RecScore

meta\_svm\_score

mvp\_rankscore

```



\## Script Usage



Most scripts in this repository are written as command-line R scripts using `argparse`.



A typical script can be run as:



```bash

Rscript script\_name.r --input input\_file.tsv --output output\_file

```



Some scripts generate multiple outputs and therefore require additional output arguments. For example:



```bash

Rscript lollipop\_plot\_clinvar.r \\

&#x20; --input sgca\_scores.tsv \\

&#x20; --with\_domains\_output SGCA\_ClinVar\_lollipop\_WITH\_domains \\

&#x20; --no\_domains\_output SGCA\_ClinVar\_lollipop\_NO\_domains

```



The exact usage for each script is documented in the header of the script.



\## Output Files



The workflow generates several types of output files, including:



\* Block-specific variant count files.

\* DiMSum output files.

\* Annotated variant-level score tables.

\* Normalized MLS-SGCA score tables.

\* Confidence-classified variant tables.

\* Plot files in `.png` and `.pdf` formats.



\## Notes



Low-confidence variants are generally excluded from downstream analyses unless otherwise stated.



All SGCA analyses are performed using codon or amino-acid position coordinates where appropriate. Protein domain analyses use SGCA domain boundaries defined by amino-acid position.



The scripts in this repository are adapted from the broader SMuRF computational framework but have been modified for SGCA-specific normalization, confidence calibration, annotation, and visualization.



