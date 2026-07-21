#!/bin/bash

module load FLASH/2.2.00-foss-2020b
module load SciPy-bundle/2024.05-gfbf-2024a
module load matplotlib/3.9.2-gfbf-2024a

for f in R1.*.high.fastq.gz
do

    sample=$(echo "$f" | cut -d'.' -f2)

    echo
    echo "Processing sample ${sample}"

    python3 run_nonsense_analysis.py ${sample}

    echo
    echo "Running identity QC for sample ${sample}"

    python3 qc_identity.py ${sample}


done

python3 analyze_replicates.py
