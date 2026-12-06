#!/bin/bash
# run_dimsum_sgca.sh

# Loop through SGCA blocks 1 to 5
for i in {1..5}; do
    projectName="SGCA_$i"
    countPath="./sgca_variantCounts_block${i}.txt"
    wildtypeSequence=$(awk 'NR==2 {print $1}' "$countPath")

    /gpfs/gibbs/project/brueckner/kn396/DiMSum/DiMSum --projectName "$projectName" \
             --experimentDesignPath ./sgca_experimentDesign.txt \
             --startStage 4 \
             --numCores 12 \
             --countPath "$countPath" \
             --wildtypeSequence "$wildtypeSequence" \
             --sequenceType noncoding
done
