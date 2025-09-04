#!/bin/bash

## This script calculates the Genetic Relationship Matrix (GRM)
## for the UK Biobank (UKB) cohort based on 10k subjects.
## It focuses on specific SNPs used in the JTI models. 
##
## Neda, Sep 2023

main_path="/data1/rubinov_lab/Neda/MyPhD/scripts_heritability"
bgen_path="${main_path}/genotypes_hg37/bgen_JTI_10k_cc"
out_path="${main_path}/grm_10k_cc"

if [ ! -d "$out_path" ]; then
    mkdir -p "$out_path"
fi

chromosomes=(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22)

# Loop through chromosomes and run analysis in parallel
for ((i = 0; i < ${#chromosomes[@]}; i++)); do
    chr1="${chromosomes[i]}"
    chr2="${chromosomes[${#chromosomes[@]} - i - 1]}" # Match chromosomes in reverse order

    # Run analysis for chr1
    gcta \
        --bgen "${bgen_path}/c${chr1}_filtered_10k.bgen" \
        --sample "${bgen_path}/c${chr1}_filtered_10k.sample" \
        --make-grm \
        --thread-num 10 \
        --out "${out_path}/c${chr1}" 

    # Run analysis for chr2
    gcta \
        --bgen "${bgen_path}/c${chr2}_filtered_10k.bgen" \
        --sample "${bgen_path}/c${chr2}_filtered_10k.sample" \
        --make-grm \
        --thread-num 10 \
        --out "${out_path}/c${chr2}" 
done

# Wait for all background jobs to complete
wait
