
#!/bin/bash

########################################################
# Script Name: Filter and Convert Genotype Data
# Description: This script filters original .bgen genotype files to include only 
#              specified participants (10k sampled individuals), reorders them by 
#              participant order, indexes the resulting .bgen files, and finally 
#              converts them to VCF format. The purpose is to prepare data for 
#              genetic analysis by focusing on a subset of data defined by 
#              participant IDs and specific SNPs.
#
# BGEN File Content:
#    1.Variants Across Chromosomes:
#        A BGEN file can include data from one or more chromosomes.
#        it is common to split BGEN files by chromosome
#        containing all genetic variants (SNPs, indels, etc.) identified on those chromosomes.
#
#    2.Data for Each Variant:
#        Variant Identifier: Often a rsID or a similar identifier.
#        Position: The genomic position of the variant on the chromosome.
#        Alleles: Typically the reference and alternate alleles. 
#        Genotype Probabilities: For each sample, the file can store probabilities that reflect the confidence in each genotype call.
#                    For example, the probability that a genotype is 0/0, 0/1, or 1/1 in the case of biallelic variants.
#
#
# Author: Neda
# Date Created: October 2023
# Last Modified: May 2024
#
# Usage:
#   ./this_script.sh
#   Ensure that you have PLINK 2 and bgenix installed and accessible in your PATH.
#
# Dependencies:
#   - PLINK 2: Used for filtering .bgen files and exporting them in desired formats.
#   - bgenix: Used for indexing .bgen files and converting them to VCF format.
#
# Inputs:
#   - .bgen files located in /data1/rubinov_lab/brain_genomics/data_UKB/downloads/genotypes_hg37
#   - .sample files corresponding to each .bgen file
#   - List of SNP identifiers from /data1/rubinov_lab/brain_genomics/models_JTI/rsids_by_tissue/all_rsids.txt
#   - List of participant IDs to keep (sampled_10k_ukb_eids.txt / sampled_10k_ukb_eids_rs.txt)
#
# Outputs:
#   - Filtered .bgen files in /data1/rubinov_lab/Neda/MyPhD/scripts_heritability/genotypes_hg37/bgen_JTI_10k
#   - Converted VCF files in /data1/rubinov_lab/Neda/MyPhD/scripts_heritability/genotypes_hg37/vcf_JTI_10k
#

## Randomly sample 10k subjects, shuffle the lines, and select the first 10k lines from the shuffled file
#shuf -n 10000 ukb_eids.txt > sampled_10k_ukb_eids.txt
# for functional data:
##shuf -n 10000 ukb_eids_rs.txt > sampled_10k_ukb_eids_rs.txt

########################################################

main_path="/data1/rubinov_lab"
in_path="${main_path}/brain_genomics/data_UKB/downloads/genotypes_hg37"
sample_path="${main_path}/Neda/MyPhD/scripts_heritability"
path_jti="${main_path}/brain_genomics/models_JTI/rsids_by_tissue/all_rsids.txt"

out_path="${sample_path}/genotypes_hg37"
bgen_path="${out_path}/bgen_JTI_10k_cc"
vcf_path="${out_path}/vcf_JTI_10k_cc"

# Check if dir exists
for dir in "$bgen_path" "$vcf_path" "$out_path"
do
    if [ ! -d "$dir" ]; then
        mkdir -p "$dir"
    fi
done


# Loop through chromosomes from 1 to 22
for CHR in {1..22}
do
    ## Use plink2 to filter .bgen files
    ## Sort by bgen participant order
    ## Then convert the BGEN files to VCF format. 

    plink2 \
        --bgen ${in_path}/c${CHR}_filtered.bgen ref-first \
        --sample ${in_path}/cohort_filtered.sample \
        --keep ${sample_path}/ukb_eids_cc.txt \
        --extract ${path_jti} \
        --snps-only \
        --export bgen-1.2 \
        --out ${bgen_path}/c${CHR}_filtered_10k

    bgenix -g ${bgen_path}/c${CHR}_filtered_10k.bgen -index -clobber
    bgenix -g ${bgen_path}/c${CHR}_filtered_10k.bgen -vcf > ${vcf_path}/c${CHR}_filtered_10k.vcf 

done
