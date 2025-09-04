#!/bin/bash 
## Script for running PrediXcan Association 

## modified by Neda, Oct 2023 
## modified version is reading phenotypes related to NETWORK-GENE project
## "" new update is for twas across regions (updated March 2024) ""

module purge
ml GCC/8.2.0 OpenMPI/3.1.4 Python/3.7.2
source /data1/rubinov_lab/brain_genomics/models_PrediXcan_v8/venv_predixcan/bin/activate

######################
GROUP=UKB
MODEL=JTI
WHICH=cross ## same or cross

PHENS=volume_data
#PHENS=area_data
#PHENS=thickness_data
######################

top_dir="/data1/rubinov_lab/brain_genomics"
out_dir="/fs1/rubinov_lab/Neda/MyPhD/scripts_TWAS"
twas_script="${top_dir}/models_PrediXcan_v8/MetaXcan/software/PrediXcanAssociation.py"

## inputs 
grex_path="/data1/rubinov_lab/brain_genomics/paper_twas/inputs_${GROUP}/grex_${MODEL}"
phen_file="/fs1/rubinov_lab/Neda/MyPhD/ukb_phenotypes/platypus_data/output/phenotypes/no_reg/modified/${PHENS}.csv"
covs_file="${top_dir}/paper_twas/inputs_${GROUP}/covariates.csv"

## output 
outs_dir="${out_dir}/outputs_${GROUP}/singlegene_twas_metaxcan_${MODEL}"
if [ ! -d "$outs_dir" ]; then
    mkdir -p "$outs_dir"
fi


## brain regions - phenotype
brain_names=(prefrontal-cortex)
#brain_names=(anterior-cingulate)


## twas on same region : grex_names=(dlpfc) 
## twas cross regions
grex_names=(dlpfc_psychencode dlpfc substantia-nigra putamen nucleus-accumbens hypothalamus hippocampus cerebellar-hemisphere caudate anterior-cingulate amygdala )


## covariates 
covs=(age isMale) 
for i in {1..40}
do
    covs+=(PC${i})
done

## TWAS
if [[ $WHICH = same ]]
then

    ## (same reg for grex and phen) 
    for idx in ${!brain_names[*]}
    do 
        echo -e "- ${brain_names[$idx]} -"
        python -u ${twas_script} \
            --hdf5_expression_file ${grex_path}/${grex_names[$idx]}.hdf5 \
            --input_phenos_file ${phen_file} \
            --input_phenos_column ${brain_names[$idx]} \
            --covariates_file ${covs_file} \
            --covariates ${covs[*]} \
            --output ${outs_dir}/${brain_names}/${PHENS}/${grex_names[$idx]}.txt &  
    done

elif [[ $WHICH = cross ]]
then

    ## make dir for PHEN results
    write_dir="${out_dir}/outputs_${GROUP}/singlegene_twas_metaxcan_${MODEL}/${brain_names}/cross_regs/${PHENS}"
    if [ ! -d "$write_dir" ]; then
        mkdir -p "$write_dir"
    fi
    
    ## (cross reg for grex and phen)
    for idx1 in ${!brain_names[*]}
    do
        for idx2 in ${!grex_names[*]}
        do
            if [[ $idx1 -eq $idx2 ]]; then
                continue
            fi

            b1=${brain_names[$idx1]}
            b2=${grex_names[$idx2]}

            echo -e "- ${b2} expr, ${b1} phen -"
            python -u ${twas_script} \
                --hdf5_expression_file ${grex_path}/${b2}.hdf5 \
                --input_phenos_file ${phen_file} \
                --input_phenos_column ${b1} \
                --covariates_file ${covs_file} \
                --covariates ${covs[*]} \
                --output ${write_dir}/grex_${b2}_phen_${b1}.txt 
        done
    done

fi

