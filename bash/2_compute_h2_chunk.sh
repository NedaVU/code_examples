
#!/bin/bash

echo "Starting script..."

#####################
phen=Volume_data
#phen=Thickness_data
#phen=Area_data
#####################

# Check the value of 'phen' and set 'regions' accordingly
if [ "$phen" == "Volume_data" ]; then
    regions=(Caudalanteriorcingulate Rostralanteriorcingulate Caudalmiddlefrontal Rostralmiddlefrontal G_S_transv_frontopol G_S_frontomargin Hippocampus Amygdala Accumbens_area Putamen Caudate Cerebellum_White_Matter)
elif [ "$phen" == "Thickness_data" ] || [ "$phen" == "Area_data" ]; then
    regions=(Caudalanteriorcingulate Rostralanteriorcingulate Caudalmiddlefrontal Rostralmiddlefrontral G_S_transv_frontopol G_S_frontomargin)
else
    echo "Unknown phenotype: $phen"
    exit 1
fi

main_path=/data1/rubinov_lab/Neda/MyPhD/scripts_heritability
grms_path=${main_path}/grm_40k
phen_path=${main_path}/phens_GCTA/${phen}
target_dir=${main_path}/h2_40k/${phen}

if [ ! -d "$target_dir" ]; then
  mkdir -p "$target_dir"
fi

# Function to compute heritability for a region
compute_heritability() {
    local region="$1"
    gcta \
        --mgrm ${grms_path}/chr_list.txt \
        --pheno "${phen_path}/${region}.phen" \
        --reml \
        --thread-num 1 \
        --out "${target_dir}/${region}"
}

# Export the function for parallel execution
export -f compute_heritability

# Define the maximum number of parallel tasks and chunk size
max_parallel_tasks=4
chunk_size=3

# Process the regions in chunks
for ((start = 0; start < ${#regions[@]}; start += chunk_size)); do
    end=$((start + chunk_size - 1))
    end=$((end >= ${#regions[@]} ? ${#regions[@]} - 1 : end))

    # Create an array with the regions for the current chunk
    chunk=("${regions[@]:start:chunk_size}")

    # Use a loop to run the function for each region in the chunk
    for region in "${chunk[@]}"; do
        compute_heritability "$region" &
    done

    # Limit the number of concurrent processes
    while [ $(jobs | wc -l) -ge $max_parallel_tasks ]; do
        sleep 1
    done
done

# Wait for all processes to complete
wait

echo "Script completed."
