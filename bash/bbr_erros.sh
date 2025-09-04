#!/bin/bash

# Set the base path
MOUNT_PATH="/panfs/accrepfs.vampire/home/sardarn/test2"
SUBJ_PATH="${MOUNT_PATH}/BIDS/UKBB"
BBR_ERROR_LOG_FILE="${MOUNT_PATH}/rubinov/run_SpecialConnectomeDKT_bbr_error_subjs.log"
MISSING_CSV_LOG_FILE="${MOUNT_PATH}/rubinov/missing_csv_bbr_error_subjs_before.log"

# Clear previous log
> "${MISSING_CSV_LOG_FILE}"


# Check for missing CSV files in ConnectomeSpecialDKT directories
echo "Checking for subjects with ConnectomeSpecialDKT directory but missing CSV files..."

# Loop through subjects (read from participants.tsv)
subjects=$(awk 'NR>1{print $1}' "${SUBJ_PATH}/participants.tsv")

for subj in $subjects; do
    subj_dir="sub-${subj}"
    OUTPUTDIR="${SUBJ_PATH}/derivatives/${subj_dir}/ConnectomeSpecialDKT"
    RMDIR="${SUBJ_PATH}/derivatives/${subj_dir}/ConnectomeSpacialDKT"

    # Check if the ConnectomeSpecialDKT directory exists but contains no .csv files
    if [[ -d "${OUTPUTDIR}" && $(find "${OUTPUTDIR}" -name "*.csv" | wc -l) -eq 0 ]]; then
        echo "Subject ${subj} has ConnectomeSpecialDKT directory but no CSV files."
        echo "${subj}" >> "${MISSING_CSV_LOG_FILE}"  # Log subject ID
    fi


    # Check if the misspelled ConnectomeSpacialDKT directory exists and remove it
    if [[ -d "${RMDIR}" ]]; then
        echo "Found and deleting misspelled directory: ${RMDIR} for subject ${subj}"
        rm -rf "${RMDIR}"  # Remove the misspelled directory
    fi

done

# Step 3: Merge the new missing CSV log with the ongoing BBR error log
#cat "${MISSING_CSV_LOG_FILE}" >> "${BBR_ERROR_LOG_FILE}"

# Remove duplicates from the combined BBR error log
#sort -u "${BBR_ERROR_LOG_FILE}" -o "${BBR_ERROR_LOG_FILE}"

# Output the final combined BBR error log
#echo "Combined BBR error log created at: ${BBR_ERROR_LOG_FILE}"
