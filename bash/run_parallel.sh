#!/bin/bash

# Set the base paths
MOUNT_PATH="/panfs/accrepfs.vampire/home/sardarn/test2"
SUBJ_PATH="${MOUNT_PATH}/BIDS/UKBB"
SUBJECTS_FILE="${SUBJ_PATH}/participants.tsv"
LABELS_DIR="${MOUNT_PATH}/ForNeda"
LOG_FILE="${MOUNT_PATH}/rubinov/run_SpecialConnectomeDKT_missing_subjs.log"
SUCCESS_LOG_FILE="${MOUNT_PATH}/rubinov/run_SpecialConnectomeDKT_success_subjs.log"
BBR_ERROR_LOG_FILE="${MOUNT_PATH}/rubinov/run_SpecialConnectomeDKT_bbr_error_subjs.log"

# Check if the participants.tsv file exists
if [[ ! -f "${SUBJECTS_FILE}" ]]; then
    echo "Error: participants.tsv file not found at ${SUBJECTS_FILE}"
    exit 1
fi

# Read subject IDs from participants.tsv, accessing the 'eid' column
subjects=$(awk 'NR>1{print $1}' "${SUBJECTS_FILE}")

# Clear the log files
echo "Subjects with missing directories:" > "${LOG_FILE}"
echo "Subjects with all files present and process completed successfully:" > "${SUCCESS_LOG_FILE}"
echo "Subjects with BBR errors:" > "${BBR_ERROR_LOG_FILE}"

# Function to process one subject
process_subject() {
    local subj="$1"

    echo "Processing subject ${subj}"

    local subj_dir="sub-${subj}"

    # Set paths for this subject
    local SUBJECT_DIR="${SUBJ_PATH}/derivatives/${subj_dir}"

    local FREESURFER_OUTPUT="${SUBJECT_DIR}/freesurfer/freesurfer"
    local PREQUALDIR="${SUBJECT_DIR}/PreQual"
    local TCK_DIR="${SUBJECT_DIR}/ConnectomeSpecial"
    local WMATLASDIR="${SUBJECT_DIR}/WMAtlas"
    local OUTPUTDIR="${SUBJECT_DIR}/ConnectomeSpecialDKT"

    # Check if the OUTPUTDIR exists and contains .csv files
    if [[ -d "${OUTPUTDIR}" && $(find "${OUTPUTDIR}" -name "*.csv" | wc -l) -gt 0 ]]; then
        echo "Subject ${subj} already processed. Skipping."
        return
    fi

    # Find the tractography file (.tck)
    local TCK_FILE
    TCK_FILE=$(find "${TCK_DIR}" -name "*.tck" | head -n 1)
    if [[ -z "${TCK_FILE}" ]]; then
        echo "Warning: No .tck file found for subject ${subj} in ${TCK_DIR}. Skipping."
        echo "${subj}: Missing TCK_FILE in ${TCK_DIR}" >> "${LOG_FILE}"
        return
    fi

    # Create the output directory if it doesn't exist
    mkdir -p "${OUTPUTDIR}"

    # Initialize a flag to check for missing directories
    local missing_dir=false
    local missing_dirs_list=""

    # Check for FREESURFER_OUTPUT
    if [[ ! -d "${FREESURFER_OUTPUT}" ]]; then
        echo "Warning: FREESURFER_OUTPUT directory not found for subject ${subj}."
        missing_dir=true
        missing_dirs_list+=" FREESURFER_OUTPUT"
    fi
    # Check for PREQUALDIR
    if [[ ! -d "${PREQUALDIR}" ]]; then
        echo "Warning: PREQUALDIR directory not found for subject ${subj}."
        missing_dir=true
        missing_dirs_list+=" PREQUALDIR"
    fi
    # Check for WMATLASDIR
    if [[ ! -d "${WMATLASDIR}" ]]; then
        echo "Warning: WMATLASDIR directory not found for subject ${subj}."
        missing_dir=true
        missing_dirs_list+=" WMATLASDIR"
    fi

    if [[ "${missing_dir}" = true ]]; then
        echo "Skipping subject ${subj} due to missing directories."
        echo "${subj}: Missing directories:${missing_dirs_list}" >> "${LOG_FILE}"
        return
    fi

    # A counter for BBR error
    local bbr_error_count=0

    # Run the Singularity command and monitor output line by line
    singularity --debug exec \
        --bind "${SUBJECT_DIR}","${LABELS_DIR}","/fs1/rubinov_lab/bin","/fs1/rubinov_lab/Neda/MyPhD/NeuroGenomics-Network/ukb_phenotypes/modular-code/bash" \
        /fs1/rubinov_lab/bin/diffusion.sif \
        bash /fs1/rubinov_lab/Neda/MyPhD/NeuroGenomics-Network/ukb_phenotypes/modular-code/bash/get_connectome_v2.sh \
        "${FREESURFER_OUTPUT}" \
        "${PREQUALDIR}" \
        "${TCK_FILE}" \
        "${WMATLASDIR}" \
        "${OUTPUTDIR}" 2>&1 | while IFS= read -r line; do
            echo "$line"  # Print the output to the console for debugging

            # Check for BBR error messages
            if echo "$line" | grep -q "ERROR::set_bbr_seg: could not find any boundary points!"; then
                ((bbr_error_count++))
            fi

            # If we hit 3 BBR errors, log and skip the subject
            if [[ $bbr_error_count -ge 3 ]]; then
                echo "${subj}: Skipping subject due to repeated BBR errors." >> "${BBR_ERROR_LOG_FILE}"
                echo "${subj}: Repeated BBR errors (occurrences: ${bbr_error_count})."
                return  # Skip logging to SUCCESS_LOG_FILE
            fi
        done

    # If the BBR error count is less than 3 and the process completed, log success
    if [[ $bbr_error_count -lt 3 ]]; then
        echo "${subj}: Process completed successfully." >> "${SUCCESS_LOG_FILE}"
    fi

    echo "Finished processing subject ${subj}"
}

# Limit the number of concurrent jobs
max_jobs=10

for subj in $subjects; do
    # Wait if necessary before starting a new job
    while [ "$(jobs -r | wc -l)" -ge "$max_jobs" ]; do
        sleep 1
    done

    # Start the process in the background
    process_subject "$subj" &
done

# Wait for all background jobs to finish
wait
