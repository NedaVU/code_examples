#!/bin/bash

# This script processes diffusion MRI data to generate brain connectomes weighted by various metrics.
# It uses tools from MRtrix3 and FSL.
#Neda Sardaripour- 2024

#--------------------------
# Setting up environment variables
#--------------------------

# Input arguments
export FREESURFER_OUTPUT=${1}   # Directory containing FreeSurfer outputs
export PREQUALDIR=${2}          # Directory with preprocessed diffusion MRI data
export TCK_FILE=${3}            # Tractography file (.tck file)
export WMATLASDIR=${4}          # Directory containing white matter atlas data (transformation files)
export OUTPUTDIR=${5}           # Output directory where results will be saved

# Define lookup tables for atlas relabeling. Update these paths if necessary.
export ORIGLABELS=${6:-/home/sardarn/test2/ForNeda/FreeSurferColorLUT.txt}  # Original FreeSurfer color lookup table
export NEWLABELS=${7:-/home/sardarn/test2/ForNeda/fs_default.txt}           # New lookup table for relabeling

# Create OUTPUTDIR if it doesn't exist
mkdir -p "${OUTPUTDIR}"

#--------------------------
# Define paths to necessary files
#--------------------------

# Find DWI, BVEC, and BVAL files in PREQUALDIR/PREPROCESSED/
export DWI=$(find "${PREQUALDIR}/PREPROCESSED/" -name "*dwmri.nii.gz" )
export BVEC=$(find "${PREQUALDIR}/PREPROCESSED/" -name "*bvec" )
export BVAL=$(find "${PREQUALDIR}/PREPROCESSED/" -name "*bval" )

# Check if DWI, BVEC, and BVAL files are found
if [ -z "${DWI}" ] || [ -z "${BVEC}" ] || [ -z "${BVAL}" ]; then
    echo "Error: DWI, BVEC, or BVAL files not found in ${PREQUALDIR}/PREPROCESSED/"
    exit 1
fi

#--------------------------
# Converting MRI files and setting paths
#--------------------------

# Convert FreeSurfer T1 image from mgz to nii.gz format
# Loading file: ${FREESURFER_OUTPUT}/mri/orig/001.mgz
# This one failed to converge (caused bbr error message)
#mrconvert -datatype uint32 "${FREESURFER_OUTPUT}/mri/orig/001.mgz" "${OUTPUTDIR}/T1.nii.gz"
# Try this one:
# mrconvert -datatype uint32 "${FREESURFER_OUTPUT}/mri/T1.mgz" "${OUTPUTDIR}/T1.nii.gz"
# and if that doesn't work, try this one:
mrconvert -datatype uint32 "${FREESURFER_OUTPUT}/mri/orig.mgz" "${OUTPUTDIR}/T1.nii.gz"

export T1="${OUTPUTDIR}/T1.nii.gz"

# Check if T1 image was successfully created
if [ ! -f "${T1}" ]; then
    echo "Error: Failed to create T1 image at ${T1}"
    exit 1
fi

# Finding the FreeSurfer labels file
# Loading file: ${FREESURFER_OUTPUT}/mri/aparc+aseg.mgz
export FREESURFER_LABELS=$(find "${FREESURFER_OUTPUT}/mri/" -name 'aparc+aseg.mgz' )
if [ -f "${FREESURFER_LABELS}" ]; then
    echo "Successfully found FreeSurfer segmentation image at ${FREESURFER_LABELS}." >> "${OUTPUTDIR}/log.txt"
else
    echo "FAILED: No FreeSurfer segmentation image at ${FREESURFER_LABELS}." >> "${OUTPUTDIR}/log.txt"
    exit 1
fi

#--------------------------
# Registration
#--------------------------

# Paths for transformation files (??)
# Loading files from: ${WMATLASDIR}
export epi_transform="${WMATLASDIR}/dwmri%ANTS_t1tob0.txt"
export t1_to_template_affine="${WMATLASDIR}/dwmri%0GenericAffine.mat"
export t1_to_template_invwarp="${WMATLASDIR}/dwmri%1InverseWarp.nii.gz"

# Extract mean B0 image from DWI
# Loading files: ${DWI}, ${BVEC}, ${BVAL}
dwiextract "${DWI}" -fslgrad "${BVEC}" "${BVAL}" - -bzero | mrmath - mean "${OUTPUTDIR}/b0.nii.gz" -axis 3

# Convert FreeSurfer labels image to NIfTI format and adjust data orientation
# Loading file: ${FREESURFER_LABELS}
mrconvert -datatype uint32 "${FREESURFER_LABELS}" "${OUTPUTDIR}/aparcaseg_inT1space.nii.gz" -strides -1,2,3

# Relabel the segmentation using the new lookup table
# Loading files: ${ORIGLABELS}, ${NEWLABELS}
labelconvert "${OUTPUTDIR}/aparcaseg_inT1space.nii.gz" "${ORIGLABELS}" "${NEWLABELS}" "${OUTPUTDIR}/atlas_freesurfer_inT1space.nii.gz"

# Prepare brain-only T1 image
# Loading file: ${FREESURFER_OUTPUT}/mri/brainmask.mgz
mrconvert -datatype uint32 "${FREESURFER_OUTPUT}/mri/brainmask.mgz" "${OUTPUTDIR}/T1_brainonly.nii.gz" -strides -1,2,3

# Register B0 image to T1 image
# Using files: ${OUTPUTDIR}/b0.nii.gz, ${T1}, ${OUTPUTDIR}/T1_brainonly.nii.gz
epi_reg --epi="${OUTPUTDIR}/b0.nii.gz" --t1="${T1}" --t1brain="${OUTPUTDIR}/T1_brainonly.nii.gz" --out="${OUTPUTDIR}/b02t1"

# Invert the transformation matrix
# Loading file: ${OUTPUTDIR}/b02t1.mat
convert_xfm -omat "${OUTPUTDIR}/t12b0.mat" -inverse "${OUTPUTDIR}/b02t1.mat"

# Apply the transformation to the atlas
# Loading file: ${OUTPUTDIR}/atlas_freesurfer_inT1space.nii.gz
flirt -in "${OUTPUTDIR}/atlas_freesurfer_inT1space.nii.gz" -ref "${OUTPUTDIR}/b0.nii.gz" -applyxfm -init "${OUTPUTDIR}/t12b0.mat" -out "${OUTPUTDIR}/atlas_freesurfer_subj.nii.gz" -interp nearestneighbour
export ATLAS="${OUTPUTDIR}/atlas_freesurfer_subj.nii.gz"

#--------------------------
# Generate Connectomes
#--------------------------

echo "Map tracks to connectomes guided by atlas..." >> "${OUTPUTDIR}/log.txt"

# Map tracks to connectome (weighted by Number of Streamlines)
# Loading files: ${TCK_FILE}, ${ATLAS}
tck2connectome "${TCK_FILE}" "${ATLAS}" "${OUTPUTDIR}/CONNECTOME_Weight_NUMSTREAMLINES_Atlas_DKT.csv" -symmetric
if [ -f "${OUTPUTDIR}/CONNECTOME_Weight_NUMSTREAMLINES_Atlas_DKT.csv" ]; then
    echo "Successfully created connectome weighted by number of streamlines." >> "${OUTPUTDIR}/log.txt"
else
    echo "FAILED: Did not create connectome weighted by number of streamlines." >> "${OUTPUTDIR}/log.txt"
    exit 1
fi

# Map tracks to connectome (weighted by Mean Length of Streamlines)
# Loading files: ${TCK_FILE}, ${ATLAS}
tck2connectome "${TCK_FILE}" "${ATLAS}" "${OUTPUTDIR}/CONNECTOME_Weight_MEANLENGTH_Atlas_DKT.csv" -scale_length -stat_edge mean -symmetric
if [ -f "${OUTPUTDIR}/CONNECTOME_Weight_MEANLENGTH_Atlas_DKT.csv" ]; then
    echo "Successfully created connectome weighted by mean length of streamlines." >> "${OUTPUTDIR}/log.txt"
else
    echo "FAILED: Did not create connectome weighted by mean length of streamlines." >> "${OUTPUTDIR}/log.txt"
    exit 1
fi

# Compute FA per streamline and create FA-weighted connectome
echo "Compute FA per streamline and create the FA-weighted connectome..." >> "${OUTPUTDIR}/log.txt"

# Check if FA image exists
# Loading file: ${PREQUALDIR}/SCALARS/dwmri_tensor_fa.nii.gz
if [ ! -f "${PREQUALDIR}/SCALARS/dwmri_tensor_fa.nii.gz" ]; then
    echo "Error: FA image not found at ${PREQUALDIR}/SCALARS/dwmri_tensor_fa.nii.gz" >> "${OUTPUTDIR}/log.txt"
    exit 1
fi

# Loading files: ${TCK_FILE}, ${PREQUALDIR}/SCALARS/dwmri_tensor_fa.nii.gz
tcksample "${TCK_FILE}" "${PREQUALDIR}/SCALARS/dwmri_tensor_fa.nii.gz" "${OUTPUTDIR}/mean_FA_per_streamline.csv" -stat_tck mean

# Loading files: ${TCK_FILE}, ${ATLAS}, ${OUTPUTDIR}/mean_FA_per_streamline.csv
tck2connectome "${TCK_FILE}" "${ATLAS}" "${OUTPUTDIR}/CONNECTOME_Weight_MeanFA_Atlas_DKT.csv" -scale_file "${OUTPUTDIR}/mean_FA_per_streamline.csv" -stat_edge mean -symmetric
if [ -f "${OUTPUTDIR}/CONNECTOME_Weight_MeanFA_Atlas_DKT.csv" ]; then
    echo "Successfully created connectome weighted by mean FA." >> "${OUTPUTDIR}/log.txt"
else
    echo "FAILED: Did not create connectome weighted by mean FA." >> "${OUTPUTDIR}/log.txt"
    exit 1
fi

# End of script

#python qa.py ${OUTPUTDIR}/b0.nii.gz ${ATLAS} ${OUTPUTDIR}/CONNECTOME_Weight_NUMSTREAMLINES_Atlas_DKT.csv ${OUTPUTDIR}/CONNECTOME_Weight_MEANLENGTH_Atlas_DKT.csv ${OUTPUTDIR}/CONNECTOME_Weight_MeanFA_Atlas_DKT.csv ${OUTPUTDIR}/QA.png
