"""

Description:
    This script regresses out confounding effects of age and gender from phenotypic data .

Usage:
    >> python regress_confounds.py [group] [phenotype_data_type]
    Example: >> python regress_confounds.py UKB volume_data


Outputs:
    Outputs CSV files with confounders regressed out, saved in a specified directory.
changes in this code: 
for gdpr data. diffusional phenotypes are upper triangle of connectome metrices and some values are NaN
SO for regressing out covars (age and gender) from them I have modified function that handle NAN values

Author:
    Neda SP, February 2023
    Last Update Oct 2024- modified for gdpr data


"""
import numpy as np 
import pandas as pd 
import h5py
import sys 
import os 
import pdb
from sklearn.linear_model import LinearRegression

group = sys.argv[1]  ##UKB
phen_type = sys.argv[2]  ##Volume_data / Thickness_data / Area_data / MeanFA_DKT/

## paths 
main_path = '/fs1/rubinov_lab/Neda/MyPhD/ukb_phenotypes/gdpr_data'
phen_path = main_path + '/output/phenotypes/no_reg/modified/cleaned/{}_LRavg.csv' ## phen

id_path = main_path + '/UKB_8669_eids_iswhite.txt' ## id for all valid subjs
covs_path = main_path + '/scripts/covariates/covariates_8388_white.txt' ## valid white subjs : 8399 subjects
outp_path = main_path + '/output/phenotypes/no_reg/modified/cleaned/reg_age_gender/{}_LRavg.csv' 

if not os.path.exists(outp_path):
    os.makedirs(outp_path)

##################################################################

## Function: regress out all covariates 
## X: (n_samples, n_features)
## y: (n_samples) 
def compute_y_residuals(cov_data, y):
    """
    This function takes a set of covariates (`cov_data`) and a response variable (`y`), 
    removes the influence of the covariates from the response variable via linear regression, 
    and returns the residuals. 

     Notes:
    ------
    - The function handles NaN values in `y` by excluding them from the regression process. 
      After computing the residuals for the valid data, it reinserts the NaN values 
      back into the residuals array at their original positions.
    - The function also performs a correlation analysis between the residuals and the covariates 
      to check if any significant correlation remains.
    """

    # Step 1: Preserve the original indices with NaN
    y_original = y.copy()

    # Step 2: Identify the indices where y has NaN values
    valid_indices = ~np.isnan(y)
    
    # Step 3: Filter cov_data and y to only include valid (non-NaN) values
    y_non_nan = y[valid_indices]
    cov_data_non_nan = cov_data[valid_indices]

    # pdb.set_trace()

    # Step 4: Fit the regression model on non-NaN data
    lr = LinearRegression().fit(cov_data_non_nan, y_non_nan)
    
    # Step 5: Predict the values based on covariates
    y_pred_non_nan = lr.predict(cov_data_non_nan)
    
    # Step 6: Calculate the residuals
    residuals_non_nan = y_non_nan - y_pred_non_nan

    # Step 7: Reconstruct the residuals vector with the original length
    residuals = np.full_like(y_original, np.nan)  # Create an array full of NaN
    residuals[valid_indices] = residuals_non_nan  # Replace NaN with computed residuals
    
    # Convert residuals to a DataFrame for easy handling
    residuals_df = pd.DataFrame({'Residuals': residuals})

    # Concatenate residuals with covariates for correlation analysis
    analysis_df = pd.concat([cov_data, residuals_df], axis=1)

    # Compute correlations between residuals and covariates
    correlation_matrix = analysis_df.corr().loc['Residuals', ['age', 'gender']]

    # Output the correlation values
    print("Correlation of residuals with age:", correlation_matrix['age'])
    print("Correlation of residuals with gender:", correlation_matrix['gender'])

    # Check for significant correlation
    if np.all(np.abs(correlation_matrix) < 0.1):  # Threshold for correlation significance can be adjusted
        print("Residuals are not significantly correlated with the covariates.")
    else:
        print("Some residuals might still be correlated with covariates. Further investigation needed.")

    return residuals 


##################################################################

## func: regress covariates from phenotypes 
def regress_phen(phen_old, cov_data): 

    pdb.set_trace()


    print(phen_old.columns)  # check the actual column names


    ## apply regression 
    phen_new = pd.DataFrame().reindex_like(phen_old)

    if group == 'HCP':
        phen_new['sample_id'] = phen_old['sample_id']
        phen_new['subject_id'] = phen_old['subject_id']
       

        for pname in phen_new.columns[2:]:
            phen_vals = phen_old[pname].values
            phen_new[pname] = compute_y_residuals(cov_data, phen_vals) 

    elif group == 'UKB': 
        phen_new['IDs'] = phen_old['IDs']

        for pname in phen_new.columns[1:]:
            phen_vals = phen_old[pname].values
            phen_new[pname] = compute_y_residuals(cov_data, phen_vals) 

    ## write to file 
    pdb.set_trace()    
    ofile = outp_path.format(phen_type)

    phen_new.to_csv(ofile, sep='\t', index=False)
    print('Output saved in: {}'.format(ofile))

##################################################################

## main function 
def main(): 
    ## read covariates 
    if group == 'HCP': ids = ['sample_id', 'subject_id']
    elif group == 'UKB': ids = ['eid']
    else: ids = None

    # Read the covariate file and original phenotypes
    covs_df = pd.read_csv(covs_path, sep='\t')

    
    phen_old = pd.read_csv(phen_path.format(phen_type), sep='\t')
    white_eid = pd.read_csv(id_path, sep='\t', usecols=['eid', 'isWhite'])


    pdb.set_trace()

    # Filter phen_old to include only rows where isWhite == 1
    filtered_phen_old = phen_old[white_eid['isWhite'] == 1].reset_index(drop=True)

      
    # Check the id order if the same in covs and phenotypes
    if covs_df['eid'].equals(filtered_phen_old['IDs']):
        print("The 'eid' columns in both DataFrames are in the same order.")
    else:
        print("The 'eid' columns are not in the same order. Reordering now...")
        
        # Reorder covs_df to match filtered_phen_old
        covs_df = covs_df.set_index('eid').loc[filtered_phen_old['IDs']].reset_index()
        
        assert covs_df['eid'].equals(filtered_phen_old['IDs']), "Reordering failed. The 'eid' columns still do not match."
        print("Reordering successful.")
    
    
    # Select only age and gender columns for regression
    regress_phen(filtered_phen_old, covs_df[['age', 'gender']])

if __name__ == "__main__":
    main()


