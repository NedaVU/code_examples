# Update Feb,11th , 2025 - working on both platypus and gdpr data

# Aim: splitting the data into discovery and test sets without applying standardization.
# The data is split properly into 80% discovery and 20% test sets, with corresponding IDs preserved,
# and everything is saved in both matrix and DataFrame formats.

import numpy as np
import pandas as pd
import os
import pdb
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler
from scipy.io import savemat


# Define variables and paths
mod_group = 'UKB'
regress_type = 'reg_age_gender'
data_type = 'gdpr' #or platypus

regions = ['dlpfc', 'substantia-nigra', \
           'putamen', 'nucleus-accumbens', 'hypothalamus', \
           'hippocampus', 'cerebellar-hemisphere', \
           'caudate', 'anterior-cingulate', 'amygdala']

# Data paths
proj_path = '/data1/rubinov_lab/brain_genomics/'
main_path = '/data1/rubinov_lab/Neda/MyPhD/ukb_phenotypes/{}_data'.format(data_type)
phen_path = main_path + '/output/phenotypes/no_reg/modified/cleaned/{}'.format(regress_type) #gdpr data
write_path = phen_path + '/for_twas'

# Define covariates path dynamically
covs_path = '/data1/rubinov_lab/brain_genomics/paper_twas/inputs_UKB/covariates.csv' if data_type == 'platypus' else os.path.join(main_path, 'covariates_8388_white.txt')


# Define the directory where the results will be saved
os.makedirs(write_path, exist_ok=True)


# load putput
# o_filename = 'MeanFA_slant'
# o_filename = 'NumStreamlines_slant'
# o_filename = 'MeanFA_DKT'
o_filename = 'NumStreamlines_DKT_LRavg'
o_file_path = os.path.join(phen_path, f'{o_filename}.csv')
o_df=pd.read_csv(o_file_path, delimiter='\t')
     
# load inputs
filenames = ['Volume_data', 'Thickness_data', 'Area_data']
dataframes = []
for filename in filenames:
    file_path = os.path.join(phen_path, f'{filename}.csv')
    df = pd.read_csv(file_path, delimiter='\t')
    ids_column = df['IDs']
    # Drop columns tha contain 'fp' im their label
    df = df.loc[:, ~df.columns.str.contains('fp')]
    dataframes.append(df.drop(columns=['IDs']))

i_df = pd.concat(dataframes, axis=1)
i_df.insert(0, 'IDs', ids_column)

print(i_df)
print(o_df)


# Load the subject data
subj_df = pd.read_csv(covs_path, delimiter='\t')
subj_idxs = subj_df['eid'].index
subj_arr = subj_df['eid']


# Check if the IDs match in order
if not i_df['IDs'].equals(subj_df['eid']): print("The order of IDs does NOT match.")
if not o_df['IDs'].equals(i_df['IDs']):
    common_ids = pd.Index(o_df['IDs']).intersection(i_df['IDs'])
    print('#common subjs: ',common_ids.shape)
    # Reorder both DataFrames based on the common list of subjects
    o_df = o_df[o_df['IDs'].isin(common_ids)].set_index('IDs').loc[common_ids].reset_index()
    i_df = i_df[i_df['IDs'].isin(common_ids)].set_index('IDs').loc[common_ids].reset_index()

    
# Remove the 'IDs' and convert to matrices
o_df_matrix = o_df.drop(columns=['IDs']).values
i_df_matrix = i_df.drop(columns=['IDs']).values

# get feature labels
i_df_labels = i_df.columns.drop(['IDs'])
o_df_labels = o_df.columns.drop(['IDs'])

# Transpose the data to have samples as rows and features as columns
Y = o_df_matrix        # Shape: [#subjs, #network features]
X = i_df_matrix  # Shape: [#subjs, #regional features]


# Debugging: Print dimensions
print("Dimensions before NaN removal:")
print("subj_idxs size:", len(subj_idxs))
print("X shape:", X.shape)
print("Y shape:", Y.shape)


# Remove rows (subjects) with NaN values in X or Y
mask = ~np.isnan(X).any(axis=1) & ~np.isnan(Y).any(axis=1)
X_clean = X[mask]
Y_clean = Y[mask]


# Debugging: Print dimensions after NaN removal
print("Dimensions after NaN removal:")
print("subj_idxs_clean size:", len(subj_idxs[mask]))
print("X_clean shape:", X_clean.shape)
print("Y_clean shape:", Y_clean.shape)
print("Cleaned Subject Idxs:", subj_idxs[mask])

print("i_df_labels shape:", i_df_labels.shape)
print("o_df_labels shape:", o_df_labels.shape)


# map the original indices after nan-removal in 'subj_idxs_clean' to new sequential indices.
index_mapping = {original_index: i for i, original_index in enumerate(subj_idxs[mask])}
sequential_indices = np.arange(len(subj_idxs[mask]))


# ---- Split data into Discovery (80%) and test (20%) sets -----
discovery_idxs, test_idxs = train_test_split(sequential_indices, test_size=0.2, random_state=42)
discovery_mask = np.isin(sequential_indices, discovery_idxs)
test_mask = ~discovery_mask

# Split the data accordingly
X_discovery, X_test = X_clean[discovery_mask], X_clean[test_mask]
Y_discovery, Y_test = Y_clean[discovery_mask], Y_clean[test_mask]
print("X_discovery.shape: ", X_discovery.shape)
print("Y_discovery.shape: ", Y_discovery.shape)

print("X_test.shape: ", X_test.shape)
print("Y_test.shape: ", Y_test.shape)



#-------- Convert discovery and test set to DataFrame
# Apply the mask to subj_idxs to keep only valid subject IDs
subj_eid_clean = subj_arr[mask].to_numpy()
discovery_ids = subj_eid_clean[discovery_mask]

discovery_df_X = pd.DataFrame(X_discovery, columns=i_df_labels)
discovery_df_X.insert(0, 'IDs', discovery_ids)  # Add 'eid' as the first column


discovery_df_Y = pd.DataFrame(Y_discovery, columns=o_df_labels)
discovery_df_Y.insert(0, 'IDs', discovery_ids) 

test_ids = subj_eid_clean[test_idxs]
test_df_X = pd.DataFrame(X_test, columns=i_df_labels)
test_df_X.insert(0, 'IDs', test_ids)  

test_df_Y = pd.DataFrame(Y_test, columns=o_df_labels)
test_df_Y.insert(0, 'IDs', test_ids)  

# ------- Save discovery data
savemat(os.path.join(write_path, "discovery_X.mat"), {'X_discovery': X_discovery})
savemat(os.path.join(write_path, "discovery_Y.mat"), {'Y_discovery': Y_discovery})
discovery_df_X.to_csv(os.path.join(write_path, "discovery_X.csv"), index=False)
discovery_df_Y.to_csv(os.path.join(write_path, "discovery_Y.csv"), index=False)

# Save test data
savemat(os.path.join(write_path, "test_X.mat"), {'X_test': X_test})
savemat(os.path.join(write_path, "test_Y.mat"), {'Y_test': Y_test})
test_df_X.to_csv(os.path.join(write_path, "test_X.csv"), index=False)
test_df_Y.to_csv(os.path.join(write_path, "test_Y.csv"), index=False)

print(f"Discovery and test sets saved in {write_path}")
