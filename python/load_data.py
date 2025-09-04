import numpy as np
import pandas as pd
import os
from sklearn.model_selection import train_test_split
from scipy.io import savemat

def define_paths(data_type, regress_type):
    """Define paths based on the selected data_type."""
    proj_path = '/data1/rubinov_lab/brain_genomics/'
    main_path = f'/data1/rubinov_lab/Neda/MyPhD/ukb_phenotypes/{data_type}_data'
    phen_path = f'{main_path}/output/phenotypes/no_reg/modified/cleaned/{regress_type}'
    write_path = f'{phen_path}/for_twas'
    os.makedirs(write_path, exist_ok=True)
    return main_path, phen_path, write_path

def load_data(phen_path, filenames, o_filename):
    """Load input and output datasets."""
    o_df = pd.read_csv(os.path.join(phen_path, f'{o_filename}.csv'), delimiter='\t')
    
    dataframes = []
    for filename in filenames:
        df = pd.read_csv(os.path.join(phen_path, f'{filename}.csv'), delimiter='\t')
        ids_column = df['IDs']
        df = df.loc[:, ~df.columns.str.contains('fp')]
        dataframes.append(df.drop(columns=['IDs']))
    
    i_df = pd.concat(dataframes, axis=1)
    i_df.insert(0, 'IDs', ids_column)
    
    return i_df, o_df

def load_subject_data(main_path):
    """Load subject data."""
    subj_path = f'{main_path}/covariates_8388_white.txt'
    subj_df = pd.read_csv(subj_path, delimiter='\t')
    return subj_df

def process_data(i_df, o_df, subj_df):
    """Ensure ID matching and clean NaN values."""
    if not i_df['IDs'].equals(subj_df['eid']):
        print("The order of IDs does NOT match.")
    if not o_df['IDs'].equals(i_df['IDs']):
        common_ids = pd.Index(o_df['IDs']).intersection(i_df['IDs'])
        o_df = o_df[o_df['IDs'].isin(common_ids)].set_index('IDs').loc[common_ids].reset_index()
        i_df = i_df[i_df['IDs'].isin(common_ids)].set_index('IDs').loc[common_ids].reset_index()
    
    X = i_df.drop(columns=['IDs']).values
    Y = o_df.drop(columns=['IDs']).values
    mask = ~np.isnan(X).any(axis=1) & ~np.isnan(Y).any(axis=1)
    return X[mask], Y[mask], subj_df['eid'][mask], i_df.columns.drop(['IDs']), o_df.columns.drop(['IDs'])

def split_and_save(X, Y, subj_ids, i_labels, o_labels, write_path):
    """Split data into discovery and test sets and save them."""
    sequential_indices = np.arange(len(subj_ids))
    discovery_idxs, test_idxs = train_test_split(sequential_indices, test_size=0.2, random_state=42)
    
    discovery_mask = np.isin(sequential_indices, discovery_idxs)
    test_mask = ~discovery_mask
    
    X_discovery, X_test = X[discovery_mask], X[test_mask]
    Y_discovery, Y_test = Y[discovery_mask], Y[test_mask]
    
    discovery_ids = subj_ids.to_numpy()[discovery_mask]
    test_ids = subj_ids.to_numpy()[test_mask]
    
    discovery_df_X = pd.DataFrame(X_discovery, columns=i_labels)
    discovery_df_X.insert(0, 'IDs', discovery_ids)
    discovery_df_Y = pd.DataFrame(Y_discovery, columns=o_labels)
    discovery_df_Y.insert(0, 'IDs', discovery_ids)
    
    test_df_X = pd.DataFrame(X_test, columns=i_labels)
    test_df_X.insert(0, 'IDs', test_ids)
    test_df_Y = pd.DataFrame(Y_test, columns=o_labels)
    test_df_Y.insert(0, 'IDs', test_ids)
    
    savemat(os.path.join(write_path, "discovery_X.mat"), {'X_discovery': X_discovery})
    savemat(os.path.join(write_path, "discovery_Y.mat"), {'Y_discovery': Y_discovery})
    discovery_df_X.to_csv(os.path.join(write_path, "discovery_X.csv"), index=False)
    discovery_df_Y.to_csv(os.path.join(write_path, "discovery_Y.csv"), index=False)
    
    savemat(os.path.join(write_path, "test_X.mat"), {'X_test': X_test})
    savemat(os.path.join(write_path, "test_Y.mat"), {'Y_test': Y_test})
    test_df_X.to_csv(os.path.join(write_path, "test_X.csv"), index=False)
    test_df_Y.to_csv(os.path.join(write_path, "test_Y.csv"), index=False)
    
    print(f"Discovery and test sets saved in {write_path}")

# Main execution
if __name__ == "__main__":
    data_type = 'gdpr'  # Change to 'platypus' as needed
    regress_type = 'reg_age_gender'
    o_filename = 'NumStreamlines_DKT_LRavg'
    filenames = ['Volume_data', 'Thickness_data', 'Area_data']
    
    main_path, phen_path, write_path = define_paths(data_type, regress_type)
    i_df, o_df = load_data(phen_path, filenames, o_filename)
    subj_df = load_subject_data(main_path)
    X, Y, subj_ids, i_labels, o_labels = process_data(i_df, o_df, subj_df)
    split_and_save(X, Y, subj_ids, i_labels, o_labels, write_path)
