import pandas as pd
import numpy as np
import pdb
import matplotlib.pyplot as plt
import os
import statsmodels.stats.multitest as smm


'''
this script is FDR-correcting p values
 add gene position and chromosome 
 save file in .txt file in (.../MyPhD/scripts_TWAS/outputs_UKB/singlegene_twas_metaxcan_JTI/{reg}/cross_regs/volume_data/corrected)
 then make manhattan plot and save them (.../MyPhD/scripts_TWAS/outputs_UKB/plots/manh_plots)

Neda - Feb 2024
last update July 2024

'''

group = 'UKB'
phens = 'volume_data'
model = 'metaxcan_JTI'
regs = {'prefrontal-cortex'}
#regs = {'anterior-cingulate'}
## cross regions
grx_regs={'dlpfc', 'substantia-nigra', 'putamen', 'nucleus-accumbens', \
             'hypothalamus', 'hippocampus', 'cerebellar-hemisphere', 'caudate', 'anterior-cingulate', 'amygdala'}


## manh: gene positions along chromosomes
pos = pd.read_table('/fs1/rubinov_lab/Neda/MyPhD/scripts_TWAS/gene_positions.bed',usecols=['chrom', 'gene_id', 'rank'])
rankings = dict(zip(pos['gene_id'], pos['rank']))
chr_dict = dict(zip(pos['gene_id'], pos['chrom']))


## main loop
for r, reg in enumerate(regs):
    for g, grx_reg in enumerate(grx_regs):

        ## read twas
        tfile = '/fs1/rubinov_lab/Neda/MyPhD/scripts_TWAS/outputs_{}/singlegene_twas_{}/{}/cross_regs/{}/grex_{}_phen_{}.txt'.format(group, model, reg, phens, grx_reg, reg)
        df = pd.read_table(tfile, sep='\t', usecols=['gene', 'pvalue'])
        df['gene'] = df['gene'].str.lstrip('b').str.strip('\'')
        df['logp'] = -np.log10(df['pvalue'])
    
        # Filter out rows with missing p-values
        df = df.dropna(subset=['pvalue'])
        
        # Perform FDR correction on remaining p-values
        rejected, pvals_corrected = smm.fdrcorrection(df['pvalue'])
        df['logq'] = -np.log10(pvals_corrected)
    
    
        ## add position info
        df['rank'] = df['gene'].map(rankings)
        df['chrom'] = df['gene'].map(chr_dict)
    
        # save corrected results
        fdr_dir = '/fs1/rubinov_lab/Neda/MyPhD/scripts_TWAS/outputs_{}/singlegene_twas_{}/{}/cross_regs/{}/corrected/'.format(group, model, reg, phens)   
        os.makedirs(fdr_dir, exist_ok=True)

        df.to_csv(f'/fs1/rubinov_lab/Neda/MyPhD/scripts_TWAS/outputs_{group}/singlegene_twas_{model}/{reg}/cross_regs/{phens}/corrected/grex_{grx_reg}_phen_{reg}_FDR.txt', sep='\t', index=False)

        ## sort by gene position
        df.sort_values('rank', inplace=True)
        df = df.loc[~df['rank'].isnull()]


        ## organize by chrom
        cdata = {c: df.loc[df['chrom']==c] for c in range(1,23)}


        # Extract data for plotting
        x = []  # x-coordinates, -log10(q-values)
        y = []  # y-coordinates, chromosome positions
        
        # Define the directory path
        output_dir = 'manh_plots' 
        
        # Ensure the output directory exists
        os.makedirs(output_dir, exist_ok=True)
        
        # Initialize variables to keep track of chromosome midpoints and gene counts
        chromosome_numbers = list(cdata.keys())  # List of chromosome numbers
        chromosome_midpoints = []
        gene_count = 0
        
        for chrom, df in cdata.items():
            # Check if the DataFrame is not empty
            if not df.empty:
                gene_count_in_chrom = len(df)
                gene_count += gene_count_in_chrom
        
                # Calculate the midpoint of the current chromosome
                midpoint = gene_count - gene_count_in_chrom // 2
                chromosome_midpoints.append(midpoint)
        
                x.extend(df['logq'].values)  # Negative log q-values(FDR)
                y.extend([chrom] * len(df))  # Chromosome position repeated for each gene
        
        # Create the Manhattan plot
        plt.figure(figsize=(16, 8), dpi=300)  # Specify the dpi for high quality
        plt.scatter(range(len(x)), x, c=y, cmap='viridis', marker='.', s=24**2, alpha=0.5)
        
        # Set chromosome midpoints as x-axis labels
        plt.xticks(chromosome_midpoints, chromosome_numbers, rotation=0, fontsize=20)
        #plt.yticks(fontsize=28)  # Increase y-axis label font size
        plt.yticks(fontsize=28)  # Specify y-axis tick values and increase font size
        
        plt.xlabel('Chromosome', fontsize=30)
        plt.ylabel('-log10(p), FDR corrected', fontsize=30)
        plt.title('Manhattan Plot for Genes', fontsize=30)
        
        # Add a threshold line at -log10(q) = 1.3
        plt.axhline(y=1.3, color='black', linestyle='--', linewidth=1, label='FDR Threshold (1.3)')
        
        # Define the file path for saving the plot
        output_file = os.path.join(output_dir, f'manhattan_plot_cross_{grx_reg}_{phens}_{reg}.png')
        
        
        # Save the plot to the specified directory
        plt.savefig(output_file, dpi=300)
        
        # Show the plot (if needed)
        #plt.show()




