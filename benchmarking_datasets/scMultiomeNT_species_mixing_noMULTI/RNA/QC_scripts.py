import numpy as np
import pandas as pd
import scanpy as sc
import scanpy.external as sce
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import rankdata
import matplotlib.ticker as ticker
from scipy.optimize import curve_fit
from scipy.interpolate import UnivariateSpline
from collections import Counter
from scipy.stats import linregress
import os

def add_library_complexity_info(adata, path_to_human_read_count, path_to_mouse_read_count, setting):
    ''' Given an adata, adds the number of human and mouse reads per barcode if supplied the path to these text files.
    There are 3 possible settings.

    If the setting is "multispecies" then this will combine the mouse and human reads together.

    If the setting is just
    "human" then it will combine only the human reads together. Use any string as the argument to path_to_mouse_read_count.

    If the setting is just "mouse" then it will combine the mouse reads together. Use any string then as the argument to
    path_to_human_read_count.'''
    adata_metadata = adata.obs

    # if setting is "multispecies", then perform both
    # if just K562, then perform only human

    if setting == "multispecies":
        # read in the number of human reads per barcode
        n_human_reads_per_barcode = (pd.read_csv(path_to_human_read_count,
                                      header=None, names = ["n_human_reads", "barcode"],
                                      delim_whitespace=True))
        # read in the number of mouse reads per barcode
        n_mouse_reads_per_barcode = (pd.read_csv(path_to_mouse_read_count,
                                      header=None, names = ["n_mouse_reads", "barcode"],
                                      delim_whitespace=True))

        # sequentially joins these two dfs with the adata.obs
        # this uses an outer join since a barcode may or may not have a mouse or human read. The outer join returns NaN by default,
        # but using .fillna() we will convert these values to 0
        intermediate_df = adata_metadata.reset_index().merge(n_human_reads_per_barcode, on = "barcode", how = "outer")
        intermediate_df['n_human_reads'].fillna(0, inplace = True)
        final_df = intermediate_df.merge(n_mouse_reads_per_barcode, on = "barcode", how = "outer")
        final_df['n_mouse_reads'].fillna(0, inplace = True)

    elif setting == "human":
        # read in the number of human reads per barcode
        n_human_reads_per_barcode = (pd.read_csv(path_to_human_read_count,
                                      header=None, names = ["n_human_reads", "barcode"],
                                      delim_whitespace=True))
        # sequentially joins these two dfs with the adata.obs
        # this uses an outer join since a barcode may or may not have a mouse or human read. The outer join returns NaN by default,
        # but using .fillna() we will convert these values to 0
        final_df = adata_metadata.reset_index().merge(n_human_reads_per_barcode, on = "barcode", how = "outer")
        final_df['n_human_reads'].fillna(0, inplace = True)

    elif setting == "mouse":
        # read in the number of human reads per barcode
        n_mouse_reads_per_barcode = (pd.read_csv(path_to_mouse_read_count,
                                      header=None, names = ["n_mouse_reads", "barcode"],
                                      delim_whitespace=True))
        # sequentially joins these two dfs with the adata.obs
        # this uses an outer join since a barcode may or may not have a mouse or human read. The outer join returns NaN by default,
        # but using .fillna() we will convert these values to 0
        final_df = adata_metadata.reset_index().merge(n_mouse_reads_per_barcode, on = "barcode", how = "outer")
        final_df['n_mouse_reads'].fillna(0, inplace = True)

    # keep only those in the original adata file
    filtered_final_df = final_df[final_df.barcode.isin(adata.obs.index)]

    # resets the index to be the barcode and adds it back to the adata
    filtered_final_df.index = filtered_final_df.barcode
    filtered_final_df = filtered_final_df.drop(columns = 'barcode')

    adata.obs = filtered_final_df

    # return the updated adata
    return(adata)

def knee_plot_generator(umi_totals, title=None, top_n=10):
    '''Determines the inflection points in the knee plot; specify top_n for the number of inflection points to visualize'''

    sorted_UMIs = np.sort(umi_totals)[::-1] # sort the UMI vector
    ranks = np.arange(1, len(sorted_UMIs) + 1) # store the ranks

    # compute the log of both
    log_umi = np.log10(sorted_UMIs + 1) # add a pseudocount
    log_rank = np.log10(ranks)

    # for the smooth spline, fit only for barcodes with at least 10 UMIs, since the function is discontinuous for lower UMIs
    # log10(10) = 1, so this will be the filter threshold
    filtered_log_umi = log_umi[log_umi > 1]
    filtered_log_rank = log_rank[log_umi > 1]

    # Fit a smoothing spline to the data
    spline = UnivariateSpline(filtered_log_rank, filtered_log_umi, s=1)

    # Generate a fine grid for the x values
    x_fine = np.linspace(filtered_log_rank.min(), filtered_log_rank.max(), 1000)

    # Compute the smoothed y values
    y_smooth = spline(x_fine)

    # Compute the first and second derivatives
    y_prime = spline.derivative()(x_fine)
    y_double_prime = spline.derivative(n=2)(x_fine)

    # Find points where the second derivative changes sign (inflection points)
    inflection_points = np.where(np.diff(np.sign(y_double_prime)))[0]

    # Calculate magnitudes of the second derivative at inflection points
    inflection_magnitudes = np.abs(y_double_prime[inflection_points])

    # Sort inflection points by magnitude of the second derivative
    sorted_indices = np.argsort(-inflection_magnitudes)  # Negate to sort in descending order
    sorted_inflection_points = inflection_points[sorted_indices]

    # select the top n points with the greatest rate of change
    top_inflection_points = sorted_inflection_points[:top_n]

    # create the plot
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(log_rank, log_umi, 'bo', label='Original Data')
    ax.plot(x_fine, y_smooth, 'r-', label='Smoothed Curve')
    ax.plot(x_fine[inflection_points], y_smooth[inflection_points], 'mo', label='Inflection Points', ms = 10)
    ax.plot(x_fine[top_inflection_points], y_smooth[top_inflection_points], 'yo', label='Top Rate of Change', ms = 10)  # Increase size here
    ax.set_xlabel('log10(rank)')
    ax.set_ylabel('log10(UMI)')
    if title:
        ax.set_title(title)
    ax.legend()

    # print top inflection points with the greatest rate of change
    for point in top_inflection_points:
        print(f"Inflection point at log10(rank)={x_fine[point]}, log10(UMI)={y_smooth[point]}, Rate of Change={inflection_magnitudes[sorted_indices[np.where(sorted_inflection_points == point)][0]]}")

    # return the figure object
    return sorted_UMIs, fig

def mouse_human_UMI_and_gene_counter(adata):
    '''Input is an adata object. The adata should have adata.var.index values that are the gene symbols starting with "GRCh38" corresponding
    to reads for the human genome and "mm10" corresponding to the mouse genome. This script will add additional metadata fields with
    the number of mouse and human UMIs and genes detected.'''

    # identify the names of the human and mouse genes
    human_genes = adata.var.index[adata.var.index.str.startswith('GRCh38')]
    mouse_genes = adata.var.index[adata.var.index.str.startswith('mm10')]

    # determine the number of human UMIs and genes detected for each barcode
    human_only_adata = adata[:, adata.var.index.isin(human_genes)]
    number_of_human_UMIs_per_barcode = human_only_adata.X.sum(axis = 1)
    number_of_human_genes_per_barcode = (human_only_adata.X > 0).sum(axis = 1)

    # determine the number of mouse UMIs and genes detected for each barcode
    mouse_only_adata = adata[:, adata.var.index.isin(mouse_genes)]
    number_of_mouse_UMIs_per_barcode = mouse_only_adata.X.sum(axis = 1)
    number_of_mouse_genes_per_barcode = (mouse_only_adata.X > 0).sum(axis = 1)

    # add these to the metadata
    adata.obs['number_of_mouse_UMIs'] = number_of_mouse_UMIs_per_barcode
    adata.obs['number_of_mouse_genes'] = number_of_mouse_genes_per_barcode
    adata.obs['number_of_human_UMIs'] = number_of_human_UMIs_per_barcode
    adata.obs['number_of_human_genes'] = number_of_human_genes_per_barcode

    # add the total number of UMIs, and the proportions belonging to mouse and human
    adata.obs['total_UMI'] = number_of_mouse_UMIs_per_barcode + number_of_human_UMIs_per_barcode
    adata.obs['prop_human'] = (adata.obs['number_of_human_UMIs']) / adata.obs['total_UMI']
    adata.obs['prop_mouse'] = (adata.obs['number_of_mouse_UMIs']) / adata.obs['total_UMI']

    return(adata)

def fetch_estimated_num_cells(UMI_sorted_path, threshold, title):
    '''Produce elbow plot and print out the number of cells with UMIs above the specified threshold'''
    umi_totals = np.loadtxt(UMI_sorted_path)

    num_UMIs = np.sum(umi_totals > threshold)

    print(f"Number of cells with UMIs above {threshold}: {num_UMIs}")
    GEX_UMIs, GEX_figure = knee_plot_generator(umi_totals, title = title, top_n=10)
    print(umi_totals)

    return([num_UMIs, GEX_UMIs, GEX_figure])

def cell_caller(adata, UMI_threshold):
    '''Uses a specified threshold to call cells. Recommended use is to use the threshold identified by a
    reasonable inflection point from the knee plot.'''

    # add a new metadata column based on the threshold
    adata.obs['cell_or_not'] = adata.obs['total_UMI'].apply(lambda x: 'cell' if x > UMI_threshold else 'non-cell')

    return(adata)

def species_assigner(adata, purity_threshold):
    '''Uses a specified purity threshold to call cells. Run this after cell caller. For the adata barcodes that are cells,
    it will assign it to a genome using adata.obs['prop_human'] or adata.obs['prop_mouse'].  '''

    # add a new metadata column based on the threshold
    adata.obs['likely_species'] = "non-cell"

    # assign based on the purity threshold set
    # assign all first as doublet, and then if they satisfy the purity threshold, then assign to a species
    adata.obs.loc[adata.obs['cell_or_not'] == "cell", 'likely_species'] = "cell_doublet"
    adata.obs.loc[(adata.obs['cell_or_not'] == "cell") & (adata.obs['prop_human'] >= purity_threshold), 'likely_species'] = "human"
    adata.obs.loc[(adata.obs['cell_or_not'] == "cell") & (adata.obs['prop_mouse'] >= purity_threshold), 'likely_species'] = "mouse"

    return(adata)

def add_library_complexity_info(adata, path_to_human_read_count, path_to_mouse_read_count, setting):
    ''' Given an adata, adds the number of human and mouse reads per barcode if supplied the path to these text files.
    There are 3 possible settings.

    If the setting is "multispecies" then this will combine the mouse and human reads together.

    If the setting is just
    "human" then it will combine only the human reads together. Use any string as the argument to path_to_mouse_read_count.

    If the setting is just "mouse" then it will combine the mouse reads together. Use any string then as the argument to
    path_to_human_read_count.'''
    adata_metadata = adata.obs

    # if setting is "multispecies", then perform both
    # if just K562, then perform only human

    if setting == "multispecies":
        # read in the number of human reads per barcode
        n_human_reads_per_barcode = (pd.read_csv(path_to_human_read_count,
                                      header=None, names = ["n_human_reads", "barcode"],
                                      delim_whitespace=True))
        # read in the number of mouse reads per barcode
        n_mouse_reads_per_barcode = (pd.read_csv(path_to_mouse_read_count,
                                      header=None, names = ["n_mouse_reads", "barcode"],
                                      delim_whitespace=True))

        # sequentially joins these two dfs with the adata.obs
        # this uses an outer join since a barcode may or may not have a mouse or human read. The outer join returns NaN by default,
        # but using .fillna() we will convert these values to 0
        intermediate_df = adata_metadata.reset_index().merge(n_human_reads_per_barcode, on = "barcode", how = "outer")
        intermediate_df['n_human_reads'].fillna(0, inplace = True)
        final_df = intermediate_df.merge(n_mouse_reads_per_barcode, on = "barcode", how = "outer")
        final_df['n_mouse_reads'].fillna(0, inplace = True)

    elif setting == "human":
        # read in the number of human reads per barcode
        n_human_reads_per_barcode = (pd.read_csv(path_to_human_read_count,
                                      header=None, names = ["n_human_reads", "barcode"],
                                      delim_whitespace=True))
        # sequentially joins these two dfs with the adata.obs
        # this uses an outer join since a barcode may or may not have a mouse or human read. The outer join returns NaN by default,
        # but using .fillna() we will convert these values to 0
        final_df = adata_metadata.reset_index().merge(n_human_reads_per_barcode, on = "barcode", how = "outer")
        final_df['n_human_reads'].fillna(0, inplace = True)

    elif setting == "mouse":
        # read in the number of human reads per barcode
        n_mouse_reads_per_barcode = (pd.read_csv(path_to_mouse_read_count,
                                      header=None, names = ["n_mouse_reads", "barcode"],
                                      delim_whitespace=True))
        # sequentially joins these two dfs with the adata.obs
        # this uses an outer join since a barcode may or may not have a mouse or human read. The outer join returns NaN by default,
        # but using .fillna() we will convert these values to 0
        final_df = adata_metadata.reset_index().merge(n_mouse_reads_per_barcode, on = "barcode", how = "outer")
        final_df['n_mouse_reads'].fillna(0, inplace = True)

    # keep only those in the original adata file
    filtered_final_df = final_df[final_df.barcode.isin(adata.obs.index)]

    # resets the index to be the barcode and adds it back to the adata
    filtered_final_df.index = filtered_final_df.barcode
    filtered_final_df = filtered_final_df.drop(columns = 'barcode')

    adata.obs = filtered_final_df

    # return the updated adata
    return(adata)
