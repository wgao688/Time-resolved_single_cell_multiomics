import scanpy as sc
import numpy as np
import matplotlib.pyplot as plt
import os
import pandas as pd
from collections import Counter

def add_metadata(adata):
    # mitochondrial genes, "MT-" for human, "Mt-" for mouse
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    # ribosomal genes
    adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
    # hemoglobin genes
    adata.var["hb"] = adata.var_names.str.contains("^HB[^(P)]")

    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"], inplace=True, log1p=True)
    return adata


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
    filtered_final_df = final_df[final_df.barcode.isin(adata.obs.index)].copy()

    # resets the index to be the barcode and adds it back to the adata
    filtered_final_df.index = filtered_final_df.barcode
    filtered_final_df = filtered_final_df.drop(columns = 'barcode')

    adata.obs = filtered_final_df

    # return the updated adata
    return(adata)
