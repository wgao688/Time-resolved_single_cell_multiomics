### STEP 1: Perform initial preprocessing using SnapATAC2

- `01_ATAC_preprocessing.ipynb`

### STEP 2: Transfer over the RNA-based annotations and then call peaks
```
- 02A_transfer_RNA_annotations.ipynb
- 02B_call_peaks.ipynb
- 02C_update_ATAC_object.ipynb
```

### STEP 3: Annotate the ATAC peaks and then extract promoters

Obtain a peak matrix of the promoters +/- 2kb.

```
- 03A_annotate_ATAC_peaks.ipynb
- 03B_examine_closest_peak_to_TSS_accessibility.ipynb
- 03C_extract_TSS_coordinates.ipynb
- 03D_intersect_chrom_peaks_with_TSS.ipynb
- 03E_expand_tss_range.ipynb
- 03F_extract_promoter_accessibility.ipynb
- 03H_examine_promoter_accessibility.ipynb
```

### STEP 4: Update the ATAC adata's metadata to make consistent with RNA

```
- 04_update_ATAC_obs_names.ipynb
```


### STEP 5: Export bigwig and bedgraph files 

Export bedgraphs after annotation for each cell type
```
nohup python3 export_bedgraph.py -a 04_updated_ATAC_adata.h5ad -g cell_type -o bedgraphs &
nohup python3 export_bigwig.py -i 04_updated_ATAC_adata.h5ad -c cell_type -o bigwigs &
```

Also, export for the broad cell types
```
nohup python3 export_bedgraph.py -a 04_updated_ATAC_adata.h5ad -g cell_type -o broad_cell_type_bedgraphs &
nohup python3 export_bigwig.py -i 04_updated_ATAC_adata.h5ad -c cell_type -o broad_cell_type_bigwigs &
```
