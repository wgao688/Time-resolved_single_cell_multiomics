### This is the new analysis directory for figure generation for the manuscript

### STEP 1: Load in the fragment files and perform initial filtering

Go from the count matrices to the likely cells based on tsse and nfrags. Also generate the adata file and corresponding metadata.
```
- 01A_K562_SnapATAC2_create_adata_and_QC_no_ConA.ipynb
- 01B_MEF_SnapATAC2_create_adata_and_QC_no_ConA.ipynb
- 01C_combined_MEF_K562_adata.ipynb
```

### STEP 2: Produce QC metric plots in R. 

Use R on the corresponding metadata to generate figures in ggplot2.
```
- 02_QC_plots_in_R.ipynb
```

### STEP 3-4: Doublet analysis and library complexity analysis in R 
Use the output from the Signac function to identify doublets and also compute library complexity

```
- 03_ATAC_doublet_analysis.ipynb
- 04_ATAC_library_complexity_analysis.ipynb
```
