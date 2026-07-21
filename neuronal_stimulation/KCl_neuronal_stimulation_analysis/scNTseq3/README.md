### scNT-seq3 initial processing

### STEP 1: Combine chunked dynast outputs

This combines the individual chunks of cells (1000 cells / chunk) for dynast, which was run in parallel for faster processing
```
- 01_combine_chunked_count_matrices.ipynb
```

### STEP 2: Load into scanpy and perform initial QC
```
- 02_RNA_QC_analyzer.ipynb
```

### STEP 3: Examine RNA QC metrics
```
- 03_produce_QC_plots_in_R.ipynb
```

### STEP 4: Perform initial scanpy-based annotation of cell types
```
- 04A_analyze_adata.ipynb
```

After this step, process the Multiome NT-seq datasets (RNA+ATAC), and integrate them together
