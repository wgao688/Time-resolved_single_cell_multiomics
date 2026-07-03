## ATAC analysis

### STEP 1: Inspect QC (tsse vs. nfrags) using SnapATAC2
```
- 01_ATAC_QC_analyzer.ipynb
```

### STEP 2: Examine ATAC QC metrics visually. This is before integration with RNA, which contains the MULTI-seq label assignments
```
- 02A_produce_QC_plots_in_R.ipynb
- 02B_library_complexity_analysis.ipynb
```

### STEP 3: Load the fragment file into count matrices using SnapATAC2
```
- 03A_load_in_scanpy.ipynb
```

### Perform RNA-ATAC integration using Signac and Seurat

Do this in the subdirectory `Seurat_Signac_integration`
