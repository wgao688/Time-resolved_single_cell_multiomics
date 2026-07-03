### Process RNA and MULTI-seq results (after running dynast pipeline for RNA library)

### STEP 1: Load dynast results into scanpy

```
- 01_RNA_QC_analyzer.ipynb
```

### STEP 2: Examine RNA QC metrics, prior to MULTI-seq demultiplexing
```
- 02_non_demultiplexed_produce_QC_plots_in_R.ipynb
```

### STEP 3: Run MULTI-seq demultiplexing
```
- 03_run_MULTI-seq.ipynb
```

### STEP 4: Examine RNA QC metrics after demultiplexing
```
- 04_QC_plots_after_MULTI_assignments.ipynb
```

### STEP 5: Perform initial cell type annotation in scanpy, prior to running Seurat

```
- 05_cell_type_annotation.ipynb
```

Proceed to Seurat analysis in ATAC directory (`Seurat_Signac_integration/`)
