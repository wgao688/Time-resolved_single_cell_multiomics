## ATAC analysis

### STEP 1: Load fragment files into the SnapATAC2 for initial QC analysis
```
- 01_ATAC_QC_analyzer.ipynb 
```

### STEP 2: Produce QC plots before MULTI-seq demultiplexing

```
- 02A_produce_QC_plots_in_R.ipynb
- 02B_library_complexity_analysis.ipynb 
```

### STEP 3: Load into SnapATAC and annotate cell types
```
- 03A_ATAC_preprocessing.ipynb
- 03B_ATAC_cell_type_annotation.ipynb
```

### STEP 4: Run MULTI-seq demultiplexing for the high-quality ATAC barcodes for both pools
```
- 04A_pool1_run_MULTI-seq.ipynb
- 04B_pool2_run_MULTI-seq.ipynb 
```

Combine together with `04C_combine_MULTI_seq_results.ipynb`

### STEP 5: Identify corresponding RNA barcodes to the demultiplexing ATAC and generate multimodal embedding

```
- 05A_annotate_corresponding_RNA_barcodes.ipynb
- 05B_multimodal_embedding.ipynb
```

### STEP 6: Update ATAC adata

Perform this *after* the Seurat-based integration of the RNA modality for Multiome NT-seq and scNT-seq3, which is done in this directory `../integrative_analysis/Seurat_based_integration`

```
- 06_update_ATAC_after_Seurat.ipynb
```
