### Include the ATAC-seq data (cellranger-arc based) from Village A replicate 2


### STEP 1:
A: Load all the fragment files from both replicates using `01A_load_all_fragment_files.ipynb`
B: Perform filtering based on TSS enrichment score using `01B_filter_ATAC_adata.ipynb`. Then using the RNA modality to transfer cell type annotations. Also generate peak matrix by calling peaks using macs3.


### STEP 2: Perform clustering for RNA

### STEP 3: Filter ATAC and transfer cell type annotations

A: Filter cells to high-quality multimodal; transfer annotations from RNA modality.

B: Call peaks using macs3
```
nohup python3 03B_run_macs3.py &
```

C: Generate bigwig files
```
nohup python3 export_bigwig.py -a 03A_multiome_only_ATAC_adata.h5ad -g cell_type -o cell_type_bigwigs &
```

### STEP 4: Update cell type labels; also run peakVI in the subdirectory

- run peakVI in `peakVI_analysis/` directory, since this results in more continuous ATAC embedding
- run `04A_rename_cell_type.ipynb` to change the `non_CM` cell type to `Fibroblast` for clarity 
