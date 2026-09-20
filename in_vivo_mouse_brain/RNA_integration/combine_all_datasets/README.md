### Combine all datasets together to transfer the labels from reference to the other datasets

### STEP 1: Combine all adata together with relevant metadata, except for the reference
```
- 01_combine_all_new_RNA_adata.ipynb
```

After this, then convert scanpy object to seurat
```
nohup Rscript convert_scanpy_to_Seurat_v2.R -a 01_combined_adata.h5ad -o seurat_mtx &
```

### STEP 2: Perform mapping to reference

```
- Perform mapping 
```

Then convert back to scanpy for downstream analysis
```
```

### STEP 3:
