### Generate Signac and Seurat objects

### STEP 1: Perform RNA + ATAC integartion using Signac

Run Signac on the ATAC dataset
```
- 01A_run_Signac.R
- 01B_Signac_integration.ipynb
```

First, convert the RNA scanpy object to a Seurat compatible mtx directory and then run Seurat. This RNA adata has been filtered to the cells that are high quality in both ATAC and RNA components.
```
nohup Rscript convert_scanpy_to_Seurat.R -a ../05A_RNA_adata.h5ad -o seurat_mtx &
```

After converting scanpy to Seurat, run the Seurat analysis to get RNA seurat object.
```
- 01C_run_Seurat.ipynb
```

### STEP 2:
Perform integration of ATAC and RNA with `02_integrate_ATAC_with_RNA.ipynb`

### STEP 3: Convert back to scanpy
```
Rscript convert_Seurat_to_scanpy.R  -s 02_integrated_RNA_ATAC_seurat.rds -o seurat_to_scanpy_mtx
```

Then, perform downstream DEG analysis across the labeling timepoints. Also, examine the T>C conversion rates as a function of 4sU pulse time.
```
- 03A_load_back_in_scanpy
- 03B_run_pydeseq2.ipynb
- 03C_plot_4sU_conversion_rates.ipynb
```
