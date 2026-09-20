### Harmony integration of query and reference datasets

#### 1A: Combine all datasets together
- Use `01A_combine_all_datasets.ipynb`


### 1B: Run harmony integration and cell type annotation
- Use `01B_run_harmony_integration.ipynb` to perform harmony-based integration. 
- Annotate cell types using marker genes and reference dataset proportions per cluster.

### 1C: Retain only high-quality multimodal cells for scMultiome NT-seq
- Use `01C_filter_harmonized_adata_by_ATAC.ipynb` to filter out the cells for scMultiome NT-seq that don't have high quality ATAC

### 1D: Make adata obs names consistent
- Use `01D_revise_obs_names.ipynb`

### 1E: Plot the number of cells for each sample
- Use `01E_plot_counts_per_sample.ipynb`
