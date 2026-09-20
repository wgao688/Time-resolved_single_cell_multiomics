### Integration of both Village A replicates (rep 1 + rep 2)


### STEP 1: Combine all adata together
- rep 1+2 scNT-seq3 is 4sU labeled + in situ SLAM
- rep 1 is  scMultiome NT-seq; rep 2 is standard 10X Multiome

### STEP 2: Run scVI integration
- Run `02A_perform_scvi.py` on Google Colab GPU. This takes about 4 hours with a H100 GPU

### STEP 3: Annotate cell types. 

Annotate cell types after integration.
```
- 03A_annotate_post_scVI.ipynb
```

Add back the dynast computed labeled/unlabeled layers for the datasets that were 4sU-labeled
```
- 03B_add_back_layers_for_labeled_adata.ipynb
```

Filter to iPSC-to-CM trajectory and rerun scVI integration
```
- 03C_perform_iPSC_CM_scvi_on_GPU.ipynb 
```

### STEP 4: Produce figures and rename cell type annotation

- Use `04A_produce_summary_figures.ipynb` to generate plots
- Use `04B_rename_cell_type.ipynb` to change `non_CM` to `Fibroblast` for clarity.

Then, continue with the trajectory analysis in `pseudotime_analysis/`
