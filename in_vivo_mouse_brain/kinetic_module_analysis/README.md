### Perform chromatin + kinetics module analysis for P7 brain

### STEP 1: 

- Run RNAkinetoscope v2 on scNT-seq3 and scMultiome NT-seq datasets:
```
- 01A_scNT_cell_type_kinetoscope.ipynb
- 01B_MultiomeNT_cell_type_kinetoscope.ipynb
```

### STEP 2: Filtering to cell types with enough cells 

- Use threshold of 250 cells in both technologies --> 14 cell types using `02_filter_RNA_kinetics_across_cell_types.ipynb`

### STEP 3: Perform hierarchical clustering across four modalities (chromatin, synthesis, degradation, total RNA)

- Use `03_python_trimodal_clustering.ipynb` to interactively perform the clustering.