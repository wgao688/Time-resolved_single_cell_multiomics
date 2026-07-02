## Drop-seq in situ SLAM analysis

### Re-analyze the Drop-seq results for these directories to generate manuscript figures

This includes three different experiment:
- Testing in situ vs. on beads conversion
- Testing in situ conversion solvents, temperature, and reaction time
- Further testing in situ conversion % DMSO and temperature

### STEP 1: Examine in situ SLAM vs. on-beads conversion:

Steps 1-3 will use the scripts in `adata_scripts.py`
```
- 01A_load_Dropseq_run_1.ipynb
- 01B_Dropseq_run1_plots_in_R.ipynb
```

### STEP 2: Examine in situ SLAM optimizations of solvents, temperature, and reaction time
```
- 02A_load_Dropseq_run_2.ipynb
- 02B_Dropseq_run1_plots_in_R.ipynb
```

### STEP 3: Examine in situ SLAM optimization by reducing temperature and %DMSO
```
- 03A_load_Dropseq_run_2.ipynb
- 03B_Dropseq_run1_plots_in_R.ipynb
```

### STEP 4: Combine all adata together; produce overall figure comparing library complexities and T>C conversion rates
```
- 04A_combine_adata.ipynb
- 04B_create_Dropseq_figures.ipynb
```
