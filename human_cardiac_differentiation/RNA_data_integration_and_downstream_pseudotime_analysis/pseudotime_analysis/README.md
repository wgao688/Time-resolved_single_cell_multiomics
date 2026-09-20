## Run pseudotime kinetics analysis

### STEP 1: Run palantir pseudotime and obtain kinetics for scMultiome NT-seq and scNT-seq3

- A: Run pseudotime analysis (without non-CM cells) using palantir with `01A_palantir_pseudotime_analysis_without_non_CM.ipynb`
- B: Add back the `labeled_TC` layer for all 4sU-labeled samples (all but 10X Multiome) using `01B_transfer_back_labeled_layers.ipynb`
- C: Run RNAkinetoscope to obtain synthesis (alpha) using scMultiome NT-seq data at meta-cell level. The script is `01C_Multiome_pseudotime_kinetoscope.ipynb`
- D: Run RNAkinetoscope to obtain degradation/half lives using scNT-seq3 data at meta-cell level. The script is `01D_scNT_pseudotime_kinetoscope.ipynb`
- E: Perform metacell aggregation for ATAC-seq of scMultiome NT-seq using `01E_smooth_chromatin_accessibility.ipynb`

### STEP 2: Compute smoothed kinetics

- A: Compute smoothed synthesis, new, and total RNA for scMultiome NT-seq using 
```
nohup python3 02A_compute_alpha_new_total_multiome.py & 
```

- B: Compute smoothed degradation, half-life, new RNA, and total RNA for scNT-seq3 
```
nohup python3 02B_compute_gamma_halflife_total_scNT.py & 
``` 

- C: Compute smoothed chromatin from scMultiome NT-seq for all 500 kb peaks using:
```
nohup python3 02C_compute_all_chromatin_over_pseudotime.py &
```

- D: Compute smoothed chromatin for the promoter (TSS +/- 2kb) peaks using: 
```
nohup python3 02D_compute_promoter_accessibility_over_pseudotime.py &  
```

### STEP 3: Hierarchically cluster along pseudotime

A: Also, derive alpha and gamma from the smoothed new and total RNA. Focus on regions with enough new and total RNA counts. 
```
- 03A_compute_smoothed_alpha_and_gamma.ipynb
```

B: Perform trimodal clustering, and focus on congenital heart disease (CHD) genes
```
- 03B_trimodal_clustering.ipynb
```
