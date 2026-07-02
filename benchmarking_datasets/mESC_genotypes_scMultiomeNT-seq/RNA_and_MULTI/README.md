### Analysis steps

Before running these scripts, dynast should have been run on the GEX library, and R2 for the MULTI library ideally should be trimmed.

### STEP 1: Visualize the proportion of reads allocated to GEX and MULTI libraries

Do this using the outputs from seq-tk and then visualizing with `01_percentage_of_reads_per_sample.ipynb`

### STEP 2: Examine QC metrics before MULTI-seq demultiplexing

This will identify cell barcodes as those with >100 UMIs for ISeq.

```
- 02A_generate_knee_plots.ipynb
- 02B_RNA_QC_analyzer_before_demultiplexing.ipynb
- 02C_compare_SLAM_ctrl_transcriptome.ipynb
```

### STEP 3: MULTI-seq demultiplexing

Using the list of cell barcodes with >100 UMIs, this performs demultiplexing using the MULTI-seq DNA oligo barcodes. 

Do this for both the ctrl and SLAM separately. Note that there was only one MULTI-seq library for both SLAM, so the small number of barcode collisions between these two datasets cannot be resolved. 

```
- 03A_ctrl_run_MULTI-seq_workflow.ipynb
- 03B_SLAM_run_MULTI-seq_workflow.ipynb
```

### STEP 4: Additional RNA QC analysis

With the assignment of each cell barcode to its condition, we can proceed with RNA QC analysis, including metrics such as collision rate, library complexity, percentage of mitochondrial reads, and T to C conversion rate

```
- 04_RNA_QC_analysis_after_demultiplexing.ipynb
```

### STEP 5: Downstream analysis / harmonization
```
- 05_downstream_RNA_adata_analysis.ipynb
```

### STEP 6: DEG analysis
Use pseudobulks to perform DEG analysis to identify labeled transcript differences across genotypes.
```
- 06A_create_pseudobulks.ipynb
- 06B_run_DEG_analysis.ipynb
- 06C_new_RNA_DEG_intersection_analysis.ipynb
```
