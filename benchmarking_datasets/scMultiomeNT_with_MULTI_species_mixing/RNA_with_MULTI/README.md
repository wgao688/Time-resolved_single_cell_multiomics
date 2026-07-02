### RNA+MULTI analysis for MEF-K562 species mixing experiment

### STEP 1: Get percentage of reads
```
- 01_percentage_of_reads_per_sample.ipynb
```

### STEP 2: Run RNA preprocessing and load into adata
```
- 02_filtered_RNA_QC_analyzer_before_demultiplexing.ipynb
```

### STEP 3: Run MULTI-seq

# optionally, we can perform trimming of the R2 to just the first 8 informative nucleotides

```
cutadapt -u -82 -o MULTI_R2.trimmed.fastq.gz <(zcat MULTI_R2.fastq.gz)
```

```
- 03_run_MULTI-seq_workflow.ipynb 
```

### STEP 4: Add demultiplexing results from MULTI-seq to RNA adata; compare the T>C rates to expected if MULTI-seq was successful
```
- 04A_RNA_QC_analysis_after_demultiplexing.ipynb
```

After this step, go to the ATAC directory and identify high quality ATAC barcodes.

In the ATAC directory, after step 2, we will obtain the high quality RNA and ATAC barcodes for further plotting in this directory.

### STEP 5: Produce plots of T>C conversions (perform after ATAC intersection)

```
- 05A_examine_correlation_with_barcodes_and_expression.ipynb
- 05B_plot_concordance_in_R.ipynb
```
