### Bulk ATAC analysis

Bulk ATAC-seq datasets in K562 cells, testing whether in situ SLAM (either performed before or after Tn5 reaction) is compatible with chromatin accessibility measurements. This uses the Diagenode Tn5 enzyme. 

### STEP 1: Perform demultiplexing of the FASTQ files. 

This has already been done, and the bulk ATAC-seq samples are available on GEO: 

```
- bulkATAC_batch1_ctrl_rep1
- bulkATAC_batch1_ctrl_rep2
- bulkATAC_batch1_SLAMfirst
- bulkATAC_batch1_Tn5first
- bulkATAC_batch2_ctrl_rep1
- bulkATAC_batch2_ctrl_rep2
- bulkATAC_batch2_SLAMfirst
- bulkATAC_batch2_Tn5first
```

Run steps 2-6 below for each sample in parallel. The scripts to run these steps in parallel are in the `ATAC_scripts/`.

### Step 2: Run FastQC and trim adapters
```
# run in parallel
mkdir -p fastqc_reports
ls *.fastq.gz | xargs -P 4 -I {} fastqc {} -o fastqc_reports/
```

- Then use, cutadapt to remove Nextera adaptors (for an example `sample_R1.fastq.gz`)
```
cutadapt -a CTGTCTCTTATACACATCT -A CTGTCTCTTATACACATCT -q 20,20 -m 20 -o sample_R1_trimmed.fastq.gz -p sample_R2_trimmed.fastq.gz sample_R1.fastq.gz sample_R2.fastq.gz
```

This is sent using `send_cutadapt.sh`.

### STEP 3: Run bowtie2 against human genome 

# run bowtie against the bowtie2 already prepared indices
```
bowtie2  --very-sensitive  -x <genomeIndexName>  -1 <name>_1.fastq.gz  -2 <name>_2.fastq.gz |  samtools view -u -  |  samtools sort -  >  <BAM>
```

The outputs are the initial BAM files.

### STEP 4: Remove PCR duplicates using picard
```
java -jar $PICARD_TOOLS_HOME/picard.jar MarkDuplicates I=<inBAM> O=<outBAM> M=dups.txt REMOVE_DUPLICATES=true
```

The outputs are deduplicated BAM files.

### STEP 5: Remove blacklist regions

For the PCR duplicate removed bam, then run remove the blacklist regions. We use the blacklist regions for hg38 here: https://github.com/Boyle-Lab/Blacklist/. Send this script in the directory with all of the deduplicated BAM files.
```
bash ATAC_scripts/send_remove_blacklist.sh
```

The outputs are the blacklist-removed BAMs.

### STEP 6: Run macs2 to call peaks

Run this sender script for macs2 in the directory with the blacklist-removed BAMs.
```
bash send_macs2.sh
```

Then, identify the peaks that are shared across all samples. 
```
# get the intersecting peaks
awk '$4==11 {print}' intersecting_peaks.bed > peaks_found_in_all_samples.bed

# convert bed to SAF format for featureCounts
awk 'BEGIN{OFS="\t"; print "GeneID","Chr","Start","End","Strand"} 
     {print NR,$1,$2,$3,"."}' peaks_found_in_all_samples.bed > peaks_found_in_all_samples.bed.saf
```

### STEP 7: Use featureCounts to obtain count matrix on the shared peaks

Run in the directory for the blacklist-removed BAM files. 
```
featureCounts -T 8 \
-a macs2_output/peaks_found_in_all_samples.bed.saf \
-p \
-F SAF \
-o FRiP_counts.txt \
*.bam
```

- This corresponds to the processed data that can be downloaded in GEO called `bulk_ATAC_count_matrix.txt`.

### STEP 8: Run DAR analysis

Use the script `Diagenode_DAR_analysis.ipynb` to run DESeq2 to examine differences in ATAC profiles across batches (1 vs 2), chemistry (SLAM-first vs. Tn5 first vs. ctrl). 
