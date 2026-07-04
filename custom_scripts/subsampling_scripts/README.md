### Subsampling analysis

The scripts in these directory perform subsampling at raw FASTQ files to compare ATAC and RNA library complexity analysis (number of unique fragments or unique molecular identifiers (UMIs), respectively) as a function of sequencing depth.

- Subsampling ATAC

This script is designed to work within the 10X Genomics read framework, but can be adapted to other technologies

```
usage: subsample_ATAC.py [-h] --r1 R1 --r2 R2 --r3 R3 [--i1 I1] [--barcode-start BARCODE_START] [--barcode-length BARCODE_LENGTH] [--barcode-revcomp]
                         [--target-reads TARGET_READS] [--whitelist WHITELIST] [--min-count MIN_COUNT] [--seed SEED] [--outdir OUTDIR] [--out-prefix OUT_PREFIX]
subsample_ATAC.py: error: the following arguments are required: --r1, --r2, --r3
```

Typically, R1 and R3 correspond to the paired end ATAC genomic insertions, while the I1 read corresponds to i7 read (see [here](https://www.10xgenomics.com/support/software/cell-ranger-atac/latest/analysis/inputs/specifying-input-fastq-files). R2 contains the R2 read in the first 8 nucleotides, while the last 16 nucleotides correspond to the reverse complement of the ATAC barcode. 

We can run this script on a demo set of FASTQ files that have already been subsampled to 500 reads per ATAC barcode. To further downsample this to 100 reads per cell, we can perform
```
python3 subsample_ATAC.py --r1 test_ATAC_fastq/ctrl_R1.fastq.gz --r2 test_ATAC_fastq/ctrl_R2.fastq.gz --r3 test_ATAC_fastq/ctrl_R3.fastq.gz --i1 test_ATAC_fastq/ctrl_I1.fastq.gz --barcode-start 8 --barcode-length 16 --barcode-revcomp --target-reads 10000 --whitelist /home/william/cellranger-arc-2.0.2/lib/python/atac/barcodes/737K-arc-v1.txt --outdir subsampled_to_10K_raw_reads --out-prefix subsampled_to_10K > ctrl_subsample.log 2>&1 &
```

- Subsampling RNA 
