### Subsampling analysis

The scripts in these directory perform subsampling at raw FASTQ files to compare ATAC and RNA library complexity analysis (number of unique fragments or unique molecular identifiers (UMIs), respectively) as a function of sequencing depth.

#### Subsampling ATAC

This script is designed to work within the 10X Genomics read framework, but can be adapted to other technologies

```
usage: subsample_ATAC.py [-h] --r1 R1 --r2 R2 --r3 R3 [--i1 I1] [--barcode-start BARCODE_START] [--barcode-length BARCODE_LENGTH] [--barcode-revcomp]
                         [--target-reads TARGET_READS] [--whitelist WHITELIST] [--min-count MIN_COUNT] [--seed SEED] [--outdir OUTDIR] [--out-prefix OUT_PREFIX]
subsample_ATAC.py: error: the following arguments are required: --r1, --r2, --r3
```

Typically, R1 and R3 correspond to the paired end ATAC genomic insertions, while the I1 read corresponds to i7 read (see [here](https://www.10xgenomics.com/support/software/cell-ranger-atac/latest/analysis/inputs/specifying-input-fastq-files). R2 contains the R2 read in the first 8 nucleotides, while the last 16 nucleotides correspond to the reverse complement of the ATAC barcode. 

We can run this script on a demo set of FASTQ files that have already been subsampled to 500 reads per ATAC barcode. To further downsample this to 100 reads per cell, we can perform this:
```
python3 subsample_ATAC.py --r1 ATAC_subsampled_to_500_raw_reads/subsampled_to_500_R1.fastq.gz \
--r2 ATAC_subsampled_to_500_raw_reads/subsampled_to_500_R2.fastq.gz \
--r3 ATAC_subsampled_to_500_raw_reads/subsampled_to_500_R3.fastq.gz \
--i1 ATAC_subsampled_to_500_raw_reads/subsampled_to_500_I1.fastq.gz \
--barcode-start 8 --barcode-length 16 --barcode-revcomp --target-reads 100 \
--whitelist /home/william/cellranger-arc-2.0.2/lib/python/atac/barcodes/737K-arc-v1.txt \
--outdir subsampled_to_100_raw_reads --out-prefix subsampled_to_100
```
Note that the `--barcode-start 8` specifies that the ATAC barcode starts at the 9th nucleotide (0-indexed) for R2 and `--barcode-length 16` specifies that the barcode length is 16 nucleotides. `barcode-revcomp` specifies that it should be in the reverse complement to match with the `--whitelist` file.  

`--target-reads 100` specifies that the number of reads we are subsampling to is 100 reads. By default, the output will be in the same directory as the FASTQ files, but if `--outdir` is specified, it will be in a subdirectory of the FASTQ directory. The name of the output FASTQ files can be specified using `--out-prefix`. 

After performing this subsampling, we can then run `chromap` or another scATAC-seq genome aligner to produce a fragment file and identify the number of unique fragments per cell.

#### Subsampling RNA 

This script is designed to work within the 10X Genomics read framework, but can be adapted to other technologies:
```
usage: subsample_RNA.py [-h] --r1 R1 --r2 R2 --barcode-length BARCODE_LENGTH [--umi-length UMI_LENGTH] [--barcode-first] [--target-reads TARGET_READS]
                        [--whitelist WHITELIST] [--min-count MIN_COUNT] [--seed SEED] [--outdir OUTDIR] [--out-prefix OUT_PREFIX]
subsample_RNA.py: error: the following arguments are required: --r1, --r2, --barcode-length
```

Typically R1 corresponds to the cell barcode and UMI. R2 corresponds to the genomic sequence. We have provided the following example to further downsample raw scRNA-seq reads that we downsampled to 300 reads. To further downsample to 100 reads, run: 
```
nohup python3 subsample_RNA.py --r1 RNA_subsampled_to_300_raw_reads/subsampled_to_300_R1.fastq.gz  --r2  RNA_subsampled_to_300_raw_reads/subsampled_to_300_R2.fastq.gz --barcode-length 16 --umi-length 12 --barcode-first --target-reads 100 --whitelist /home/william/cellranger-arc-2.0.2/lib/python/cellranger/barcodes/737K-arc-v1.txt  --outdir subsampled_to_100_raw_reads --out-prefix subsampled_to_100 &
```

Note that how the R1 encodes the CB+UMI can be tailored using `--barcode-length`, `--umi-length` and `--barcode-first` (if `TRUE`, then assumes the cell barcode is before the UMI).
