### Dynast workflow

For more details, please see the [dynast tutorial](https://dynast-release.readthedocs.io), developed by Kyung Hoi (Joseph) Min. 

Briefly, the inputs for dynast are single-cell RNA-seq libraries. They should include R1 (cell barcode + UMI) and R2 (genomic read). 

- dynast align: R1 and R2 are the inputs to dynast align, which is a wrapper around STARSolo ([Kaminow et al. 2021](https://www.biorxiv.org/content/10.1101/2021.05.05.442755v1)) that has been adapted to allow for more permissive mapping due possible 4sU-induced T>C subsitutions.
- dynast consensus: After STARSolo generates a BAM file, this will examine the R1 to identify genomic inserts (from R2) that share both the same cell barcode and UMI, indicating that they come from the same transcript. These reads that are then merged together to construct a longer read. This helps to possibly identify a T>C conversion in this longer read.
- dynast count: This creates an anndata with several count matrix layers, including: `labeled_TC` (4sU labeled counts), `total` (all counts)
- dynast estimate: Using the observed T>C rate, we can further statistically model the counts using a binomial mixture model, where counts are generated under two states (new or old), in which new RNAs have a higher rate of T>C conversion (*p_c*) compared to old RNAs, which have the background rate (*p_e*). See dynast estimate in the dynast tutorial for more details. Overall, this has the effect of increasing the new counts above those in *dynast_count*. This is because not all newly-synthesized transcripts will have a T>C subsitution, since only ~1 in 40 Us will be substituted by 4sU at typical, non-cytotoxic doses of 4sU.  

This script `run_dynast_pipeline` performs all of the steps. It uses the custom script `extract_barcodes_with_more_than_specified_UMI.py` to identify barcodes with at least <n> UMIs after dynast align, to perform the downstream steps. This significantly expedites the consensus, count, and estimate steps. 

```
Usage: bash run_dynast_pipeline.sh -g <gtf file> -s <fastq sequence file> -u <fastq umi file> -i <STAR indices> -a <output directory> -t <technology> -r <UMI threshold for consensus step>

-g: GTF file is a GTF file with genomic annotations. We use the 10X Genomics GTF in genes/genes.gtf
-s: FASTQ file containing the genomic read -- corresponds to R2 in 10X Genomics datasets
-u: FASTQ file containing the cell barcode (CB) + UMI -- corresponds to R1 in 10X Genomics datasets
-i: STAR indices - this needs to be a special genome index build once per genome using [dynast ref](https://dynast-release.readthedocs.io/en/latest/pipeline_usage.html#building-the-star-index-with-ref).
-a: output directory
-t: need to specify whether the technology is 10X 3'v4, 10X 3'v4 OCM, or 10X Multiome - you will need to change the paths to the whitelists for each technology, as provided in the 10X cellranger and cellranger-arc installs. They are also provided in the `helpful_10X_files` directory in this repository.
-r: UMI threshold for the downstream steps beyond dynast count. Dynast count is typically the fastest step (due to the speed of STARSolo). The downstream steps involve examining the substitution rates (e.g., T>C induced by 4sU), so they are slower. Therefore, we typically use a cutoff of at least 300 UMIs for this step. You may also choose to run cellranger first to get an estimate of the number of cells and the median UMIs/cell, and then use a lower number for -r based on that.  
```
