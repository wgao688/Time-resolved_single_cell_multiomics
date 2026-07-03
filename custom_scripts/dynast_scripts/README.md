### Dynast workflow

For more details, please see the [dynast tutorial](https://dynast-release.readthedocs.io/en/latest/pipeline_usage.html#aligning-fastqs-with-align), developed by Kyung Hoi (Joseph) Min. 

Briefly, the inputs for dynast are single-cell RNA-seq libraries. They should include R1 (cell barcode + UMI) and R2 (genomic read). 

- dynast align: R1 and R2 are the inputs to dynast align, which is a wrapper around STARSolo ([Kaminow et al. 2021](https://www.biorxiv.org/content/10.1101/2021.05.05.442755v1)) that has been adapted to allow for more permissive mapping due possible 4sU-induced T>C subsitutions.
- dynast consensus: After STARSolo generates a BAM file, this will examine the R1 to identify genomic inserts (from R2) that share both the same cell barcode and UMI, indicating that they come from the same transcript. These reads that are then merged together to construct a longer read. This helps to possibly identify a T>C conversion in this longer read.
- dynast count: This creates an anndata with several count matrix layers, including: `labeled_TC` (4sU labeled counts), `total` (all counts)
- dynast estimate: Using the observed T>C rate, we can further statistically model the counts using a binomial mixture model, where counts are generated under two states (new or old), in which new RNAs have a higher rate of T>C conversion (*p_c*) compared to old RNAs, which have the background rate (*p_e*). See dynast estimate in the dynast tutorial for more details. Overall, this has the effect of increasing the new counts above those in *dynast_count*. This is because not all newly-synthesized transcripts will have a T>C subsitution, since only ~1 in 40 Us will be substituted by 4sU at typical, non-cytotoxic doses of 4sU.  
