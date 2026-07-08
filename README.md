<img width="468" height="13" alt="image" src="https://github.com/user-attachments/assets/46e42c5d-424d-4fc4-b796-fa7adf0c2cf6" />### Single-cell time-resolved transcriptomics and multiomics (scNT-seq3 and scMultiome NT-seq)

This is the Github repository for the manuscript **Time-resolved single-cell multimodal profiling reveal coordinated transcriptional and post-transcriptional regulatory dynamics**. 

These are the subdirectories with the computational analyses in the manuscript:

- `custom_scripts/`:  custom scripts for (1) running dynast on time-resolved (4sU-metabolically labeled) single-cell RNA-seq datasets, (2) subsampling raw reads to obtain RNA and ATAC library complexity
- `benchmarking_datasets`: analysis for scNT-seq3 and scMultiome NT-seq method optimization. Corresponds to Main Figures 1-2 and Supplemental Figures 1-6. Corresponding raw data in GEO is here: <INSERT>
- `neuronal_stimulation`: analysis for scNT-seq3 and scMultiome NT-seq datasets of *in vitro* mouse cortical neuronal stimulation with potassium chloride (KCl). Corresponds to Main Figure 3 and Supplemental Figure 7.
- `in_vivo_mouse_brain`: analysis for scNT-seq3 and scMultiome NT-seq datasets of *in vivo* mouse brain datasets. Corresponds to Main Figure 4 and Supplemental Figure 8. 
- `human_cardiac_differentiation`: analysis for scNT-seq3 and scMultiome NT-seq datasets for human induced pluripotent stem cell (hiPSC) to cardiomyocyte differentiation. Corresponds to Main Figure 5 and Supplemental Figure 9. 
- `helpful_10X_files`: includes whitelists for 10X Multiome, 10X 3'v4, and 10X 3'v4 on-chip multiplexing (OCM), as well as the ATAC-RNA barcode correspondence file.

Raw and processed data for this study can be downloaded in the Gene Expression Omnibus (GEO) at these accessions:
- Method development and benchmarking studies: [GSE337873](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE337873)
- Mouse neuronal stimulation and in vivo mouse brain: [GSE337738](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE337738)
- Human in vitro cardiac differentiation: [GSE337544](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE337544)
