### Custom scripts

- `dynast_scripts`: Scripts for running dynast, the scRNA-seq workflow for time-resolved (4sU-based) analysis. This will identify which reads contain a T>C substitution when mapping back to the reference genome, meaning that these transcripts are likely newly-synthesized transcripts. 
- `subsampling_scripts`: Scripts for subsampling raw FASTQ files for library complexity analysis (RNA and ATAC). This script is used throughout the benchmarking analyses to identify the library complexity differences across different technologies and in situ SLAM chemistries. Importantly, this performs subsampling of raw counts to account for differences in the mapping rates of different platforms. 
