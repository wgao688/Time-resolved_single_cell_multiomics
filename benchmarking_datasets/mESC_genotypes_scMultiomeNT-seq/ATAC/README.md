### running HOMER (do on PMACS)

# build a background of ALL peaks tested in the DESeq2 run
# (export every unique peak coord from DAR_res to all_peaks.bed the same way)

```
findMotifsGenome.pl anticorr_Tet_DNMT.bed mm10 homer_anticorr_out/ \
    -size 200 \
    -bg all_peaks.bed \
    -mask \
    -p 8
```
