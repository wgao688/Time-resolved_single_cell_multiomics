library(Seurat)
library(Signac)
library(ggplot2)
library(GenomicRanges)
library(BSgenome.Mmusculus.UCSC.mm10)
library(harmony)

start_time <- Sys.time()

bins <- tileGenome(
  seqlengths = seqlengths(BSgenome.Mmusculus.UCSC.mm10),
  tilewidth = 5000,
  cut.last.tile.in.chrom = TRUE
)

fragpaths <- list(
  batch2_pool1 = "/mnt/data1/william/Multiome_NT_seq_project/260314_batch2_neur_25B/MultiomeNTseq/ATAC/Fastq/4sU/fragments.bed.gz"
)

fragobjs <- lapply(fragpaths, CreateFragmentObject)

objs <- list()

for (name in names(fragobjs)) {

  counts <- FeatureMatrix(
    fragments = fragobjs[[name]],
    features = bins

  )

  chrom_assay <- CreateChromatinAssay(
    counts = counts,
    fragments = fragobjs[[name]],
    genome = "mm10"

  )

  obj <- CreateSeuratObject(chrom_assay)
  obj$batch <- name
  objs[[name]] <- obj

}

# preprocess each object
objs <- lapply(objs, function(obj) {
  obj <- RunTFIDF(obj)
  obj <- FindTopFeatures(obj, min.cutoff = 'q0')
  obj <- RunSVD(obj)
  return(obj)
})

# merge into one object
combined <- merge(
  x = objs[[1]],
  y = objs[-1],
  add.cell.ids = names(objs)
)

saveRDS(combined, file = "01A_atac_combined.rds")

## run Harmony integration
#combined <- RunHarmony(
#  object = combined,
#  group.by.vars = "batch",
#  reduction = "lsi",
#  dims.use = 2:30
#)

#combined <- RunUMAP(
#  combined,
#  reduction = "harmony",
#  dims = 2:30
#)

#combined <- FindNeighbors(
#  combined,
#  reduction = "harmony",
#  dims = 2:30
#)

#combined <- FindClusters(combined)
#saveRDS(combined, file = "atac_combined.rds")

end_time <- Sys.time()
time_taken <- as.numeric(difftime(end_time, start_time, units = "hours"))
cat("Total time taken:", time_taken, "hours\n")

