# Converts a Seurat object to a scanpy object
# The arguments to this script are: 
# Rscript convert_Seurat_to_scanpy.R -s <Seurat_obj_path> -o <output_directory>

# Adapted from helpful video here: https://www.youtube.com/watch?v=tvcg27TDYQw

# Load necessary libraries

start_time = Sys.time()

library(reticulate)
library(Seurat)
library(argparse)
library(Matrix)

# Create a parser
parser <- ArgumentParser(description = 'Convert a Seurat object to a Scanpy object')

# Add arguments
parser$add_argument('-s', '--seurat_obj_path', required=TRUE, help='Path to the Seurat object (.rds)')
parser$add_argument('-o', '--output_directory', required=TRUE, help='Directory to save the output files')

# Parse the arguments
args <- parser$parse_args()

# Assign arguments to variables
obj_path <- args$seurat_obj_path
output_directory <- args$output_directory

# Print the paths to confirm
cat("Using the following paths:\n")
cat("Seurat object path: ", obj_path, "\n")
cat("Output directory: ", output_directory, "\n")

# Read the Seurat object
obj <- readRDS(obj_path)

# Join all of the RNA assay layers together and store the raw counts in count_matrix

# Join layers only if the RNA assay is an Assay5 (v5 with split layers)
if (inherits(obj[["RNA"]], "Assay5")) {
  obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
}

# Pull counts in a version-agnostic way
count_matrix <- GetAssayData(obj, assay = "RNA", layer = "counts")

#obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
count_matrix <- obj[["RNA"]]$counts

# Ensure count_matrix is in the correct format
if (!inherits(count_matrix, "Matrix")) {
  count_matrix <- as(count_matrix, "CsparseMatrix")
}

# Check if output directory exists
if (!dir.exists(output_directory)) {
  # If not, create directory
  dir.create(output_directory, recursive = TRUE)
  print(paste("Directory", output_directory, "created successfully."))
} else {
  print(paste("Directory", output_directory, "already exists."))
}

# Write the count matrix
writeMM(count_matrix, file.path(output_directory, "/matrix.mtx"))

# Write gene names, without row or column names
write.table(data.frame('gene'= rownames(count_matrix)), 
            file = file.path(output_directory, "/gene_names.csv"), 
            quote=FALSE, row.names=FALSE, col.names=FALSE)

# Write the metadata and extract the UMAP coordinates
metadata <- obj@meta.data

reduction_names <- names(obj@reductions)
cat("Reductions found:", paste(reduction_names, collapse = ", "), "\n")

for (rname in reduction_names) {
  emb <- Embeddings(obj, reduction = rname)   # cells x dims
  # name columns like "umap.harmony_1", "umap.harmony_2", ... ; "pca_1", etc.
  colnames(emb) <- paste0(rname, "_", seq_len(ncol(emb)))
  # align to metadata rows (cell order) and bind
  emb <- emb[rownames(metadata), , drop = FALSE]
  metadata <- cbind(metadata, emb)
}

obj@meta.data <- metadata

# Write the metadata
write.csv(metadata, file = file.path(output_directory, "/metadata.csv"), row.names = TRUE)

# Use Python in R with reticulate
use_python("/home/william/anaconda3/envs/r-kernel/bin/python3")  # Modify the path to your Python executable if necessary

# Run Python code
# Run Python code
py_run_string(sprintf("
import re
from collections import defaultdict
import numpy as np
import pandas as pd
import scanpy as sc
import anndata
from scipy import io

# Define the output directory
output_directory = '%s'

# Read in the sparse matrix and add it to a new AnnData object
X = io.mmread(output_directory + '/matrix.mtx')
adata = anndata.AnnData(X=X.transpose().tocsr())
print(adata)

# Load in the metadata
metadata = pd.read_csv(output_directory + '/metadata.csv', index_col=0)

# Load in the gene names
with open(output_directory + '/gene_names.csv', 'r') as f:
    gene_names = f.read().splitlines()

# Convert the indices from integers to strings (required by adata)
metadata.index = metadata.index.astype(str)
adata.obs = metadata
adata.var.index = gene_names

# --- Move all reduction embeddings from obs into obsm ---
# R wrote embedding columns named like 'umap.harmony_1', 'pca_2', ...
emb_cols = [c for c in adata.obs.columns if re.search(r'_\\d+$', c)]
groups = defaultdict(list)
for c in emb_cols:
    prefix = re.sub(r'_\\d+$', '', c)
    groups[prefix].append(c)

for prefix, cols in groups.items():
    cols = sorted(cols, key=lambda c: int(c.rsplit('_', 1)[1]))
    key = 'X_' + prefix.replace('.', '_')        # e.g. X_umap_harmony, X_pca
    adata.obsm[key] = adata.obs[cols].to_numpy()
    if 'umap' in prefix.lower():
        adata.obsm['X_umap'] = adata.obs[cols].to_numpy()   # standard alias
    adata.obs = adata.obs.drop(columns=cols)     # remove from obs once in obsm

print('Embeddings moved to obsm:', list(adata.obsm.keys()))

# Save the AnnData object
adata.write(output_directory + '/scanpy_from_Seurat.h5ad')
", output_directory))

end_time = Sys.time()
cat("Total runtime:", format(end_time - start_time), "\n")
