# Converts scanpy anndata to Seurat object, transferring counts, normalized
# data, metadata, PCA (embeddings + loadings + stdev), and UMAP.
# Adapted from: https://www.youtube.com/watch?v=4zqMV1N96sY

# Load necessary libraries
library(reticulate)
library(Seurat)
library(argparse)

start_time <- Sys.time()

# Create a parser
parser <- ArgumentParser(description = 'Convert Scanpy AnnData to Seurat Object')

# Add arguments
parser$add_argument('-a', '--adata_path', required=TRUE, help='Path to the input .h5ad file')
parser$add_argument('-o', '--output_directory', required=TRUE, help='Directory to save the output files')
parser$add_argument('--counts_source', default='total',
                    help="Where raw counts live: a layers key (e.g. 'total'), 'raw', or 'X'. Default 'total'.")

# Parse the arguments
args <- parser$parse_args()

print("Reading in the .h5ad file in Python and converting it to the directory format for Read10X() in Seurat")

# Assign arguments to variables
adata_path <- args$adata_path
output_directory <- paste0(args$output_directory, "/")
counts_source <- args$counts_source

# Print the paths to confirm
cat("Using the following paths:\n")
cat("adata_path: ", adata_path, "\n")
cat("output_directory: ", output_directory, "\n")
cat("counts_source: ", counts_source, "\n")

# Use Python in R with reticulate
use_python("/home/william/anaconda3/envs/r-kernel/bin/python3")  # Modify if necessary

# Create the output directory if it doesn't exist
dir.create(output_directory, showWarnings = FALSE)

# Python code executed within R
py_run_string(sprintf("
import scanpy as sc
import numpy as np
from scipy import io
from scipy.sparse import csr_matrix, issparse
import os
import gzip
import shutil
import pandas as pd

adata_path = '%s'
output_directory = '%s'
counts_source = '%s'

# Read H5AD file using scanpy
adata = sc.read_h5ad(adata_path)
print(adata)

os.makedirs(output_directory, exist_ok=True)

def gzip_file(path):
    with open(path, 'rb') as f_in:
        with gzip.open(path + '.gz', 'wb') as f_out:
            shutil.copyfileobj(f_in, f_out)
    os.remove(path)

# ---- Resolve the raw count matrix (must be non-negative integers) ----
if counts_source == 'X':
    counts = adata.X
elif counts_source == 'raw':
    if adata.raw is None:
        raise ValueError('counts_source=raw but adata.raw is None')
    counts = adata.raw.X
else:
    if counts_source not in adata.layers.keys():
        raise ValueError('layer ' + counts_source + ' not found; available: ' + str(list(adata.layers.keys())))
    counts = adata.layers[counts_source]

counts = csr_matrix(counts)
# Cast to int so mmwrite emits an integer matrix that Read10X/readMM accepts
if np.allclose(counts.data, np.round(counts.data)):
    counts = counts.astype(np.int32)
print('counts min/max:', counts.min(), counts.max())

# ---- 10X triplet for the counts assay ----
with open(output_directory + 'barcodes.tsv', 'w') as f:
    for item in adata.obs_names:
        f.write(item + '\\n')

with open(output_directory + 'features.tsv', 'w') as f:
    for item in ['\\t'.join([x, x, 'Gene Expression']) for x in adata.var_names]:
        f.write(item + '\\n')

io.mmwrite(output_directory + 'matrix.mtx', counts.T)   # genes x cells

gzip_file(output_directory + 'barcodes.tsv')
gzip_file(output_directory + 'features.tsv')
gzip_file(output_directory + 'matrix.mtx')

# ---- Normalized / scaled .X exported separately as a dense csv ----
# (kept separate so it lands in the data/scale.data slot, not counts)
X = adata.X
X = X.toarray() if issparse(X) else np.asarray(X)
pd.DataFrame(X, index=adata.obs_names, columns=adata.var_names).to_csv(
    output_directory + 'X_data.csv')

# ---- obs metadata ----
adata.obs.to_csv(output_directory + 'metadata.csv')

# ---- var metadata (keeps SYMBOL, mean, std, etc.) ----
adata.var.to_csv(output_directory + 'var_metadata.csv')

# ---- PCA: embeddings, loadings, variance ----
if 'X_pca' in adata.obsm.keys():
    pd.DataFrame(adata.obsm['X_pca'], index=adata.obs_names).to_csv(
        output_directory + 'pca_embeddings.csv')
if 'PCs' in adata.varm.keys():
    pd.DataFrame(adata.varm['PCs'], index=adata.var_names).to_csv(
        output_directory + 'pca_loadings.csv')
if 'pca' in adata.uns.keys() and 'variance' in adata.uns['pca']:
    pd.DataFrame({'variance': adata.uns['pca']['variance'],
                  'variance_ratio': adata.uns['pca'].get('variance_ratio', [])}).to_csv(
        output_directory + 'pca_variance.csv', index=False)

# ---- UMAP embeddings ----
if 'X_umap' in adata.obsm.keys():
    pd.DataFrame(adata.obsm['X_umap'], index=adata.obs_names).to_csv(
        output_directory + 'umap_embeddings.csv')

# ---- Any other obsm (e.g. X_harmony) ----
for key in adata.obsm.keys():
    if key in ('X_pca', 'X_umap'):
        continue
    arr = np.asarray(adata.obsm[key])
    pd.DataFrame(arr, index=adata.obs_names).to_csv(
        output_directory + 'obsm_' + key + '.csv')

print('Python export complete')
", adata_path, output_directory, counts_source))

print("Now creating the Seurat object in R")

# ---- counts assay ----
object_counts <- Read10X(output_directory)

# ---- metadata ----
scanpy_metadata <- read.csv(file.path(output_directory, "metadata.csv"), row.names = 1)

# ---- build object ----
obj <- CreateSeuratObject(counts = object_counts, meta.data = scanpy_metadata)

# ---- normalized data into the data slot ----
x_file <- file.path(output_directory, "X_data.csv")
if (file.exists(x_file)) {
  x_data <- read.csv(x_file, row.names = 1, check.names = FALSE)
  x_mat <- t(as.matrix(x_data))                      # genes x cells
  x_mat <- x_mat[rownames(obj), colnames(obj)]       # align order
  obj <- SetAssayData(obj, layer = "data", new.data = x_mat)
}

# ---- var-level feature metadata ----
var_file <- file.path(output_directory, "var_metadata.csv")
if (file.exists(var_file)) {
  var_meta <- read.csv(var_file, row.names = 1, check.names = FALSE)
  var_meta <- var_meta[rownames(obj), , drop = FALSE]
  obj[["RNA"]] <- AddMetaData(obj[["RNA"]], metadata = var_meta)
}

# ---- helper to read an embeddings csv into a matrix ----
read_embeddings <- function(path, prefix) {
  df <- read.csv(path, row.names = 1, check.names = FALSE)
  m <- as.matrix(df)
  colnames(m) <- paste0(prefix, seq_len(ncol(m)))
  m
}

# ---- PCA DimReduc (embeddings + loadings + stdev) ----
pca_emb_file <- file.path(output_directory, "pca_embeddings.csv")
if (file.exists(pca_emb_file)) {
  pca_emb <- read_embeddings(pca_emb_file, "PC_")
  pca_emb <- pca_emb[colnames(obj), , drop = FALSE]

  loadings <- NULL
  pca_load_file <- file.path(output_directory, "pca_loadings.csv")
  if (file.exists(pca_load_file)) {
    loadings <- as.matrix(read.csv(pca_load_file, row.names = 1, check.names = FALSE))
    colnames(loadings) <- paste0("PC_", seq_len(ncol(loadings)))
    # keep only the PCs present in embeddings (handles dropped PC0 case)
    loadings <- loadings[, seq_len(ncol(pca_emb)), drop = FALSE]
    loadings <- loadings[intersect(rownames(loadings), rownames(obj)), , drop = FALSE]
  }

  stdev <- numeric(0)
  pca_var_file <- file.path(output_directory, "pca_variance.csv")
  if (file.exists(pca_var_file)) {
    pv <- read.csv(pca_var_file)
    stdev <- sqrt(pv$variance)[seq_len(ncol(pca_emb))]
  }

  obj[["pca"]] <- CreateDimReducObject(
    embeddings = pca_emb,
    loadings   = if (!is.null(loadings)) loadings else new(Class = "matrix"),
    stdev      = stdev,
    key        = "PC_",
    assay      = "RNA"
  )
}

# ---- UMAP DimReduc ----
umap_file <- file.path(output_directory, "umap_embeddings.csv")
if (file.exists(umap_file)) {
  umap_emb <- read_embeddings(umap_file, "UMAP_")
  umap_emb <- umap_emb[colnames(obj), , drop = FALSE]
  obj[["umap"]] <- CreateDimReducObject(
    embeddings = umap_emb, key = "UMAP_", global = TRUE, assay = "RNA"
  )
}

# ---- any extra obsm reductions (e.g. harmony) ----
extra <- list.files(output_directory, pattern = "^obsm_.*\\.csv$", full.names = TRUE)
for (f in extra) {
  red_name <- sub("^obsm_(.*)\\.csv$", "\\1", basename(f))
  red_name <- tolower(sub("^X_", "", red_name))
  key <- paste0(toupper(substr(red_name, 1, 1)), substr(red_name, 2, nchar(red_name)), "_")
  emb <- read_embeddings(f, key)
  emb <- emb[colnames(obj), , drop = FALSE]
  obj[[red_name]] <- CreateDimReducObject(embeddings = emb, key = key, assay = "RNA")
}

# Save the Seurat object
saveRDS(obj, file = paste0(output_directory, "seurat_object.rds"))

end_time = Sys.time()
execution_time <- as.numeric(difftime(end_time, start_time, units = "mins"))
cat("Execution time:", round(execution_time, 2), "minutes\n")
print("Script complete!")
