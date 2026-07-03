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

start_time <- Sys.time()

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
obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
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
metadata$UMAP_1 <- obj@reductions$umap@cell.embeddings[, 1]
metadata$UMAP_2 <- obj@reductions$umap@cell.embeddings[, 2]
obj@meta.data <- metadata

# Write the metadata
write.csv(metadata, file = file.path(output_directory, "/metadata.csv"), row.names = TRUE)

# Use Python in R with reticulate
use_python("/home/william/anaconda3/envs/r-kernel/bin/python3")  # Modify the path to your Python executable if necessary

# Run Python code
py_run_string(sprintf("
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
metadata.head()

# Load in the gene names
with open(output_directory + '/gene_names.csv', 'r') as f:
    gene_names = f.read().splitlines()

# Convert the indices from integers to strings (required by adata)
metadata.index = metadata.index.astype(str)

adata.obs = metadata
adata.var.index = gene_names

# Add UMAP coordinates to adata
adata.obsm['X_umap'] = np.vstack((adata.obs['UMAP_1'].to_numpy(), 
                                  adata.obs['UMAP_2'].to_numpy())).T

# Save the AnnData object
adata.write(output_directory + '/scanpy_from_Seurat.h5ad')
", output_directory))

end_time = Sys.time()
time_taken <- as.numeric(difftime(end_time, start_time, units = "hours"))
cat("Total time taken:", time_taken, "hours\n")
