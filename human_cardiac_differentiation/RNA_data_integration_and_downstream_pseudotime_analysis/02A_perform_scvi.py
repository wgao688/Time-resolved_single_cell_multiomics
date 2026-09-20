import scanpy as sc
import numpy as np
import pandas as pd
import os
from collections import Counter
import scvi
import time

start_time = time.time()

# load data
adata = sc.read_h5ad("01_combined_adata.h5ad")

# use the total counts for both 
adata.X = adata.layers['counts']

# setup for scVI
scvi.model.SCVI.setup_anndata(
    adata,
    layer='counts',
    #layer="total",
    batch_key="technology",
    continuous_covariate_keys=["log10_UMI",  "pct_counts_ribo", "pct_counts_mt"],
    categorical_covariate_keys=["day"]
)

# train the model
model = scvi.model.SCVI(adata)
model.train(max_epochs=500, early_stopping=True, early_stopping_patience=20, early_stopping_monitor="elbo_validation")

# get latent representation
adata.obsm["X_scVI"] = model.get_latent_representation()

# get scVI-corrected counts
denoised = model.get_normalized_expression(adata, library_size=1e4, transform_batch="scNT-seq3")
adata.layers["scvi_corrected"] = denoised.values

# neighbors + UMAP using scVI latent space
sc.pp.neighbors(adata, use_rep="X_scVI")
sc.tl.umap(adata)

sc.tl.leiden(adata, resolution=0.5, key_added="leiden_scVI", flavor="igraph", n_iterations=2)

sc.tl.rank_genes_groups(adata,
    groupby="leiden_scVI", method="wilcoxon",
    layer="counts"  # use counts for DE
)

# save results
adata.write("02_combined_scVI_adata.h5ad")

end_time = time.time()

elapsed_time = end_time - start_time
print(f"Script finished in {elapsed_time} s!", flush=True)
