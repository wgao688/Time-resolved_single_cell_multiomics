"""Compute promoter accessibility in 100 smoothed pseudotime bins."""

import os
import time

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.ndimage import gaussian_filter1d
from tqdm.auto import tqdm

N_BINS = 100
SMOOTH_SIGMA = 5.0
SMOOTH_MODE = "reflect"
SMOOTH_TRUNCATE = 4.0


def compute_smoothed_promoter_accessibility(
    adata,
    layer="knn_layer_norm",
    pseudotime_key="palantir_pseudotime",
    frac_threshold=0.005,
    n_bins=N_BINS,
    smooth_sigma=SMOOTH_SIGMA,
    batch_size=5000,
):
    """Return a pseudotime-bin by promoter-feature matrix with n_bins rows."""
    if layer not in adata.layers:
        raise KeyError(f"{layer!r} is missing from adata.layers")
    if pseudotime_key not in adata.obs:
        raise KeyError(f"{pseudotime_key!r} is missing from adata.obs")

    pseudotime = pd.to_numeric(adata.obs[pseudotime_key], errors="coerce").to_numpy()
    valid_cells = np.isfinite(pseudotime)
    if not valid_cells.any():
        raise ValueError("No cells have finite pseudotime values")
    pseudotime = pseudotime[valid_cells]
    print(f"Using {valid_cells.sum():,}/{adata.n_obs:,} cells with finite pseudotime", flush=True)

    matrix = adata.layers[layer][valid_cells]
    detected = (matrix.getnnz(axis=0) if sparse.issparse(matrix)
                else np.count_nonzero(np.asarray(matrix) > 0, axis=0))
    keep = np.asarray(detected).ravel() / valid_cells.sum() >= frac_threshold
    feature_names = adata.var_names[keep]
    if len(feature_names) == 0:
        raise ValueError("No promoter features passed the detection threshold")
    print(f"Keeping {len(feature_names):,}/{adata.n_vars:,} promoter features", flush=True)

    pt_min, pt_max = pseudotime.min(), pseudotime.max()
    if pt_min == pt_max:
        raise ValueError("Pseudotime contains only one unique value")
    pseudotime = (pseudotime - pt_min) / (pt_max - pt_min)

    matrix = matrix[:, keep]
    if sparse.issparse(matrix):
        matrix = matrix.tocsr().astype(np.float32)
        matrix.data = np.nan_to_num(matrix.data, nan=0.0, posinf=0.0, neginf=0.0)
        np.maximum(matrix.data, 0, out=matrix.data)
        matrix.eliminate_zeros()
    else:
        matrix = np.nan_to_num(np.asarray(matrix, dtype=np.float32))
        np.maximum(matrix, 0, out=matrix)

    bin_centers = np.linspace(0.0, 1.0, n_bins)
    bin_ids = np.rint(pseudotime * (n_bins - 1)).astype(int)
    bin_counts = np.bincount(bin_ids, minlength=n_bins)
    membership = sparse.csr_matrix(
        (np.ones(len(bin_ids), dtype=np.float32),
         (bin_ids, np.arange(len(bin_ids)))),
        shape=(n_bins, len(bin_ids)),
    )
    print(f"Using {n_bins} bins; {(bin_counts == 0).sum()} bins are empty", flush=True)

    output = np.empty((n_bins, len(feature_names)), dtype=np.float32)
    for start in tqdm(range(0, len(feature_names), batch_size), desc="Smoothing promoters"):
        end = min(start + batch_size, len(feature_names))
        sums = membership @ matrix[:, start:end]
        sums = (sums.toarray() if sparse.issparse(sums) else np.asarray(sums)).astype(np.float32)
        smooth_sums = gaussian_filter1d(sums, smooth_sigma, axis=0, mode=SMOOTH_MODE,
                                        truncate=SMOOTH_TRUNCATE)
        smooth_counts = gaussian_filter1d(bin_counts[:, None].astype(np.float32), smooth_sigma,
                                          axis=0, mode=SMOOTH_MODE, truncate=SMOOTH_TRUNCATE)
        output[:, start:end] = np.divide(smooth_sums, smooth_counts,
                                         out=np.zeros_like(smooth_sums), where=smooth_counts > 1e-8)

    np.maximum(output, 0, out=output)
    return pd.DataFrame(
        output,
        index=pd.Index(bin_centers, name="pseudotime"),
        columns=feature_names,
    )


def main():
    start_time = time.time()
    adata = sc.read_h5ad("01G_promoter_peak_mat.h5ad")
    print(adata.shape, flush=True)

    chromatin_matrix = compute_smoothed_promoter_accessibility(
        adata,
        layer="knn_layer_norm",
        pseudotime_key="palantir_pseudotime",
        frac_threshold=0.005,
        n_bins=N_BINS,
        smooth_sigma=SMOOTH_SIGMA,
        batch_size=5000,
    )

    outdir = "Multiome_smoothed_kinetics"
    os.makedirs(outdir, exist_ok=True)
    output = os.path.join(
        outdir, "multiome_promoter_only_chromatin_over_pseudotime.csv"
    )
    chromatin_matrix.to_csv(output, float_format="%.6g")
    print(f"Saved {chromatin_matrix.shape} to {output}", flush=True)
    print(f"Elapsed time: {time.time() - start_time:.1f} seconds", flush=True)


if __name__ == "__main__":
    main()

