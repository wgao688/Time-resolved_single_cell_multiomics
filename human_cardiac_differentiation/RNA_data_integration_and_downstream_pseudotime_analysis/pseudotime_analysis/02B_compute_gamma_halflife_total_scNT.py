"""Compute 100-bin smoothed scNT gamma, half-life, new-RNA, and total-RNA trajectories."""

import gc
import os
import time

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.ndimage import gaussian_filter1d

N_BINS = 100
SMOOTH_SIGMA = 5.0
SMOOTH_MODE = "reflect"
SMOOTH_TRUNCATE = 4.0


def as_float_csr(matrix):
    """Convert a matrix to float32 CSR without discarding missing-value information."""
    return sparse.csr_matrix(matrix, dtype=np.float32)


def clean_count_matrix(matrix):
    """Convert a count matrix to finite, nonnegative float32 CSR format."""
    matrix = as_float_csr(matrix)
    matrix.data = np.nan_to_num(matrix.data, nan=0.0, posinf=0.0, neginf=0.0)
    np.maximum(matrix.data, 0, out=matrix.data)
    matrix.eliminate_zeros()
    return matrix


def make_bin_membership_matrix(pseudotime, n_bins=N_BINS):
    """Create a sparse bin-by-cell matrix on exactly n_bins points from 0 to 1."""
    pseudotime = np.asarray(pseudotime, dtype=float)
    pt_min, pt_max = pseudotime.min(), pseudotime.max()
    if pt_min == pt_max:
        raise ValueError("Pseudotime contains only one unique value")

    pseudotime = (pseudotime - pt_min) / (pt_max - pt_min)
    bin_centers = np.linspace(0.0, 1.0, n_bins)
    bin_ids = np.rint(pseudotime * (n_bins - 1)).astype(int)
    bin_counts = np.bincount(bin_ids, minlength=n_bins)
    membership = sparse.csr_matrix(
        (np.ones(len(bin_ids), dtype=np.float32),
         (bin_ids, np.arange(len(bin_ids)))),
        shape=(n_bins, len(bin_ids)),
    )
    return membership, bin_centers, bin_counts


def smooth_binned_matrix(matrix, membership, bin_counts, smooth_sigma=SMOOTH_SIGMA,
                         clip_nonnegative=True):
    """Gaussian kernel regression across bins, weighted by valid cell support."""
    matrix = as_float_csr(matrix)
    invalid_data = ~np.isfinite(matrix.data)

    if invalid_data.any():
        invalid = matrix.copy()
        invalid.data = invalid_data.astype(np.float32)
        invalid.eliminate_zeros()
        matrix = matrix.copy()
        matrix.data[invalid_data] = 0.0
        invalid_counts = (membership @ invalid).toarray()
    else:
        invalid_counts = 0.0

    sums = membership @ matrix
    sums = (sums.toarray() if sparse.issparse(sums) else np.asarray(sums)).astype(np.float32)
    denominators = bin_counts[:, None] - invalid_counts
    smooth_sums = gaussian_filter1d(sums, smooth_sigma, axis=0, mode=SMOOTH_MODE,
                                    truncate=SMOOTH_TRUNCATE)
    smooth_den = gaussian_filter1d(denominators.astype(np.float32), smooth_sigma,
                                   axis=0, mode=SMOOTH_MODE, truncate=SMOOTH_TRUNCATE)
    binned = np.divide(smooth_sums, smooth_den,
                       out=np.full(sums.shape, np.nan, dtype=np.float32),
                       where=smooth_den > 1e-8)
    if clip_nonnegative:
        np.maximum(binned, 0, out=binned)
    return binned


def compute_gamma_halflife_new_total(
    adata,
    pseudotime_key="palantir_pseudotime",
    gamma_layer="meta_gamma",
    halflife_layer="meta_halflife",
    new_layer="meta_new",
    total_layer="meta_total",
    frac_threshold=0.005,
    n_bins=N_BINS,
    smooth_sigma=SMOOTH_SIGMA,
    normalize_rna=True,
):
    """Return four smoothed scNT trajectories with exactly n_bins rows."""
    required = {gamma_layer, halflife_layer, new_layer, total_layer}
    missing = required.difference(adata.layers.keys())
    if missing:
        raise KeyError(f"Missing required layers: {sorted(missing)}")
    if pseudotime_key not in adata.obs:
        raise KeyError(f"{pseudotime_key!r} is missing from adata.obs")

    pseudotime = pd.to_numeric(adata.obs[pseudotime_key], errors="coerce").to_numpy()
    valid_cells = np.isfinite(pseudotime)
    if not valid_cells.any():
        raise ValueError("No cells have finite pseudotime values")
    pseudotime = pseudotime[valid_cells]
    print(f"Using {valid_cells.sum():,}/{adata.n_obs:,} cells with finite pseudotime", flush=True)

    gamma = as_float_csr(adata.layers[gamma_layer])[valid_cells]
    halflife = as_float_csr(adata.layers[halflife_layer])[valid_cells]
    new = clean_count_matrix(adata.layers[new_layer])[valid_cells]
    total = clean_count_matrix(adata.layers[total_layer])[valid_cells]

    expressed_fraction = np.asarray((total > 0).mean(axis=0)).ravel()
    gene_mask = expressed_fraction >= frac_threshold
    genes = adata.var_names[gene_mask]
    if len(genes) == 0:
        raise ValueError("No genes passed the expression-fraction threshold")

    gamma = gamma[:, gene_mask]
    halflife = halflife[:, gene_mask]
    new = new[:, gene_mask]
    total_filtered = total[:, gene_mask]
    print(
        f"Keeping {len(genes):,}/{adata.n_vars:,} genes expressed in at least "
        f"{frac_threshold * 100:g}% of cells",
        flush=True,
    )

    if normalize_rna:
        library_size = np.asarray(total.sum(axis=1)).ravel()
        scaling = np.divide(
            1e6, library_size,
            out=np.zeros_like(library_size, dtype=np.float32),
            where=library_size > 0,
        )
        scaling_matrix = sparse.diags(scaling, format="csr")
        new = scaling_matrix @ new
        total_filtered = scaling_matrix @ total_filtered

    membership, bin_centers, bin_counts = make_bin_membership_matrix(
        pseudotime, n_bins=n_bins
    )
    print(f"Using {n_bins} bins; {(bin_counts == 0).sum()} bins are empty", flush=True)

    outputs = {}
    matrices = {
        "gamma": gamma,
        "halflife": halflife,
        "new": new,
        "total": total_filtered,
    }
    for name, matrix in matrices.items():
        print(f"Processing {name}...", flush=True)
        values = smooth_binned_matrix(
            matrix,
            membership,
            bin_counts,
            smooth_sigma=smooth_sigma,
        )
        outputs[name] = pd.DataFrame(
            values,
            index=pd.Index(bin_centers, name="pseudotime"),
            columns=genes,
        )

    return outputs["gamma"], outputs["halflife"], outputs["new"], outputs["total"]


def main():
    start_time = time.time()
    adata = sc.read_h5ad("01D_scNT_CM_with_kinetics.h5ad")
    print(adata.shape, flush=True)
    print("Available layers:", list(adata.layers), flush=True)

    outdir = "scNT_smoothed_kinetics"
    os.makedirs(outdir, exist_ok=True)

    gamma_df, halflife_df, new_df, total_df = compute_gamma_halflife_new_total(
        adata,
        gamma_layer="meta_gamma",
        halflife_layer="meta_halflife",
        new_layer="meta_new",
        total_layer="meta_total",
        n_bins=N_BINS,
        smooth_sigma=SMOOTH_SIGMA,
        normalize_rna=True,
    )

    gamma_df.to_csv(os.path.join(outdir, "scNT_gamma_over_pseudotime.csv"))
    halflife_df.to_csv(os.path.join(outdir, "scNT_half_life_over_pseudotime.csv"))
    new_df.to_csv(os.path.join(outdir, "scNT_new_RNA_over_pseudotime.csv"))
    total_df.to_csv(os.path.join(outdir, "scNT_total_RNA_over_pseudotime.csv"))

    del adata, gamma_df, halflife_df, new_df, total_df
    gc.collect()
    print(f"Script finished in {time.time() - start_time:.1f} s!", flush=True)


if __name__ == "__main__":
    main()

