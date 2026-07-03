import argparse
import os
import scanpy as sc
import shutil 
import gzip

def parse_args():
    parser = argparse.ArgumentParser(description="Extract barcodes with >n UMIs from STARSolo output.")
    parser.add_argument("-i", "--input", required=True, help="Path to STARSolo output directory")
    parser.add_argument("-t", "--threshold", type=int, required=True, help="Minimum number of UMIs required")
    parser.add_argument("-o", "--output", help="Optional output file to write barcodes to")
    return parser.parse_args()

def gzip_if_needed(filepath):
    """Gzip a file if it's not already gzipped."""
    if not filepath.endswith(".gz"):
        gzipped_path = filepath + ".gz"
        with open(filepath, 'rb') as f_in:
            with gzip.open(gzipped_path, 'wb') as f_out:
                shutil.copyfileobj(f_in, f_out)
        os.remove(filepath)
        print(f"Gzipped: {filepath}")
        return gzipped_path
    return filepath

def ensure_gzipped_files(directory):
    """Ensure matrix.mtx, features.tsv, and barcodes.tsv are gzipped."""
    required_files = {
        "matrix.mtx": None,
        "features.tsv": None,  # STARSolo uses features.tsv (not genes.tsv)
        "barcodes.tsv": None
    }

    for filename in required_files:
        base_path = os.path.join(directory, filename)
        gz_path = base_path + ".gz"
        if os.path.exists(base_path):
            required_files[filename] = gzip_if_needed(base_path)
        elif os.path.exists(gz_path):
            required_files[filename] = gz_path
        else:
            raise FileNotFoundError(f"Missing file: {filename} or {filename}.gz in {directory}")

    return required_files

args = parse_args()

def load_starsolo(directory):
    """Load the STARSolo raw directory with Scanpy."""
    files = ensure_gzipped_files(directory)
    adata = sc.read_10x_mtx(directory, var_names="gene_ids", cache=True)
    print(adata)
    return adata

adata = load_starsolo(args.input)
adata.obs['num_UMI'] = adata.X.sum(axis = 1)

filtered_adata = adata[adata.obs.num_UMI >= args.threshold].copy()
barcodes = list(filtered_adata.obs_names)

print(adata)

if args.output:
    with open(args.output, "w") as f:
        for bc in barcodes:
            f.write(f"{bc}\n")
        print(f"Saved {len(barcodes)} barcodes to {args.output}")
else:
    for bc in barcodes:
        print(bc)
