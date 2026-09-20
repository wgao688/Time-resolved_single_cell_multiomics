# for SnapATAC2 object, export the peak adata to bigwig format using export_coverage()

import snapatac2 as snap
import scanpy as sc
import time
import argparse
import os

parser = argparse.ArgumentParser(description="Export coverage from AnnData to bigWig using snapATAC2.")
parser.add_argument("-a", "--adata", type=str, required=True, help="Path to the input .h5ad file")
parser.add_argument("-g", "--group", type=str, required=True, help="group_by metadata column")
parser.add_argument("-o", "--output", type=str, required=True, help="Path to output directory")

args = parser.parse_args()
start_time = time.time()

# get the most updated blacklist version for human genome
#blacklist_path="/mnt/data1/william/human_heart_project/Final_manuscript_analysis/human_genome/hg38-blacklist.v2.bed"

adata_path = args.adata
output_dir = args.output
condition = args.group

print(f"Loading AnnData file from: {args.adata}", flush=True)
adata = sc.read_h5ad(adata_path)

print("Exporting coverage to bigwigs...", flush=True)
os.makedirs(output_dir, exist_ok=True)

snap.ex.export_coverage(adata, 
        #blacklist=blacklist_path, 
        blacklist=None,
        compression=None, 
        groupby=condition, 
        output_format='bedgraph', 
        suffix='.bedGraph',
        out_dir=output_dir)

end_time = time.time()
elapsed_time = end_time - start_time
print(f"Elapsed time for bigwig script is {elapsed_time}", flush=True)
