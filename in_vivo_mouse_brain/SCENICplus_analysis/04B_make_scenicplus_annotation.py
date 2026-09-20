import gzip
import re
import pandas as pd
import numpy as np

input_dir = "genome_resources/mm10/"

gtf_path = input_dir + "gencode.vM25.annotation.gtf.gz"
chromsizes_path = input_dir + "mm10.chrom.sizes.raw"

columns = [
    "Chromosome", "Source", "Feature", "Start", "End",
    "Score", "Strand", "Frame", "Attributes"
]

gtf = pd.read_csv(
    gtf_path, sep="\t", comment="#",
    names=columns, compression="gzip"
)

# BioMart returns transcript-level annotations
gtf = gtf[gtf["Feature"].eq("transcript")].copy()

def attribute(key):
    return gtf["Attributes"].str.extract(
        rf'(?:^|;\s*){key} "([^"]+)"',
        expand=False
    )

gtf["Gene"] = attribute("gene_name")
gtf["Gene_ID"] = attribute("gene_id")
gtf["Transcript_type"] = attribute("transcript_type")
gtf["Transcript_type"] = gtf["Transcript_type"].fillna(attribute("gene_type"))
gtf["Gene"] = gtf["Gene"].fillna(gtf["Gene_ID"])

# Match the SCENIC+ BioMart downloader
gtf = gtf[gtf["Transcript_type"].eq("protein_coding")].copy()

# Convert GTF 1-based inclusive coordinates to 0-based half-open
gtf["Start"] = gtf["Start"].astype(int) - 1
gtf["End"] = gtf["End"].astype(int)
gtf["Transcription_Start_Site"] = np.where(
    gtf["Strand"].eq("+"),
    gtf["Start"],
    gtf["End"] - 1
)

annotation = gtf[[
    "Chromosome", "Start", "End", "Strand",
    "Gene", "Transcription_Start_Site", "Transcript_type"
]].dropna(subset=["Gene"]).drop_duplicates()

chromsizes = pd.read_csv(
    chromsizes_path, sep="\t", header=None,
    names=["Chromosome", "End"]
)
chromsizes.insert(1, "Start", 0)

# Keep chromosomes represented in the downloaded annotation
chromosomes = set(annotation["Chromosome"])
chromsizes = chromsizes[chromsizes["Chromosome"].isin(chromosomes)].copy()

annotation.to_csv(input_dir + "genome_annotation.tsv", sep="\t", index=False)
chromsizes.to_csv(input_dir + "chromsizes.tsv", sep="\t", index=False)

print(f"Annotation: {len(annotation):,} transcripts")
print(f"Genes: {annotation['Gene'].nunique():,}")
print(f"Chromosomes: {chromsizes['Chromosome'].tolist()}")
print(annotation.head())
