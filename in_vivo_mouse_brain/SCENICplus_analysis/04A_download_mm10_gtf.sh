#!/bin/bash 

mkdir -p genome_resources/mm10
cd genome_resources/mm10

wget -O gencode.vM25.annotation.gtf.gz \
  https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.annotation.gtf.gz

wget -O mm10.chrom.sizes.raw \
  https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.chrom.sizes
