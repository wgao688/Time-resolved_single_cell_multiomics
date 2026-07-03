#!/bin/bash

# runs dynast pipeline
# for installation and more information about the workflow, see: https://dynast-release.readthedocs.io/en/latest/pipeline_usage.html
# the STAR index needs to have already been built using 'dynast ref' command
script_dir=/home/william/scripts/dynast_scripts
start_time=$(date +%s)

while getopts 'g:s:u:i:a:t:r:' OPTION; do

        case "$OPTION" in
                g) gtf_file=$OPTARG ;;
                s) fastq_seq_file=$OPTARG ;;
                u) fastq_umi_file=$OPTARG ;;
                i) star_index_directory=$OPTARG ;;
                a) align_directory=$OPTARG ;;
		t) technology=$OPTARG ;;
		m) method=$OPTARG ;;
		r) threshold=$OPTARG ;;
                ?) echo "Usage is $0 -g <gtf file> -s <fastq sequence file> -u <fastq umi file> -i <STAR indices> -a <output directory> -t <technology> -r <UMI threshold for consensus step>"
                   exit 1 ;;
                esac
done

# Check if all required arguments are provided
if [[ -z "$gtf_file" || -z "$fastq_seq_file" || -z "$fastq_umi_file" || -z "$star_index_directory" || -z "$align_directory" || -z "$technology" || -z "$threshold" ]]; then
    echo "Error: Missing required arguments."
    echo "Usage: bash $0 -g <gtf file> -s <fastq sequence file> -u <fastq umi file> -i <STAR indices> -a <output directory> -t <technology> -r <UMI threshold for consensus step>"
    exit 1
fi

# obtain the full paths using realpath
gtf_file=$(realpath "$gtf_file")
fastq_seq_file=$(realpath "$fastq_seq_file")
fastq_umi_file=$(realpath "$fastq_umi_file")
star_index_directory=$(realpath "$star_index_directory")
align_directory=$(realpath "$align_directory")

if [ ! -d $align_directory ]; then
	mkdir $align_directory
fi

cd $align_directory

tmp_dir="tmp/"
if [ -d $tmp_dir ]; then
	rm -rf $tmp_dir
fi

echo "Performing dynast align now..."
# align FASTQ to BAM
# the whitelist needs to be specified here (download these from 10X Genomics)
if [[ $technology == "Dropseq" ]]; then
        # run for dropseq dataset
        # does not use a whitelist
        dynast align -t 24 -i $star_index_directory --tmp $tmp_dir  -o . -x dropseq $fastq_seq_file $fastq_umi_file --strand forward --STAR-overrides '--soloFeatures Gene GeneFull --limitBAMsortRAM 60000000000 --outFilterMultimapNmax 1'
	#dynast align -t 24 -i $star_index_directory --tmp $tmp_dir  -o . -x dropseq $fastq_seq_file $fastq_umi_file --strand unstranded --STAR-overrides '--soloFeatures Gene GeneFull --limitBAMsortRAM 60000000000 --outFilterMultimapNmax 1'
elif [[ $technology == "tenx_RNA_3v2" ]]; then
        # run for 10X GEX dataset 3'v2
        whitelist="/home/william/cellranger-8.0.0/lib/python/cellranger/barcodes/737K-august-2016.txt"
        dynast align -t 24 -i $star_index_directory --tmp $tmp_dir -o . -x 10xv2 $fastq_seq_file $fastq_umi_file -w $whitelist --STAR-overrides '--soloFeatures Gene GeneFull --limitBAMsortRAM 60000000000 --outFilterMultimapNmax 1'
elif [[ $technology == "tenx_RNA_5v1" || $technology == "tenx_RNA_5v2" ]]; then
        whitelist="/home/william/cellranger-8.0.0/lib/python/cellranger/barcodes/737K-august-2016.txt"
        dynast align -t 24 --strand "reverse" -i $star_index_directory --tmp $tmp_dir -o . -x 10xv2 $fastq_seq_file $fastq_umi_file -w $whitelist --STAR-overrides '--soloFeatures Gene GeneFull --limitBAMsortRAM 60000000000 --outFilterMultimapNmax 1'
elif [[ $technology == "tenx_RNA_3v3" ]]; then
        # run for 10X GENX dataset 3'v3 
        whitelist="/home/william/cellranger-8.0.0/lib/python/cellranger/barcodes/3M-february-2018.txt"
        dynast align -t 24 -i $star_index_directory -o . --tmp $tmp_dir -x 10xv3 $fastq_seq_file $fastq_umi_file -w $whitelist --STAR-overrides '--soloFeatures Gene GeneFull --limitBAMsortRAM 60000000000 --outFilterMultimapNmax 1'
elif [[ $technology == "tenx_RNA_3v4" ]]; then
	 # run for 10X GENX dataset 3'v4
	whitelist="/home/william/cellranger-8.0.0/lib/python/cellranger/barcodes/3M-3pgex-may-2023.txt"
        dynast align -t 24 -i $star_index_directory -o . --tmp $tmp_dir -x 10xv3 $fastq_seq_file $fastq_umi_file -w $whitelist --STAR-overrides '--soloFeatures Gene GeneFull --limitBAMsortRAM 60000000000 --outFilterMultimapNmax 1'
elif [[ $technology == "tenx_RNA_3v4_OCM" ]]; then
         # run for 10X GENX dataset 3'v4 OCM
        whitelist="/mnt/data1/william/10X_genome_refs/3v4_OCM/all_OB_3M-3pgex_barcodes.txt"
        dynast align -t 24 -i $star_index_directory -o . --tmp $tmp_dir -x 10xv3 $fastq_seq_file $fastq_umi_file -w $whitelist --STAR-overrides '--soloFeatures Gene GeneFull --limitBAMsortRAM 60000000000 --outFilterMultimapNmax 1'
elif [[ $technology == "tenx_multiome" ]]; then
        # run for 10X multiome dataset
        # this changes the whitelist to match the 10X multiome kit
        whitelist="/home/william/cellranger-arc-2.0.2/lib/python/cellranger/barcodes/737K-arc-v1.txt"
        dynast align -t 24 -i $star_index_directory -o . --tmp $tmp_dir -x 10xv3 $fastq_seq_file $fastq_umi_file -w $whitelist --STAR-overrides '--soloFeatures Gene GeneFull --limitBAMsortRAM 60000000000 --outFilterMultimapNmax 1'
else
        echo "The technology was not recognized. It must be one of the following (exactly): Dropseq, tenx_RNA_3v2, tenx_RNA_5v1, tenx_RNA_5v2, tenx_RNA_3v3, tenx_RNA_3v4, tenx_RNA_3v4_OCM, or tenx_multiome"
        exit 1
fi

# identify the cell barcodes with greater than the number of UMIs specified (threshold)
echo "Extracting the cell barcodes from STARsolo that have >${threshold} counts..."
barcode_UMI_extractor_script=$script_dir/"extract_barcodes_with_more_than_specified_UMI.py"
cell_barcodes_file=cells_with_greater_than_${threshold}_UMIs.txt
python3 $barcode_UMI_extractor_script -i Solo.out/GeneFull/raw -t $threshold -o cells_with_greater_than_${threshold}_UMIs.txt

# create consensus mRNA using only the barcodes with greater than specified number of UMIs 
echo "Performing dynast consensus using the filtered cells..."
dynast consensus -t 24 -g $gtf_file --barcode-tag CB --umi-tag UB -o consensus Aligned.sortedByCoord.out.bam --barcodes $cell_barcodes_file

# quantify mRNA counts
echo "Performing dynast count now using the filtered cells..."
dynast count -t 24 -g $gtf_file --barcode-tag CB --umi-tag UB -o count_with_consensus --barcodes $cell_barcodes_file  --conversion TC consensus/consensus.bam --snp-threshold 0.5 --snp-min-coverage 5

# also perform dynast estimate using the alpha correction
dynast estimate -t 24 --method=alpha -o estimates count_with_consensus

echo "dynast script for $align_directory is complete!"
end_time=$(date +%s)

elapsed=$(( end_time - start_time ))
hours=$(( elapsed / 3600 ))
minutes=$(( (elapsed % 3600) / 60 ))
seconds=$(( elapsed % 60 ))

echo "Elapsed time: ${hours} hours, ${minutes} minutes, ${seconds} seconds"
