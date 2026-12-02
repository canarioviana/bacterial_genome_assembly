#!/bin/bash
# Bash script for bacterial genome assembly from long-read sequencing data (end-to-end workflow)
#
# Author: Marcus Vinicius Canário Viana
# Date: 30/11/2026
# Repository: https://github.com/canarioviana/bacterial_genome_assembly
# More info: see README.md in the repository
#
# Instructions:
#
# **A. Using Local Read Files**
#
# 1. Standardize the long-read file name of each sample to **samplename.fq.gz** (one file per sample).
# 2. In the working directory, create the directory **1_reads** and place the read files **inside it**.
#
# **B. Downloading Reads from NCBI SRA**
#
# 1. Create a **tab-separated file** named **"0_reads_accessions.tsv"**.
# 2. This file **must contain** the NCBI SRA **run accession number** (e.g. SRR22859689) in the first column and the **sample name** in the second column. Other columns will be ignored.
# 3. **Do not use** special characters in the sample names. Use only letters, numbers, underscores (_) and hyphens (-).
# 4. Place the **"0_reads_accessions.tsv"** file in the working directory.
#
# **C. Execution**
#
# Place this script (**bga_longreads_end2end.sh**) in the working directory and execute it **using the following commands**:
# chmod +x bga_longreads_end2end.sh
# ./bga_longreads_end2end.sh <sequencing_type> <medaka_model>
# Valid options for sequencing type: ont_r9 | ont_r10 | pacbio_clr | pacbio_hifi
# For valid options for medaka models execute:
# conda activate medaka
# medaka tools list_models
# The information to choose the model is in the fastq headers


############################################################
## SUMMARY OF END-TO-END GENOME ASSEMBLY WORKFLOW FROM LONG-READS
############################################################

## 0) Sequencing type, Medaka model, error handling, checking Conda installation and metadata check
## 1) Sequencing reads directory and files
    # Download reads from NCBI SRA (sra-tools)
    # Check local reads files
## 2) Raw reads quality assessment
    # NanoPlot
## 3) Raw reads trimming
    # Chopper
## 4) Trimmed reads quality assessment
    # NanoPlot
## 5) De novo assembly
    # Autocycler -> Dnaapler
    # Medaka (optional)
## 6) Organization of de novo assembly files
## 7) Assembly quality assessment
    # CheckM2
    # GUNC
    # QUAST
    # Pybarrnap
    # Calculation of vertical sequencing coverage
## 8) Taxonomic assignment
    # GTDB-Tk
## 9) Plasmid identification
    # MOB-suite
## 10) Assignment of contigs to molecules
    # MOB-suite and an inhouse script


############################################################
## 0) Sequencing type, Medaka model, error handling and checking Conda installation
############################################################

############################################################
## Sequencing type

# Access the sequencing type from the command line
seq_type=$1

# Valid options (based on Flye assembler)
valid_options="ont_r9 | ont_r10 | pacbio_clr | pacbio_hifi"

# Check if the argument was provided
if [ -z "$seq_type" ]; then
    echo "✗  ERROR: You must provide the sequencing type."
    echo "Options: $valid_options"
    echo "Usage: $0 <sequencing_type> <medaka_model>"
    exit 1
fi

# Check if the sequencing type argument is valid
case "$seq_type" in
    # Match against all valid options
    ont_r9|ont_r10|pacbio_clr|pacbio_hifi)
        # Argument is valid, now proceed with the script logic
        echo "✔  Valid sequencing type selected: $seq_type"
        ;;
    # Handle any other input
    *)
        echo "✗  ERROR: '$seq_type' is not a valid sequencing type."
        echo "Options: $valid_options"
        exit 1
        ;;
esac

############################################################
## Medaka model

# Access Medaka model from the command line
model=$2

############################################################
## Error handling

# Exit immediately if a command fails (returns a non-zero exit code)
set -e
# Ensure that a pipeline (command1 | command2) fails if any command in the pipe fails
set -o pipefail

############################################################
## Check if the 'conda' command is available on the system PATH

if command -v conda &> /dev/null; then
    # Locate the base Conda installation path
    CONDA_BASE=$(conda info --base)
    # Makes 'conda activate' available in the current subshell
    source "$CONDA_BASE/etc/profile.d/conda.sh"
else
    echo "✗  ERROR: The 'conda' command was not found." >&2
    echo "Ensure Conda or Miniconda is installed and configured in your PATH." >&2
    exit 1
fi

############################################################
##  Mark the start of a full pipeline run (fresh start or restart)

echo -e "════════════════════════════════════════════════════════
WORKFLOW STARTED @ $(date +'%Y-%m-%d %H:%M:%S')
Sequencing type: ${seq_type}
Medaka model: ${model:-not informed}
════════════════════════════════════════════════════════\n" | tee -a 0_workflow_progress.txt

############################################################
## Check for metadata files and validate consistency

# Software name for tracking progress in 0_workflow_progress.txt
workflow_step="0) Metadata check"
# Update the file 0_workflow_progress.txt
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.txt

# Check if reads metadata file '0_reads_accessions.tsv' exists and is not empty
if [ -f "0_reads_accessions.tsv" ]; then
    if [ ! -s "0_reads_accessions.tsv" ]; then
        echo "✗  ERROR: Metadata file for reads from NCBI SRA '0_reads_accessions.tsv' exists but is empty!" | tee -a 0_workflow_progress.txt
        exit 1
    fi
    echo "✔  Metadata file for reads from NCBI SRA '0_reads_accessions.tsv' found and non-empty." | tee -a 0_workflow_progress.txt
    # Remove Windows CRLF line endings
    sed -i 's/\r$//' 0_reads_accessions.tsv
else
    echo "⚠️  Warning: The file 0_reads_accessions.tsv was not found. No attempt will be made to download sequencing reads in the next step." | tee -a 0_workflow_progress.txt
fi

# Update the file 0_workflow_progress.txt
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') ■■■\n" | tee -a 0_workflow_progress.txt


############################################################
## 1) Sequencing reads directory and files
############################################################

# Software name for tracking progress in 0_workflow_progress.txt
workflow_step="1) Reads files and renaming"
# Update the file 0_workflow_progress.txt
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.txt
# Start counting the running time
start_time=$SECONDS

############################################################
## 1.1) Reads from NCBI SRA (SRA Tools)

# Delete previous file of not used reads
rm -f 1_reads_not_long.tsv

if [ -f 0_reads_accessions.tsv ]; then
    echo "✔  The file 0_reads_accessions.tsv was found. The sequencing reads will be downloaded."

    # Create output directory
    mkdir -p 1_reads

    # Activate Conda environment
    conda activate sra-tools

    # Skip blank lines and an optional header line
    tr -d '\r' < 0_reads_accessions.tsv | \
    while IFS=$'\t' read -r accession sample others; do

        # Check if the first column is empty or "accession"
        [ -z "$accession" ] && continue
        [ "$accession" = "accession" ] && continue

        # Sample names may contain only letters, numbers, underscores (_) and hyphens (-)
        if [[ ! "$sample" =~ ^[A-Za-z0-9_-]+$ ]]; then
            echo "✗  ERROR: Invalid sample name '${sample}' (accession: ${accession}). Use only letters, numbers, underscores (_) and hyphens (-)." | tee -a 0_workflow_progress.txt
            exit 1
        fi

        # Check if a valid read file is already present
        if [ -f "1_reads/${sample}.fq.gz" ] && gzip -t "1_reads/${sample}.fq.gz" 2>/dev/null; then
            echo "✔  Sample $sample read file found and valid. Skipping download."
            continue
        fi

        # For any other case delete files and start download
        echo "▶  Downloading sample: $sample (accession: $accession) @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.txt
        rm -f "1_reads/${sample}.fq.gz"
        rm -rf "1_reads/${accession}"
        rm -f "1_reads/${accession}"*.fastq "1_reads/${accession}"*.fastq.gz

        # Download SRA file (--max-size u: long-read runs often exceed the default 20 GB limit)
        prefetch -p --max-size u -O 1_reads "${accession}"

        (
            # Go to 1_reads
            cd 1_reads || exit 1

            # Create fastq file from SRA file
            fasterq-dump \
                --threads $(nproc --ignore=1) \
                -p \
                "${accession}" \
                -O .

            # Delete SRA file
            rm -rf "${accession}"

            # Compress fastq files
            echo "Compressing fastq files."
            pigz -p $(nproc --ignore=1) ${accession}*.fastq

            if [ -f "${accession}.fastq.gz" ] && gzip -t "${accession}.fastq.gz" 2>/dev/null; then
                # Inform that a valid single read file was downloaded
                echo "✔  Sample ${sample} has single-end (long) reads."
                echo "Renaming file."
                # Rename file
                mv "${accession}.fastq.gz" "${sample}.fq.gz"

            elif [ -f "${accession}_1.fastq.gz" ] && [ -f "${accession}_2.fastq.gz" ]; then
                # Paired-end runs are short reads and cannot be used in this workflow
                echo "⚠️  Warning: Sample ${sample} (accession: ${accession}) has paired-end reads. This workflow only uses long reads. The files will be deleted." | tee -a ../0_workflow_progress.txt
                echo -e "${accession}\t${sample}" >> ../1_reads_not_long.tsv
                rm -f "${accession}"*.fastq.gz

            else
                # Inform that the download was not successful
                echo "✗  ERROR: No valid output produced for sample ${sample} (accession: ${accession}). Check the accession ID" | tee -a ../0_workflow_progress.txt
                rm -f "${accession}"*.fastq.gz
                exit 1
            fi
        )
    done
    echo "✔  Download process complete."
    # Deactivate Conda environment
    conda deactivate
else
    echo "⚠️  Warning: The file 0_reads_accessions.tsv was not found. Proceeding using local files."
fi

############################################################
## 1.2) Reads stored as local files

# Checking whether the directory 1_reads exists
if [ ! -d 1_reads ]; then
    echo "✗  ERROR: The reads directory '1_reads' was not found" | tee -a 0_workflow_progress.txt
    echo "Please create it and put the files in it"
    exit 1
fi

# Standardize the file names of each sample from *.fastq.gz to *.fq.gz
if ls 1_reads/*.fastq.gz > /dev/null 2>&1; then
    echo "Found files in the format 1_reads/*.fastq.gz" | tee -a 0_workflow_progress.txt
    echo "Renaming them to the format *.fq.gz" | tee -a 0_workflow_progress.txt
    # Rename the .fq.gz files
    rename 's/\.fastq\.gz/.fq.gz/' 1_reads/*.fastq.gz

    # Checking the presence of .md5 files
    if ls 1_reads/*.fastq.gz.md5 > /dev/null 2>&1; then
        echo "Found files in the format 1_reads/*.fastq.gz.md5" | tee -a 0_workflow_progress.txt
        echo "Renaming them to the format *.fq.gz.md5" | tee -a 0_workflow_progress.txt
        # Rename the file names inside the .md5 files
        sed -i 's/.fastq\.gz/.fq.gz/' 1_reads/*.md5
        # Rename the .md5 files
        rename 's/\.fastq\.gz\.md5/.fq.gz.md5/' 1_reads/*.fastq.gz.md5
    fi
fi

# Verify the presence of input files
echo "Checking the presence of input files..." | tee -a 0_workflow_progress.txt
files_found=0
for reads in 1_reads/*.fq.gz; do
    # Check the presence of reads file (literal glob means no match)
    if [[ "$reads" == "1_reads/*.fq.gz" ]]; then
        break
    fi
    # If at least one *.fq.gz file was found
    files_found=1
done

if [ "$files_found" -eq 0 ]; then
    echo "✗  ERROR: No read files in the format '*.fq.gz' were found in the directory '1_reads'." | tee -a 0_workflow_progress.txt
    exit 1
fi
echo "✔  Read files verified successfully." | tee -a 0_workflow_progress.txt

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.txt
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.txt


############################################################
## 2) Raw reads quality assessment
############################################################

############################################################
## 2.1) NanoPlot

# Software name for tracking progress in 0_workflow_progress.txt
workflow_step="2) NanoPlot (raw reads)"
# Update the file 0_workflow_progress.txt
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.txt
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir 2_nanoplot
# Activate Conda environment
conda activate nanoplot
# Loop through a list of files
for reads in 1_reads/*.fq.gz; do
    # Extract reads file name
    readsfilename=${reads##*/}
    # Extract sample name
    sample=${readsfilename%.fq.gz} # The file name is samplename.fq.gz

    # Verify if the input files are empty
    if [ ! -s "$reads" ]; then
        echo "⚠️  Warning: The input files of sample ${sample} are empty. Skipping..." | tee -a 0_workflow_progress.txt
        echo -e "${sample}" >> 2_nanoplot_skipped_samples.tsv
        # Skip to the next iteration
        continue
    fi

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.txt
    echo "A warning is expected if the Conda environment was installed by the root."
    mkdir "2_nanoplot/${sample}"
    NanoPlot -t $(nproc --ignore=1) --fastq ${reads} -p "${sample}_" -o "2_nanoplot/${sample}"
done
# Deactivate Conda environment
conda deactivate
# Compress the output directory
compressed_file="2_nanoplot.tar.gz"
itens_to_compress=(2_nanoplot)
echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.txt
if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
    echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.txt
    exit 1
fi
# Generate checksum file of compressed directory file
md5sum "${compressed_file}" > "${compressed_file}".md5
# Check file integrity
echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.txt
if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.txt; then
    echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.txt
    exit 1
fi
# Delete the output directory
rm -r 2_nanoplot

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.txt
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.txt


############################################################
## 3) Raw reads trimming
############################################################

###########################################################
## 3.1) Chopper

# Software name for tracking progress in 0_workflow_progress.txt
workflow_step="3) Chopper"
# Update the file 0_workflow_progress.txt
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.txt
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir 3_chopper
# Activate Conda environment
conda activate chopper
# Loop through a list of files
for reads in 1_reads/*.fq.gz; do

    # Extract reads file name
    readsfilename=${reads##*/}
    # Extract sample name
    sample=${readsfilename%.fq.gz} # The file name is samplename.fq.gz

    # Verify if the input files are empty
    if [ ! -s "$reads" ]; then
        echo "⚠️  Warning: The input files of sample ${sample} are empty. Skipping..." | tee -a 0_workflow_progress.txt
        echo -e "${sample}" >> 3_chopper_skipped_samples.tsv
        # Skip to the next iteration
        continue
    fi

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.txt
    echo "${workflow_step} - Reads file: ${reads}"
    # Start counting the loop running time
    loop_start_time=$SECONDS

    # Run chopper
    chopper \
        -t $(nproc --ignore=1) \
        --minlength 500 \
        --quality 10 \
        --trim-approach trim-by-quality \
        --cutoff 10 \
        -i "$reads" \
        | gzip > 3_chopper/"${sample}_trimmed.fq.gz"

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - $loop_start_time))
    # Calculate the running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time}" | tee -a 0_workflow_progress.txt
done
# Deactivate Conda environment
conda deactivate

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.txt
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.txt


############################################################
## 4) Trimmed reads quality assessment
############################################################

############################################################
## 4.1) NanoPlot

# Software name for tracking progress in 0_workflow_progress.txt
workflow_step="4) NanoPlot (trimmed reads)"
# Update the file 0_workflow_progress.txt
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.txt
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir 4_nanoplot
# Activate Conda environment
conda activate nanoplot
# Loop through a list of files
for reads in 3_chopper/*.fq.gz; do
    # Extract reads file name
    readsfilename=${reads##*/}
    # Extract sample name
    sample=${readsfilename%_trimmed.fq.gz} # The file name is samplename_trimmed.fq.gz

    # Verify if the input files are empty
    if [ ! -s "$reads" ]; then
        echo "⚠️  Warning: The input files of sample ${sample} are empty. Skipping..." | tee -a 0_workflow_progress.txt
        echo -e "${sample}" >> 4_nanoplot_skipped_samples.tsv
        # Skip to the next iteration
        continue
    fi

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.txt
    echo "A warning is expected if the Conda environment was installed by the root."
    mkdir "4_nanoplot/${sample}"
    NanoPlot -t $(nproc --ignore=1) \
        --fastq ${reads} \
        -p "${sample}_" \
        -o "4_nanoplot/${sample}"
done
# Deactivate Conda environment
conda deactivate
# Compress the output directory
compressed_file="4_nanoplot.tar.gz"
itens_to_compress=(4_nanoplot)
echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.txt
if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
    echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.txt
    exit 1
fi
# Generate checksum file of compressed directory file
md5sum "${compressed_file}" > "${compressed_file}".md5
# Check file integrity
echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.txt
if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.txt; then
    echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.txt
    exit 1
fi
# Delete the output directory
rm -r 4_nanoplot

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.txt
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.txt


############################################################
## 5) De novo assembly
############################################################

############################################################
## 5.1) Autocycler
# https://github.com/rrwick/Autocycler/wiki/Illustrated-pipeline-overview

# Software name for tracking progress in 0_workflow_progress.txt
workflow_step="5) Autocycler"
# Update the file 0_workflow_progress.txt
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.txt
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir 5_autocycler

# Activate Conda environment
conda activate autocycler
# Loop through a list of files
for reads in 3_chopper/*.fq.gz; do
    # Extract reads file name
    readsfilename=${reads##*/}
    # Extract sample name
    sample=${readsfilename%_trimmed.fq.gz} # The file name is samplename_trimmed.fq.gz

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.txt
    # Start counting the loop running time
    loop_start_time=$SECONDS

    # Create sample output directory
    mkdir -p 5_autocycler/${sample}_autocycler
    # Go to sample output directory
    cd 5_autocycler/${sample}_autocycler

    # Estimate genome size
    genome_size=$(autocycler helper genome_size --reads ../../"$reads" --threads $(nproc --ignore=1))
    echo "${workflow_step} — ${sample}: estimated genome size: ${genome_size} bp" | tee -a ../../0_workflow_progress.txt

    # Step 1: Autocycler subsample
    autocycler subsample \
        --reads ../../"$reads" \
        --out_dir 1_subsampled_reads \
        --genome_size "$genome_size"

    # Step 2: Generate input assemblies
    # A failed assembler (e.g. no contigs from a low-depth subset) is logged and skipped,
    # because Autocycler builds the consensus from the assemblies that succeeded
    mkdir 2_assemblies
    # metaMDBG was designed for high-accuracy reads (ONT R10 and PacBio HiFi); with noisier reads
    # it produces many small contigs and can exceed the 'autocycler compress' contig threshold
    case "$seq_type" in
        ont_r9|pacbio_clr) assemblers="flye miniasm necat nextdenovo plassembler raven" ;;
        *) assemblers="flye metamdbg miniasm necat nextdenovo plassembler raven" ;;
    esac
    echo "${workflow_step} — ${sample}: assemblers used: ${assemblers}" | tee -a ../../0_workflow_progress.txt
    for assembler in $assemblers; do
        for i in 01 02 03 04; do
            if ! autocycler helper \
                    "$assembler" \
                    --reads 1_subsampled_reads/sample_"$i".fastq \
                    --out_prefix 2_assemblies/"$assembler"_"$i" \
                    --threads $(nproc --ignore=1) \
                    --genome_size "$genome_size" \
                    --read_type "$seq_type"; then
                    echo "⚠️  Warning: ${workflow_step} — ${sample}: ${assembler}_${i} failed. Skipping this assembly." | tee -a ../../0_workflow_progress.txt
                # Remove partial output of the failed assembly
                rm -f 2_assemblies/"$assembler"_"$i".fasta 2_assemblies/"$assembler"_"$i".gfa
            fi
        done
    done
    # Delete the subsampled reads files
    rm 1_subsampled_reads/*.fastq

    # Count successful input assemblies
    n_assemblies=$(find 2_assemblies -maxdepth 1 -name "*.fasta" -size +0 | wc -l)
    echo "${workflow_step} — ${sample}: ${n_assemblies} input assemblies succeeded" | tee -a ../../0_workflow_progress.txt
    if [ "$n_assemblies" -eq 0 ]; then
        echo "✗  ERROR: ${workflow_step} — ${sample}: no input assembly succeeded. Check the read depth in 4_nanoplot.tar.gz." | tee -a ../../0_workflow_progress.txt
        exit 1
    fi

    # Step 3: Autocycler compress
    autocycler compress -i 2_assemblies -a 3_autocycler

    # Step 4: Autocycler cluster
    autocycler cluster -a 3_autocycler

    # Steps 5 and 6: Autocycler trim and Autocycler resolve
    for file in 3_autocycler/clustering/qc_pass/cluster_*; do
        autocycler trim -c "$file"
        autocycler resolve -c "$file"
    done

    # Step 7: Autocycler combine
    autocycler combine -a 3_autocycler -i 3_autocycler/clustering/qc_pass/cluster_*/5_final.gfa

    # Reorient circular sequences with Dnaapler
    # Dnaapler runs in its own Conda environment: GFA input requires dnaapler >= 1.2.0,
    # and the autocycler environment ships an older version
    conda activate dnaapler
    dnaapler all -i 3_autocycler/consensus_assembly.gfa -o 4_dnaapler -t $(nproc --ignore=1)
    # Back to the autocycler environment (required by 'autocycler gfa2fasta' and the next samples)
    conda activate autocycler
    autocycler gfa2fasta -i 4_dnaapler/dnaapler_reoriented.gfa -o 4_dnaapler/dnaapler_reoriented.fasta

    # Back to main directory
    cd ../../

    # Stop counting the running time
    loop_elapsed_time=$((SECONDS - $loop_start_time))
    # Calculate the running time
    loop_hours=$((loop_elapsed_time / 3600))
    loop_minutes=$(((loop_elapsed_time % 3600) / 60))
    loop_seconds=$((loop_elapsed_time % 60))
    loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
    # Show the running time
    echo "✔  ${workflow_step} — ${sample} @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time}" | tee -a 0_workflow_progress.txt
done
# Deactivate Conda environment
conda deactivate

# Create metrics file with a header
echo -e "name\tinput_read_count\tinput_read_bases\tinput_read_n50\tpass_cluster_count\tfail_cluster_count\toverall_clustering_score\tuntrimmed_cluster_size\tuntrimmed_cluster_distance\ttrimmed_cluster_size\ttrimmed_cluster_median\ttrimmed_cluster_mad\tconsensus_assembly_bases\tconsensus_assembly_unitigs\tconsensus_assembly_fully_resolved" > 5_autocycler_metrics.tsv
# Activate Conda environment
conda activate autocycler
# Extract metrics from each assembly
for dir in 5_autocycler/*/; do
    # Extract directory name
    dirname=${dir#*/}
    # Extract sample name
    sample=${dirname%_autocycler/}
    # Add metrics from each assembly
    autocycler table \
        -a "${dir}" \
        -n "$sample" >> 5_autocycler_metrics.tsv
done
# Deactivate Conda environment
conda deactivate

# Compress output files
# tar -c --use-compress-program=pigz -f 5_autocycler.tar.gz 5_autocycler && md5sum 5_autocycler.tar.gz > 5_autocycler.tar.gz.md5

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.txt
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.txt

############################################################
## 5.2) Autocycler -> Medaka

# Software name for tracking progress in 0_workflow_progress.txt
workflow_step="5) Medaka"
# Update the file 0_workflow_progress.txt
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.txt
# Start counting the running time
start_time=$SECONDS

case "$seq_type" in
    # Check if the sequencing type is Nanopore
    ont_r9|ont_r10)

    # Check if argument $model is not empty
    if [ -n "$model" ]; then
        # Create an output directory
        mkdir 5_autocycler_medaka

        # Avoid using the GPU
        export CUDA_VISIBLE_DEVICES=""

        # Activate Conda environment
        conda activate medaka

        # Loop through a list of files
        for reads in 3_chopper/*.fq.gz; do
            # Extract reads file name
            readsfilename=${reads##*/}
            # Extract sample name
            sample=${readsfilename%_trimmed.fq.gz} # The file name is samplename_trimmed.fq.gz

            # Inform current sample
            echo "▶  ${workflow_step} — ${sample} @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.txt
            # Start counting the loop running time
            loop_start_time=$SECONDS

            # Run medaka
            medaka_consensus \
                -i ${reads} \
                -d 5_autocycler/"${sample}"_autocycler/4_dnaapler/dnaapler_reoriented.fasta \
                -o 5_autocycler_medaka/"${sample}"_medaka \
                -t $(nproc --ignore=1) \
                -m "${model}"

            # Stop counting the running time
            loop_elapsed_time=$((SECONDS - $loop_start_time))
            # Calculate the running time
            loop_hours=$((loop_elapsed_time / 3600))
            loop_minutes=$(((loop_elapsed_time % 3600) / 60))
            loop_seconds=$((loop_elapsed_time % 60))
            loop_running_time=$(printf "%02d:%02d:%02d" "$loop_hours" "$loop_minutes" "$loop_seconds")
            # Show the running time
            echo "✔  ${workflow_step} — ${sample} @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${loop_running_time}" | tee -a 0_workflow_progress.txt
        done
        # Deactivate Conda environment
        conda deactivate
    else
        echo "⚠️  Skipping Medaka: seq_type is ont_r9 or ont_r10, but the model was not informed." | tee -a 0_workflow_progress.txt
    fi
    ;;
    *)
        echo "⚠️  Skipping Medaka: seq_type '$seq_type' is not ont_r9 or ont_r10." | tee -a 0_workflow_progress.txt
        ;;
esac

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.txt
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.txt


############################################################
## 6) Organization of de novo assembly files
############################################################

# Software name for tracking progress in 0_workflow_progress.txt
workflow_step="6) Organizing assemblies"
# Update the file 0_workflow_progress.txt
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.txt
# Start counting the running time
start_time=$SECONDS

############################################################
## Create assemblies directory

mkdir 6_assemblies

############################################################
## Assemblies from Autocycler

# Loop through a list of directories
for dir in 5_autocycler/*/; do
    # Extract directory name
    dirname=${dir#*/}
    # Extract sample name
    sample=${dirname%_autocycler/}
    # Copy and rename the assembly file
    cp "${dir}4_dnaapler/dnaapler_reoriented.fasta" "6_assemblies/${sample}.fasta"
done

############################################################
## Assemblies from Autocycler -> Medaka

# Loop through a list of directories
for dir in 5_autocycler_medaka/*/; do
    # Check if the directory actually exists (prevents errors if no directories are found)
    [ -d "$dir" ] || continue

    # Execute only if the input file exists
    if [ -f "${dir}consensus.fasta" ]; then
        # Extract directory name
        dirname=${dir#*/}
        # Extract sample name
        sample=${dirname%_medaka/}
        # Copy and rename the assembly file
        cp "${dir}consensus.fasta" "6_assemblies/${sample}_medaka.fasta"
    fi
done

echo "${workflow_step}: $(ls 6_assemblies/*.fasta | wc -l) assembly file(s) in 6_assemblies" | tee -a 0_workflow_progress.txt

############################################################
## Compress the assemblies directory

# tar -c --use-compress-program=pigz -f 6_assemblies.tar.gz 6_assemblies && md5sum 6_assemblies.tar.gz > 6_assemblies.tar.gz.md5

############################################################
## Delete the assemblers output directories

# rm -r 5_autocycler

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.txt
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.txt


############################################################
## 7) Assembly quality assessment
############################################################

############################################################
## 7.1) CheckM2

# Software name for tracking progress in 0_workflow_progress.txt
workflow_step="7) CheckM2"
# Update the file 0_workflow_progress.txt
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.txt
# Start counting the running time
start_time=$SECONDS

# Activate Conda environment
conda activate checkm2
# Run the program
checkm2 predict \
    --threads $(nproc --ignore=1) \
    -x fasta \
    --input 6_assemblies \
    --output-directory 7_checkm
# Deactivate Conda environment
conda deactivate
# Copy and rename the output file
cp 7_checkm/quality_report.tsv 7_checkm2.tsv
# Delete the output directory
rm -r 7_checkm

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.txt
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.txt

############################################################
## 7.2) GUNC

# Software name for tracking progress in 0_workflow_progress.txt
workflow_step="7) GUNC"
# Update the file 0_workflow_progress.txt
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.txt
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir 7_gunc 7_gunc_temp
# Activate Conda environment
conda activate gunc
# Run the program
gunc run \
    --threads $(nproc --ignore=1) \
    --contig_taxonomy_output \
    --file_suffix .fasta \
    --input_dir 6_assemblies \
    --temp_dir 7_gunc_temp \
    --out_dir 7_gunc
# Copy and rename the output file
cp 7_gunc/*maxCSS_level.tsv 7_gunc.tsv
# Plotting the data
# Create an output directory
mkdir 7_gunc/plot
# Loop through a list of files
for file in 7_gunc/diamond_output/*.out; do
   gunc plot \
       --contig_display_num 0 \
       --diamond_file $file \
       --out_dir 7_gunc/plot
done
# Deactivate Conda environment
conda deactivate
# Compress the output directory
compressed_file="7_gunc.tar.gz"
itens_to_compress=(7_gunc)
echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.txt
if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
    echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.txt
    exit 1
fi
# Generate checksum file of compressed directory file
md5sum "${compressed_file}" > "${compressed_file}".md5
# Check file integrity
echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.txt
if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.txt; then
    echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.txt
    exit 1
fi
# Delete the output directory
rm -r 7_gunc 7_gunc_temp

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.txt
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.txt

############################################################
## 7.3) QUAST

# Software name for tracking progress in 0_workflow_progress.txt
workflow_step="7) QUAST"
# Update the file 0_workflow_progress.txt
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.txt
# Start counting the running time
start_time=$SECONDS

# Activate Conda environment
conda activate quast
# Run the program
quast.py -m 0 -o 7_quast 6_assemblies/*.fasta
# Deactivate Conda environment
conda deactivate
cp 7_quast/transposed_report.tsv 7_quast.tsv
# Compress the output directory
compressed_file="7_quast.tar.gz"
itens_to_compress=(7_quast)
echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.txt
if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
    echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.txt
    exit 1
fi
# Generate checksum file of compressed directory file
md5sum "${compressed_file}" > "${compressed_file}".md5
# Check file integrity
echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.txt
if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.txt; then
    echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.txt
    exit 1
fi
# Delete the output directory
rm -r 7_quast

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.txt
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.txt

############################################################
## 7.4) Pybarrnap

# Software name for tracking progress in 0_workflow_progress.txt
workflow_step="7) Pybarrnap"
# Update the file 0_workflow_progress.txt
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.txt
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir 7_pybarrnap
# Activate Conda environment
conda activate pybarrnap
# Loop through a list of files
for file in 6_assemblies/*.fasta; do
    # Extract file name
    filename=${file##*/}
    # Extract sample name
    sample=${filename%.fasta}

    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.txt

    # Run barrnap for archaea
    cat "$file" | pybarrnap \
        --threads $(nproc --ignore=1) \
        --quiet \
        --kingdom arc \
        --outseq "7_pybarrnap/${sample}_arc_pybarrnap.fasta" \
        > "7_pybarrnap/${sample}_arc_pybarrnap.gff" \
        2> "7_pybarrnap/${sample}_arc_pybarrnap.log"

    # Run barrnap for bacteria
    cat "$file" | pybarrnap \
        --threads $(nproc --ignore=1) \
        --quiet \
        --kingdom bac \
        --outseq "7_pybarrnap/${sample}_bac_pybarrnap.fasta" \
        > "7_pybarrnap/${sample}_bac_pybarrnap.gff" \
        2> "7_pybarrnap/${sample}_bac_pybarrnap.log"
done
# Deactivate Conda environment
conda deactivate

# Merge gff files
echo "${workflow_step}: Building aggregated GFF files" | tee -a 0_workflow_progress.txt
> 7_pybarrnap_bac_pybarrnap.gff
> 7_pybarrnap_arc_pybarrnap.gff
for file in 6_assemblies/*.fasta; do
    filename=${file##*/}
    sample=${filename%.fasta}

    echo "${sample}" >> 7_pybarrnap_bac_pybarrnap.gff
    # grep returns 1 when no rRNA line exists; '|| true' keeps 'set -e' from aborting
    grep -v '^#' "7_pybarrnap/${sample}_bac_pybarrnap.gff" >> 7_pybarrnap_bac_pybarrnap.gff || true

    echo "${sample}" >> 7_pybarrnap_arc_pybarrnap.gff
    grep -v '^#' "7_pybarrnap/${sample}_arc_pybarrnap.gff" >> 7_pybarrnap_arc_pybarrnap.gff || true
done

# Compress the output directory
compressed_file="7_pybarrnap.tar.gz"
itens_to_compress=(7_pybarrnap)
echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.txt
if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
    echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.txt
    exit 1
fi
# Generate checksum file of compressed directory file
md5sum "${compressed_file}" > "${compressed_file}".md5
# Check file integrity
echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.txt
if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.txt; then
    echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.txt
    exit 1
fi
# Delete the output directory
rm -r 7_pybarrnap

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.txt
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.txt

############################################################
## 7.5) Vertical sequencing coverage

# Software name for tracking progress in 0_workflow_progress.txt
workflow_step="7) Vertical coverage"
# Update the file 0_workflow_progress.txt
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.txt
# Start counting the running time
start_time=$SECONDS

# Create output file
echo -e Sample"\t"Coverage > 7_coverage.tsv
# Loop through a list of files
for file in 6_assemblies/*.fasta; do
    # Extract assembly name
    assembly=$(basename $file .fasta)
    # Extract sample name (remove the "_medaka" suffix of polished assemblies)
    sample=${assembly%_medaka}
    # Inform the sample
    echo "▶  ${workflow_step} — ${assembly} @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.txt
    echo -e Assembly file: ${file}
    echo -e Read file: 3_chopper/${sample}_trimmed.fq.gz
    # Count bases in assembly
    bases_in_assembly=$(grep -v '^>' "$file" | tr -d '\n' | wc -c)
    echo -e Bases in assembly: $bases_in_assembly
    # Count bases in sequencing files
    bases_in_reads=$(zcat 3_chopper/${sample}_trimmed.fq.gz |
                     awk 'NR%4==2 {print length}' | paste -sd+ | bc)
    echo -e Bases in reads: $bases_in_reads
    # Calculate vertical coverage
    if [ "$bases_in_assembly" -gt 0 ]; then
        coverage=$(echo "scale=2; $bases_in_reads / $bases_in_assembly" | bc)
        echo -e Coverage: "${coverage}\n"
        echo -e "${assembly}\t${coverage}" >> 7_coverage.tsv
    else
        echo -e "${assembly}\t0" >> 7_coverage.tsv
    fi
done

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.txt
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.txt


############################################################
## 8) Taxonomic assignment
############################################################

############################################################
## 8.1) GTDB-Tk

# Software name for tracking progress in 0_workflow_progress.txt
workflow_step="8) GTDB-Tk"
# Update the file 0_workflow_progress.txt
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.txt
# Start counting the running time
start_time=$SECONDS

# Requires 64GB of RAM if the species is not identified by the ANI screening step
# Activate Conda environment
conda activate gtdbtk
# Run the program
gtdbtk classify_wf \
    --cpus $(nproc --ignore=1) \
    --extension fasta \
    --genome_dir 6_assemblies \
    --out_dir 8_gtdbtk
# Copy and rename output files
if [ -f "8_gtdbtk/gtdbtk.bac120.summary.tsv" ]; then
    cp 8_gtdbtk/gtdbtk.bac120.summary.tsv 8_gtdbtk_bacteria.tsv
fi
if [ -f "8_gtdbtk/gtdbtk.ar53.summary.tsv" ]; then
    cp 8_gtdbtk/gtdbtk.ar53.summary.tsv 8_gtdbtk_archaea.tsv
fi
# Compress the output directory
compressed_file="8_gtdbtk.tar.gz"
itens_to_compress=(8_gtdbtk)
echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.txt
if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
    echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.txt
    exit 1
fi
# Generate checksum file of compressed directory file
md5sum "${compressed_file}" > "${compressed_file}".md5
# Check file integrity
echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.txt
if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.txt; then
    echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.txt
    exit 1
fi
# Delete the output directory
rm -r 8_gtdbtk
# Deactivate Conda environment
conda deactivate

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.txt
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.txt

############################################################
## 8.2) TYGS

# https://tygs.dsmz.de/user_requests/new
# Send the files from 6_assemblies


############################################################
## 9) Plasmid identification
############################################################

############################################################
## 9.1) MOB-suite

# Software name for tracking progress in 0_workflow_progress.txt
workflow_step="9) MOB-suite"
# Update the file 0_workflow_progress.txt
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.txt
# Start counting the running time
start_time=$SECONDS

# Create an output directory
mkdir 9_mobsuite
# Activate Conda environment
conda activate mob_suite
# Loop through a list of files
for file in 6_assemblies/*.fasta; do
    # Extract sample name
    sample=$(basename $file .fasta)
    # Inform current sample
    echo "▶  ${workflow_step} — ${sample} @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.txt
    # Run the program
    mob_recon -n $(nproc --ignore=1) \
        --infile $file \
        --outdir 9_mobsuite/${sample}_mobsuite
done
# Deactivate Conda environment
conda deactivate

# Merge contig_report.txt files
# Delete merged file if it exists
if [ -f 9_mobsuite/contig_report_all.tsv ]; then
    rm 9_mobsuite/contig_report_all.tsv
fi
# Initialize control variable to check if the header was printed
header_printed=0
# Check if any contig_report.txt files exist
if find 9_mobsuite/ -maxdepth 2 -type f -name "contig_report.txt" | grep -q .; then
    # Iterate over all found contig_report.txt files
    for file in 9_mobsuite/*/contig_report.txt; do
        # Test if the header was not printed yet
        if [ $header_printed -eq 0 ]; then
            # If not, concatenate the entire file
            cat "$file" >> 9_mobsuite/contig_report_all.tsv
            # Mark that the header was printed
            header_printed=1
        else
        # The header was printed, so concatenate file and ignore its header
        tail -n +2 "$file" >> 9_mobsuite/contig_report_all.tsv
        fi
    done
fi

# Merge mobtyper_results.txt files
# Delete merged file if it exists
if [ -f 9_mobsuite/mobtyper_results_all.tsv ]; then
    rm 9_mobsuite/mobtyper_results_all.tsv
fi
# Initialize control variable to check if the header was printed
header_printed=0
# Check if any mobtyper_results.txt files exist
if find 9_mobsuite/ -maxdepth 2 -type f -name "mobtyper_results.txt" | grep -q .; then
    # Iterate over all found mobtyper_results.txt files
    for file in 9_mobsuite/*/mobtyper_results.txt; do
        # Test if the header was not printed yet
        if [ $header_printed -eq 0 ]; then
            # If not, concatenate the entire file
            cat "$file" >> 9_mobsuite/mobtyper_results_all.tsv
            # Mark that the header was printed
            header_printed=1
        else
        # The header was printed, so concatenate file and ignore its header
        tail -n +2 "$file" >> 9_mobsuite/mobtyper_results_all.tsv
        fi
    done
fi

# Merge mge.report.txt files
# Delete merged file if it exists
if [ -f 9_mobsuite/mge.report_all.tsv ]; then
    rm 9_mobsuite/mge.report_all.tsv
fi
# Initialize control variable to check if the header was printed
header_printed=0
# Check if any mge.report.txt files exist
if find 9_mobsuite/ -maxdepth 2 -type f -name "mge.report.txt" | grep -q .; then
    # Iterate over all found mge.report.txt files
    for file in 9_mobsuite/*/mge.report.txt; do
        # Test if the header was not printed yet
        if [ $header_printed -eq 0 ]; then
            # If not, concatenate the entire file
            cat "$file" >> 9_mobsuite/mge.report_all.tsv
            # Mark that the header was printed
            header_printed=1
        else
        # The header was printed, so concatenate file and ignore its header
        tail -n +2 "$file" >> 9_mobsuite/mge.report_all.tsv
        fi
    done
fi

# Copy merged mobtyper result file to main directory
if ls 9_mobsuite/mobtyper_results_all.tsv > /dev/null 2>&1; then
    cp 9_mobsuite/mobtyper_results_all.tsv 9_mobsuite_mobtyper_results_all.tsv
fi

# Rename MOB-suite fasta files
# Loop through a list of directories
for dir in 9_mobsuite/*/; do
    # Extract directory name
    dirname=${dir#*/}
    # Extract sample name
    sample=${dirname%_mobsuite/}
    # Add sample name to the chromosome file name
    mv ${dir}chromosome.fasta ${dir}"$sample"_chromosome.fasta
    # Add sample name to the plasmid file name
    rename s/plasmid_/"$sample"_plasmid_/ ${dir}plasmid*
done

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.txt
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.txt


#########################################################################
## 10) Assignment of contigs to molecules
############################################################

############################################################
## Add molecule attribution to contigs. Required for batch genome submission.

# Software name for tracking progress in 0_workflow_progress.txt
workflow_step="10) Molecule attribution"
# Update the file 0_workflow_progress.txt
echo "▶▶▶  ${workflow_step} started @ $(date +'%Y-%m-%d %H:%M:%S') ▶▶▶" | tee -a 0_workflow_progress.txt
# Start counting the running time
start_time=$SECONDS

# Copy assemblies directory
cp -r 6_assemblies 10_assemblies_for_analysis
# Change extension to .fsa
rename "s/.fasta$/.fsa/" 10_assemblies_for_analysis/*.fasta
# Loop through a list of files (assemblies)
for assembly in 10_assemblies_for_analysis/*.fsa; do
    # Extract file name
    filename=${assembly##*/}
    # Extract sample name
    sample=${filename%.fsa}
    # Inform sample
    echo "▶  ${workflow_step} — ${sample} @ $(date +'%Y-%m-%d %H:%M:%S')" | tee -a 0_workflow_progress.txt
    # Loop through a list of files (mob-suite result files)
    awk '1' 9_mobsuite/"$sample"_mobsuite/contig_report.txt | while IFS=$'\t' read -r sample_id molecule_type primary_cluster_id secondary_cluster_id contig_id others; do
        # Ignore column names
        if [ "$sample_id" == "sample_id" ]; then
            continue
        fi
        # Conditional: plasmid contig
        if [ "$molecule_type" == "plasmid" ]; then
            # Create new contig header
            new_contig_id=$(echo "$contig_id" "[plasmid-name="p"$primary_cluster_id""]")
            # Inform sample and contig
            echo Sample: "$sample" - Contig: "$new_contig_id"
            # Replace old header with the new one
            sed -i "s/^>${contig_id}/>${new_contig_id}/" $assembly
        fi
        # Conditional: chromosome contig
        if [ "$molecule_type" == "chromosome" ]; then
            # Create new contig header
            new_contig_id=$(echo "$contig_id" "[chromosome=1]")
            # Inform sample and contig
            echo Sample: "$sample" - Contig: "$new_contig_id"
            # Replace old header with the new one
            sed -i "s/^>${contig_id}/>${new_contig_id}/" $assembly
        fi
    done
done
# Compress the output directory
compressed_file="10_assemblies_for_analysis.tar.gz"
itens_to_compress=(10_assemblies_for_analysis)
echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.txt
if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
    echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.txt
    exit 1
fi
# Generate checksum file of compressed directory file
md5sum "${compressed_file}" > "${compressed_file}".md5
# Check file integrity
echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.txt
if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.txt; then
    echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.txt
    exit 1
fi
# Compress mob-suite directory
compressed_file="9_mobsuite.tar.gz"
itens_to_compress=(9_mobsuite)
echo "${workflow_step}: Compressing output directory" | tee -a 0_workflow_progress.txt
if ! tar -c --use-compress-program=pigz -f "${compressed_file}" "${itens_to_compress[@]}"; then
    echo "✗  ERROR: ${compressed_file}: FAILED to create archive" | tee -a 0_workflow_progress.txt
    exit 1
fi
# Generate checksum file of compressed directory file
md5sum "${compressed_file}" > "${compressed_file}".md5
# Check file integrity
echo "${workflow_step}: Checking file integrity" | tee -a 0_workflow_progress.txt
if ! md5sum -c "${compressed_file}".md5 | tee -a 0_workflow_progress.txt; then
    echo "✗  ERROR: ${compressed_file}: integrity check failed" | tee -a 0_workflow_progress.txt
    exit 1
fi
# Delete output file
rm -r 9_mobsuite

# Stop counting the running time
elapsed_time=$((SECONDS - $start_time))
# Calculate the running time
hours=$((elapsed_time / 3600))
minutes=$(((elapsed_time % 3600) / 60))
seconds=$((elapsed_time % 60))
running_time=$(printf "%02d:%02d:%02d" "$hours" "$minutes" "$seconds")
# Update the file 0_workflow_progress.txt
echo -e "■■■  ${workflow_step} finished @ $(date +'%Y-%m-%d %H:%M:%S') — Total: ${running_time} ■■■\n" | tee -a 0_workflow_progress.txt

echo -e "════════════════════════════════════════════════════════
WORKFLOW FINISHED @ $(date +'%Y-%m-%d %H:%M:%S')
════════════════════════════════════════════════════════\n" | tee -a 0_workflow_progress.txt

# In case of a novel plasmid, you will have to change its temporary name given by MOB-suite to an appropriate and shorter name.

############################################################
## Genome submission to GenBank

# Submission portal
# https://submit.ncbi.nlm.nih.gov/subs/

# Create BioProject
# https://submit.ncbi.nlm.nih.gov/subs/bioproject/

# Create Biosample
# https://submit.ncbi.nlm.nih.gov/subs/biosample/
# BioSample template (Required form)
# https://submit.ncbi.nlm.nih.gov/biosample/template/

# Submit the genome
# https://submit.ncbi.nlm.nih.gov/subs/genome/
# Choose the "Batch submission", even for a single submission: “New submission” escolher a opção “Batch/multiple genomes (maximum 400 per submission)”.
# Choose the genome annotation with PGAP: "Annotate this prokaryotic genome in the NCBI Prokaryotic Annotation Pipeline (PGAP) before its release"
# Upload a table containing the genomes metadata. A template (Batch genomes: Genome Info file template) is available in https://submit.ncbi.nlm.nih.gov/templates/.
# Upload the .fsa files in the directory 10_assemblies_for_analysis

# Submit sequencing reads
# https://submit.ncbi.nlm.nih.gov/subs/sra/
# Upload a table containing the sequencing metadata. A template (SRA: Metadata spreadsheet with sample names) is available in https://submit.ncbi.nlm.nih.gov/templates/.
# Upload the .fq.gz files in directory 1_reads
