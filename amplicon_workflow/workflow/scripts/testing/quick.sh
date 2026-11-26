
#!/usr/bin/env bash

set -euo pipefail

# Usage:
# ./process_demultiplexed.sh /path/to/output_directory

if [[ $# -ne 1 ]]; then
    echo "Usage: $0 <output_directory>"
    exit 1
fi

output_dir="${1%/}"
tmp_dir="$output_dir/.demux_tmp"

# Check output directory
if [[ ! -d "$output_dir" ]]; then
    echo "ERROR: Output directory does not exist: $output_dir"
    exit 1
fi

echo "Processing demultiplexed FASTQ files..."
echo "Output directory: $output_dir"

# 1. Move FASTQ files from temporary directory
if [[ -d "$tmp_dir" ]]; then
    echo "Moving FASTQ files from temporary directory..."

    find "$tmp_dir" -type f -name "*.fastq" \
        -exec mv -t "$output_dir" -- {} +

    # Remove temporary directory
    rm -rf "$tmp_dir"
else
    echo "Temporary directory not found. Skipping move."
fi

# 2. Compress FASTQ files
echo "Compressing demultiplexed reads..."

shopt -s nullglob
fastq_files=("$output_dir"/*.fastq)

if (( ${#fastq_files[@]} > 0 )); then
    gzip -- "${fastq_files[@]}"
else
    echo "No uncompressed FASTQ files found."
fi

# 3. Rename demultiplexed files
echo "Renaming demultiplexed reads..."

for file in "$output_dir"/*.fastq.gz; do
    [[ -e "$file" ]] || continue

    base_name=$(basename "$file")

    if [[ "$base_name" =~ barcode[0-9]+ ]]; then
        new_name=$(echo "$base_name" | sed -E 's/^.*(barcode[0-9]+).*\.fastq\.gz$/\1.fastq.gz/')
    elif [[ "$base_name" =~ _unclassified ]]; then
        new_name="unclassified.fastq.gz"
    else
        continue
    fi

    if [[ "$file" != "$output_dir/$new_name" ]]; then
        if [[ -e "$output_dir/$new_name" ]]; then
            echo "ERROR: Target file already exists: $new_name"
            exit 1
        fi

        mv -- "$file" "$output_dir/$new_name"
    fi
done

# 4. Remove FASTQ files with fewer than 10 reads
echo "Removing FASTQ files with fewer than 10 reads..."

min_reads=10

for fq in "$output_dir"/*.fastq.gz; do
    [[ -e "$fq" ]] || continue

    # Get number of reads using SeqKit
    read_count=$(seqkit stats -T "$fq" | awk 'NR==2 {print $4}')

    if [[ -z "$read_count" ]]; then
        echo "ERROR: Could not determine read count for $fq"
        exit 1
    fi

    if (( read_count < min_reads )); then
        echo "Removing low-read file ($read_count reads): $fq"
        rm -- "$fq"
    else
        echo "Keeping file ($read_count reads): $fq"
    fi
done

echo "Demultiplexing post-processing complete."
