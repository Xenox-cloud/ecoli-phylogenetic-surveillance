#!/usr/bin/env bash

set -euo pipefail

if [[ $# -ne 5 ]]; then
    echo "Usage: $0 <reference> <genome-directory> <output-directory> <cpus> <ram-gb>" >&2
    exit 2
fi

reference_path="$1"
genome_directory="$2"
output_directory="$3"
cpu_count="$4"
ram_gb="$5"

if ! command -v snippy >/dev/null 2>&1; then
    echo "ERROR: snippy is not available on PATH." >&2
    exit 1
fi

if [[ ! -s "$reference_path" ]]; then
    echo "ERROR: Reference FASTA does not exist or is empty: $reference_path" >&2
    exit 1
fi

if [[ ! -d "$genome_directory" ]]; then
    echo "ERROR: Genome directory does not exist: $genome_directory" >&2
    exit 1
fi

mkdir -p "$output_directory"

genome_count=0

while IFS= read -r -d '' genome_path; do
    accession="$(basename "$(dirname "$genome_path")")"
    isolate_output="$output_directory/$accession"

    genome_count=$((genome_count + 1))

    if [[ -s "$isolate_output/snps.vcf" ]] &&
       [[ -s "$isolate_output/snps.aligned.fa" ]]; then
        echo "SKIPPED: $accession already completed"
        continue
    fi

    if [[ -d "$isolate_output" ]]; then
        echo "ERROR: Incomplete output directory exists: $isolate_output" >&2
        echo "Inspect or remove it before rerunning." >&2
        exit 1
    fi

    echo "STARTED: $accession"

    snippy \
        --cpus "$cpu_count" \
        --ram "$ram_gb" \
        --outdir "$isolate_output" \
        --ref "$reference_path" \
        --ctgs "$genome_path"

    if [[ ! -s "$isolate_output/snps.vcf" ]] ||
       [[ ! -s "$isolate_output/snps.aligned.fa" ]]; then
        echo "ERROR: Expected outputs are missing for $accession" >&2
        exit 1
    fi

    echo "COMPLETED: $accession"
done < <(
    find "$genome_directory" \
        -type f \
        -name "*_genomic.fna" \
        -print0 |
    sort -z
)

if [[ "$genome_count" -eq 0 ]]; then
    echo "ERROR: No genome FASTA files were found." >&2
    exit 1
fi

echo "BATCH COMPLETE: discovered $genome_count genome file(s)"
