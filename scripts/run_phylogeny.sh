#!/usr/bin/env bash

set -euo pipefail

if [[ $# -lt 1 ]] || [[ $# -gt 2 ]]; then
    echo "Usage: $0 <reference-fasta> [threads]" >&2
    exit 2
fi

reference_path="$1"
thread_count="${2:-1}"

snippy_directory="data/interim/snippy"
alignment_directory="data/interim/alignments"
iqtree_directory="data/processed/iqtree"
table_directory="outputs/tables"
tree_directory="outputs/trees"

iqtree_prefix="$iqtree_directory/ecoli_core_snp_unfiltered"

required_commands=(
    snippy-core
    snp-sites
    snp-dists
    iqtree
)

for command_name in "${required_commands[@]}"; do
    if ! command -v "$command_name" >/dev/null 2>&1; then
        echo "ERROR: $command_name is not available on PATH." >&2
        exit 1
    fi
done

if [[ ! -s "$reference_path" ]]; then
    echo "ERROR: Reference FASTA is missing or empty: $reference_path" >&2
    exit 1
fi

if [[ ! -d "$snippy_directory" ]]; then
    echo "ERROR: Snippy result directory does not exist." >&2
    exit 1
fi

mkdir -p \
    "$alignment_directory" \
    "$iqtree_directory" \
    "$table_directory" \
    "$tree_directory"

result_directories=()

while IFS= read -r -d '' result_directory; do
    if [[ ! -s "$result_directory/snps.vcf" ]] ||
       [[ ! -s "$result_directory/snps.aligned.fa" ]]; then
        echo "ERROR: Incomplete Snippy result: $result_directory" >&2
        exit 1
    fi

    result_directories+=("$result_directory")
done < <(
    find "$snippy_directory" \
        -mindepth 1 \
        -maxdepth 1 \
        -type d \
        -name "GCF_*" \
        -print0 |
    sort -z
)

if [[ "${#result_directories[@]}" -lt 3 ]]; then
    echo "ERROR: At least three completed isolates are required." >&2
    exit 1
fi

echo "Validated ${#result_directories[@]} Snippy result directories."

echo "Creating whole-reference and SNP-only core alignments..."

snippy-core \
    --ref "$reference_path" \
    --prefix "$alignment_directory/core" \
    "${result_directories[@]}"

echo "Removing the reference sequence from the study alignment..."

awk '
    /^>/ {
        keep = ($0 != ">Reference")
    }

    keep {
        print
    }
' "$alignment_directory/core.aln" \
> "$alignment_directory/core.study.aln"

awk '
    /^>/ {
        keep = ($0 != ">Reference")
    }

    keep {
        print
    }
' "$alignment_directory/core.full.aln" \
> "$alignment_directory/core.full.study.aln"

study_count="$(
    grep -c "^>" \
        "$alignment_directory/core.study.aln"
)"

if [[ "$study_count" -ne "${#result_directories[@]}" ]]; then
    echo "ERROR: Study alignment contains $study_count sequences; expected ${#result_directories[@]}." >&2
    exit 1
fi

echo "Extracting study-variable A/C/G/T sites..."

snp-sites \
    -c \
    -o "$alignment_directory/core.study.varsites.aln" \
    "$alignment_directory/core.study.aln"

echo "Calculating pairwise core-SNP distances..."

snp-dists \
    -j "$thread_count" \
    "$alignment_directory/core.study.aln" \
> "$table_directory/core_snp_distances.tsv"

echo "Inferring maximum-likelihood phylogeny..."

if [[ -s "${iqtree_prefix}.treefile" ]] &&
   [[ -s "${iqtree_prefix}.iqtree" ]]; then
    echo "SKIPPED: completed IQ-TREE outputs already exist"
else
    iqtree \
        -s "$alignment_directory/core.study.varsites.aln" \
        -st DNA \
        -m MFP+ASC \
        -B 1000 \
        --alrt 1000 \
        -T "$thread_count" \
        -seed 1032026 \
        --prefix "$iqtree_prefix" \
        -redo
fi

if [[ ! -s "${iqtree_prefix}.treefile" ]] ||
   [[ ! -s "${iqtree_prefix}.contree" ]]; then
    echo "ERROR: IQ-TREE did not create the expected tree files." >&2
    exit 1
fi

cp \
    "${iqtree_prefix}.treefile" \
    "$tree_directory/ecoli_core_snp_unfiltered.treefile"

cp \
    "${iqtree_prefix}.contree" \
    "$tree_directory/ecoli_core_snp_unfiltered.contree"

echo "PHYLOGENETIC WORKFLOW COMPLETE"
echo "Study isolates: $study_count"
echo "Distance matrix: $table_directory/core_snp_distances.tsv"
echo "Tree: $tree_directory/ecoli_core_snp_unfiltered.treefile"
