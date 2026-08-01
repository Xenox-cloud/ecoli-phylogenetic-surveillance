"""Generate the final phylogenetic surveillance report."""

from pathlib import Path

from phylogenetic_surveillance.alignment import (
    load_core_statistics,
)
from phylogenetic_surveillance.distance import (
    closest_isolate_pairs,
    load_snp_distance_matrix,
)
from phylogenetic_surveillance.metadata import (
    load_metadata,
)
from phylogenetic_surveillance.reporting import (
    write_phylogenetic_report,
)


def main() -> None:
    metadata = load_metadata(
        "data/raw/metadata.tsv"
    )

    core_statistics = load_core_statistics(
        "data/interim/alignments/core.txt"
    )

    distance_matrix = load_snp_distance_matrix(
        "outputs/tables/core_snp_distances.tsv"
    )

    closest_pairs = closest_isolate_pairs(
        distance_matrix,
        limit=10,
    )

    output_path = write_phylogenetic_report(
        metadata=metadata,
        core_statistics=core_statistics,
        distance_matrix=distance_matrix,
        closest_pairs=closest_pairs,
        alignment_path=(
            "data/interim/alignments/"
            "core.study.varsites.aln"
        ),
        iqtree_report_path=(
            "data/processed/iqtree/"
            "ecoli_core_snp_unfiltered.iqtree"
        ),
        output_path=(
            "outputs/reports/"
            "phylogenetic_surveillance_report.md"
        ),
    )

    print(
        f"Report created: {Path(output_path).resolve()}"
    )


if __name__ == "__main__":
    main()