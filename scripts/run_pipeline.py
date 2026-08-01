"""Run the completed Python phylogenetic analysis workflow."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from phylogenetic_surveillance.alignment import (
    load_core_statistics,
)
from phylogenetic_surveillance.database import (
    connect_database,
    initialize_schema,
    replace_analysis_dataset,
)
from phylogenetic_surveillance.distance import (
    closest_isolate_pairs,
    load_snp_distance_matrix,
    save_distance_heatmap,
)
from phylogenetic_surveillance.fasta import (
    build_genome_manifest,
)
from phylogenetic_surveillance.metadata import (
    load_metadata,
)
from phylogenetic_surveillance.reporting import (
    write_phylogenetic_report,
)
from phylogenetic_surveillance.tree import (
    load_phylogenetic_tree,
    save_tree_figure,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__,
    )

    parser.add_argument(
        "--metadata",
        default="data/raw/metadata.tsv",
    )

    parser.add_argument(
        "--genome-directory",
        default="data/raw/ncbi_dataset/data",
    )

    parser.add_argument(
        "--core-statistics",
        default="data/interim/alignments/core.txt",
    )

    parser.add_argument(
        "--distance-matrix",
        default="outputs/tables/core_snp_distances.tsv",
    )

    parser.add_argument(
        "--alignment",
        default=(
            "data/interim/alignments/"
            "core.study.varsites.aln"
        ),
    )

    parser.add_argument(
        "--tree",
        default=(
            "outputs/trees/"
            "ecoli_core_snp_unfiltered.treefile"
        ),
    )

    parser.add_argument(
        "--iqtree-report",
        default=(
            "data/processed/iqtree/"
            "ecoli_core_snp_unfiltered.iqtree"
        ),
    )

    parser.add_argument(
        "--database",
        default=(
            "data/processed/"
            "phylogenetic_surveillance.db"
        ),
    )

    parser.add_argument(
        "--output-directory",
        default="outputs",
    )

    return parser.parse_args()


def validate_accessions(
    metadata: pd.DataFrame,
    core_statistics: pd.DataFrame,
    distance_matrix: pd.DataFrame,
) -> set[str]:
    """Ensure every analytical layer contains the same accessions."""

    metadata_accessions = set(
        metadata["accession"].astype(str)
    )

    quality_accessions = set(
        core_statistics["accession"].astype(str)
    )

    distance_accessions = set(
        distance_matrix.index.astype(str)
    )

    if metadata_accessions != quality_accessions:
        raise ValueError(
            "Metadata and core-statistics accessions differ."
        )

    if metadata_accessions != distance_accessions:
        raise ValueError(
            "Metadata and distance-matrix accessions differ."
        )

    return metadata_accessions


def build_distance_summary(
    matrix: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize unique pairwise SNP distances."""

    values = matrix.to_numpy()

    unique_distances = values[
        np.triu_indices_from(
            values,
            k=1,
        )
    ]

    return pd.DataFrame(
        [
            {
                "isolate_count": len(matrix),
                "unique_pair_count": len(unique_distances),
                "minimum_snp_distance": int(
                    unique_distances.min()
                ),
                "median_snp_distance": float(
                    np.median(unique_distances)
                ),
                "maximum_snp_distance": int(
                    unique_distances.max()
                ),
            }
        ]
    )


def add_pair_metadata(
    pairs: pd.DataFrame,
    metadata: pd.DataFrame,
) -> pd.DataFrame:
    """Attach geographic metadata to closest-pair results."""

    country_by_accession = {
        str(row.accession): row.country
        for row in metadata.itertuples(index=False)
    }

    result = pairs.copy()

    result.insert(
        1,
        "country_a",
        result["accession_a"].map(
            country_by_accession
        ),
    )

    result.insert(
        3,
        "country_b",
        result["accession_b"].map(
            country_by_accession
        ),
    )

    return result


def main() -> None:
    args = parse_args()

    output_directory = Path(
        args.output_directory
    )

    table_directory = (
        output_directory
        / "tables"
    )

    figure_directory = (
        output_directory
        / "figures"
    )

    report_directory = (
        output_directory
        / "reports"
    )

    for directory in [
        table_directory,
        figure_directory,
        report_directory,
    ]:
        directory.mkdir(
            parents=True,
            exist_ok=True,
        )

    metadata = load_metadata(
        args.metadata
    )

    genome_manifest = build_genome_manifest(
        metadata,
        args.genome_directory,
    )

    core_statistics = load_core_statistics(
        args.core_statistics
    )

    distance_matrix = load_snp_distance_matrix(
        args.distance_matrix
    )

    expected_accessions = validate_accessions(
        metadata,
        core_statistics,
        distance_matrix,
    )

    tree = load_phylogenetic_tree(
        args.tree,
        expected_accessions=expected_accessions,
        midpoint_root=True,
    )

    closest_pairs = closest_isolate_pairs(
        distance_matrix,
        limit=10,
    )

    enriched_pairs = add_pair_metadata(
        closest_pairs,
        metadata,
    )

    distance_summary = build_distance_summary(
        distance_matrix
    )

    core_statistics.to_csv(
        table_directory
        / "alignment_quality.csv",
        index=False,
    )

    enriched_pairs.to_csv(
        table_directory
        / "closest_isolate_pairs.csv",
        index=False,
    )

    distance_summary.to_csv(
        table_directory
        / "distance_summary.csv",
        index=False,
    )

    save_distance_heatmap(
        distance_matrix,
        figure_directory
        / "core_snp_distance_heatmap.png",
    )

    save_tree_figure(
        tree,
        metadata,
        figure_directory
        / "core_snp_phylogenetic_tree.png",
    )

    with connect_database(
        args.database
    ) as connection:
        initialize_schema(connection)

        replace_analysis_dataset(
            connection,
            metadata,
            core_statistics,
            distance_matrix,
        )

    report_path = write_phylogenetic_report(
        metadata=metadata,
        core_statistics=core_statistics,
        distance_matrix=distance_matrix,
        closest_pairs=closest_pairs,
        alignment_path=args.alignment,
        iqtree_report_path=args.iqtree_report,
        output_path=(
            report_directory
            / "phylogenetic_surveillance_report.md"
        ),
    )

    print("Phylogenetic analysis completed successfully.")
    print(
        f"Validated genomes: {len(genome_manifest)}"
    )
    print(
        f"Tree terminals: {len(tree.get_terminals())}"
    )
    print(
        "Minimum SNP distance: "
        f"{distance_summary.loc[0, 'minimum_snp_distance']}"
    )
    print(
        "Maximum SNP distance: "
        f"{distance_summary.loc[0, 'maximum_snp_distance']}"
    )
    print(
        f"Database: {Path(args.database).resolve()}"
    )
    print(
        f"Report: {report_path.resolve()}"
    )


if __name__ == "__main__":
    main()