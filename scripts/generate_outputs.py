"""Generate SNP-distance and phylogenetic outputs."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from phylogenetic_surveillance.distance import (
    closest_isolate_pairs,
    load_snp_distance_matrix,
    save_distance_heatmap,
)
from phylogenetic_surveillance.metadata import load_metadata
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
        "--distance-matrix",
        default="outputs/tables/core_snp_distances.tsv",
    )

    parser.add_argument(
        "--tree",
        default=(
            "outputs/trees/"
            "ecoli_core_snp_unfiltered.treefile"
        ),
    )

    parser.add_argument(
        "--output-directory",
        default="outputs",
    )

    return parser.parse_args()


def validate_accessions(
    metadata: pd.DataFrame,
    matrix: pd.DataFrame,
) -> None:
    """Ensure metadata and distance records describe the same isolates."""

    metadata_accessions = set(
        metadata["accession"].astype(str)
    )

    matrix_accessions = set(
        matrix.index.astype(str)
    )

    missing_from_matrix = sorted(
        metadata_accessions - matrix_accessions
    )

    missing_from_metadata = sorted(
        matrix_accessions - metadata_accessions
    )

    if missing_from_matrix or missing_from_metadata:
        raise ValueError(
            "Metadata and SNP-distance accessions do not match. "
            f"Missing from matrix: {missing_from_matrix}; "
            f"missing from metadata: {missing_from_metadata}"
        )


def enrich_pairs_with_metadata(
    pairs: pd.DataFrame,
    metadata: pd.DataFrame,
) -> pd.DataFrame:
    """Attach country information to both isolates in each pair."""

    country_lookup = (
        metadata[
            [
                "accession",
                "country",
            ]
        ]
        .copy()
        .rename(
            columns={
                "accession": "accession_a",
                "country": "country_a",
            }
        )
    )

    result = pairs.merge(
        country_lookup,
        on="accession_a",
        how="left",
        validate="many_to_one",
    )

    country_lookup_b = country_lookup.rename(
        columns={
            "accession_a": "accession_b",
            "country_a": "country_b",
        }
    )

    result = result.merge(
        country_lookup_b,
        on="accession_b",
        how="left",
        validate="many_to_one",
    )

    return result[
        [
            "accession_a",
            "country_a",
            "accession_b",
            "country_b",
            "snp_distance",
        ]
    ]


def build_distance_summary(
    matrix: pd.DataFrame,
) -> pd.DataFrame:
    """Calculate descriptive statistics from unique isolate pairs."""

    values = matrix.to_numpy()

    upper_triangle = values[
        np.triu_indices_from(
            values,
            k=1,
        )
    ]

    return pd.DataFrame(
        [
            {
                "isolate_count": len(matrix),
                "unique_pair_count": len(upper_triangle),
                "minimum_snp_distance": int(
                    upper_triangle.min()
                ),
                "median_snp_distance": float(
                    np.median(upper_triangle)
                ),
                "maximum_snp_distance": int(
                    upper_triangle.max()
                ),
            }
        ]
    )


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

    table_directory.mkdir(
        parents=True,
        exist_ok=True,
    )

    figure_directory.mkdir(
        parents=True,
        exist_ok=True,
    )

    metadata = load_metadata(
        args.metadata
    )

    matrix = load_snp_distance_matrix(
        args.distance_matrix
    )

    validate_accessions(
        metadata,
        matrix,
    )

    expected_accessions = set(
        metadata["accession"].astype(str)
    )

    tree = load_phylogenetic_tree(
        args.tree,
        expected_accessions=expected_accessions,
        midpoint_root=True,
    )

    closest_pairs = closest_isolate_pairs(
        matrix,
        limit=10,
    )

    enriched_pairs = enrich_pairs_with_metadata(
        closest_pairs,
        metadata,
    )

    distance_summary = build_distance_summary(
        matrix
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
        matrix,
        figure_directory
        / "core_snp_distance_heatmap.png",
    )

    save_tree_figure(
        tree,
        metadata,
        figure_directory
        / "core_snp_phylogenetic_tree.png",
    )

    print("Analysis completed successfully.")
    print(
        f"Isolates: {len(matrix)}"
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
        f"Outputs: {output_directory.resolve()}"
    )


if __name__ == "__main__":
    main()