import sqlite3

import pandas as pd
import pytest

from phylogenetic_surveillance.database import (
    connect_database,
    initialize_schema,
    replace_analysis_dataset,
)


def build_test_data():
    metadata = pd.DataFrame(
        {
            "accession": ["A", "B"],
            "organism": [
                "Escherichia coli",
                "Escherichia coli",
            ],
            "collection_date": ["2024", "2025"],
            "country": ["Bangladesh", "USA"],
            "source": ["stool", "environment"],
        }
    )

    core_statistics = pd.DataFrame(
        {
            "accession": ["A", "B"],
            "reference_length": [1000, 1000],
            "aligned_length": [900, 850],
            "aligned_percent": [90.0, 85.0],
            "unaligned_length": [80, 100],
            "variant_count": [10, 20],
            "heterogeneous_sites": [2, 3],
            "masked_length": [0, 0],
            "low_coverage_length": [20, 50],
        }
    )

    distance_matrix = pd.DataFrame(
        [
            [0, 15],
            [15, 0],
        ],
        index=["A", "B"],
        columns=["A", "B"],
    )

    return (
        metadata,
        core_statistics,
        distance_matrix,
    )


def test_replace_analysis_dataset(tmp_path):
    database_path = (
        tmp_path
        / "analysis.db"
    )

    metadata, statistics, matrix = build_test_data()

    with connect_database(database_path) as connection:
        initialize_schema(connection)

        replace_analysis_dataset(
            connection,
            metadata,
            statistics,
            matrix,
        )

        isolate_count = connection.execute(
            "SELECT COUNT(*) FROM isolates"
        ).fetchone()[0]

        quality_count = connection.execute(
            "SELECT COUNT(*) FROM alignment_quality"
        ).fetchone()[0]

        distance = connection.execute(
            """
            SELECT snp_distance
            FROM snp_distances
            WHERE accession_a = 'A'
              AND accession_b = 'B'
            """
        ).fetchone()[0]

    assert isolate_count == 2
    assert quality_count == 2
    assert distance == 15


def test_foreign_key_enforcement(tmp_path):
    database_path = (
        tmp_path
        / "analysis.db"
    )

    with connect_database(database_path) as connection:
        initialize_schema(connection)

        with pytest.raises(
            sqlite3.IntegrityError
        ):
            connection.execute(
                """
                INSERT INTO alignment_quality (
                    accession,
                    reference_length,
                    aligned_length,
                    aligned_percent,
                    unaligned_length,
                    variant_count,
                    heterogeneous_sites,
                    low_coverage_length
                )
                VALUES (
                    'MISSING',
                    1000,
                    900,
                    90,
                    80,
                    10,
                    2,
                    20
                )
                """
            )