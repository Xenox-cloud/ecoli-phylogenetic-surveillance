"""SQLite persistence for phylogenetic surveillance results."""

from __future__ import annotations

import sqlite3
from pathlib import Path

import pandas as pd


SCHEMA = """
CREATE TABLE IF NOT EXISTS isolates (
    accession TEXT PRIMARY KEY,
    organism TEXT,
    collection_date TEXT,
    country TEXT,
    source TEXT
);

CREATE TABLE IF NOT EXISTS alignment_quality (
    accession TEXT PRIMARY KEY,
    reference_length INTEGER NOT NULL CHECK (reference_length > 0),
    aligned_length INTEGER NOT NULL CHECK (aligned_length >= 0),
    aligned_percent REAL NOT NULL CHECK (
        aligned_percent >= 0 AND aligned_percent <= 100
    ),
    unaligned_length INTEGER NOT NULL CHECK (unaligned_length >= 0),
    variant_count INTEGER NOT NULL CHECK (variant_count >= 0),
    heterogeneous_sites INTEGER NOT NULL CHECK (
        heterogeneous_sites >= 0
    ),
    low_coverage_length INTEGER NOT NULL CHECK (
        low_coverage_length >= 0
    ),
    FOREIGN KEY (accession)
        REFERENCES isolates(accession)
        ON DELETE CASCADE
);

CREATE TABLE IF NOT EXISTS snp_distances (
    accession_a TEXT NOT NULL,
    accession_b TEXT NOT NULL,
    snp_distance INTEGER NOT NULL CHECK (snp_distance >= 0),
    PRIMARY KEY (accession_a, accession_b),
    CHECK (accession_a < accession_b),
    FOREIGN KEY (accession_a)
        REFERENCES isolates(accession)
        ON DELETE CASCADE,
    FOREIGN KEY (accession_b)
        REFERENCES isolates(accession)
        ON DELETE CASCADE
);

CREATE INDEX IF NOT EXISTS idx_isolates_country
    ON isolates(country);

CREATE INDEX IF NOT EXISTS idx_alignment_quality_percent
    ON alignment_quality(aligned_percent);

CREATE INDEX IF NOT EXISTS idx_snp_distances_distance
    ON snp_distances(snp_distance);
"""


def connect_database(
    path: str | Path,
) -> sqlite3.Connection:
    """Open SQLite with foreign-key enforcement enabled."""

    database_path = Path(path)

    database_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    connection = sqlite3.connect(
        database_path
    )

    connection.execute(
        "PRAGMA foreign_keys = ON"
    )

    return connection


def initialize_schema(
    connection: sqlite3.Connection,
) -> None:
    """Create the project tables and indexes."""

    connection.executescript(SCHEMA)
    connection.commit()


def _database_value(value: object) -> object:
    """Convert Pandas and NumPy values into SQLite-safe values."""

    if pd.isna(value):
        return None

    if hasattr(value, "item"):
        try:
            return value.item()
        except ValueError:
            pass

    if isinstance(value, pd.Timestamp):
        return value.isoformat()

    return value


def replace_analysis_dataset(
    connection: sqlite3.Connection,
    metadata: pd.DataFrame,
    core_statistics: pd.DataFrame,
    distance_matrix: pd.DataFrame,
) -> None:
    """Transactionally replace all linked analytical records."""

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
            "Metadata and alignment-quality accessions do not match."
        )

    if metadata_accessions != distance_accessions:
        raise ValueError(
            "Metadata and SNP-distance accessions do not match."
        )

    isolate_rows = [
        (
            str(row.accession),
            _database_value(row.organism),
            _database_value(row.collection_date),
            _database_value(row.country),
            _database_value(row.source),
        )
        for row in metadata.itertuples(index=False)
    ]

    quality_rows = [
        (
            str(row.accession),
            int(row.reference_length),
            int(row.aligned_length),
            float(row.aligned_percent),
            int(row.unaligned_length),
            int(row.variant_count),
            int(row.heterogeneous_sites),
            int(row.low_coverage_length),
        )
        for row in core_statistics.itertuples(index=False)
    ]

    distance_rows: list[
        tuple[str, str, int]
    ] = []

    accessions = list(
        distance_matrix.index.astype(str)
    )

    for row_index, accession_a in enumerate(accessions):
        for accession_b in accessions[row_index + 1:]:
            first, second = sorted(
                [
                    accession_a,
                    accession_b,
                ]
            )

            distance_rows.append(
                (
                    first,
                    second,
                    int(
                        distance_matrix.loc[
                            accession_a,
                            accession_b,
                        ]
                    ),
                )
            )

    with connection:
        connection.execute(
            "DELETE FROM isolates"
        )

        connection.executemany(
            """
            INSERT INTO isolates (
                accession,
                organism,
                collection_date,
                country,
                source
            )
            VALUES (?, ?, ?, ?, ?)
            """,
            isolate_rows,
        )

        connection.executemany(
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
            VALUES (?, ?, ?, ?, ?, ?, ?, ?)
            """,
            quality_rows,
        )

        connection.executemany(
            """
            INSERT INTO snp_distances (
                accession_a,
                accession_b,
                snp_distance
            )
            VALUES (?, ?, ?)
            """,
            distance_rows,
        )