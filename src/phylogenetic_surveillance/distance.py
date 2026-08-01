"""Validate, summarize, and visualize SNP-distance matrices."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


def load_snp_distance_matrix(
    path: str | Path,
) -> pd.DataFrame:
    """Load and validate a square snp-dists TSV matrix."""

    matrix_path = Path(path)

    if not matrix_path.is_file():
        raise FileNotFoundError(
            f"SNP-distance matrix does not exist: {matrix_path}"
        )

    matrix = pd.read_csv(
        matrix_path,
        sep="\t",
        index_col=0,
    )

    matrix.index = matrix.index.astype(str)
    matrix.columns = matrix.columns.astype(str)

    if matrix.empty:
        raise ValueError("SNP-distance matrix is empty.")

    if matrix.shape[0] != matrix.shape[1]:
        raise ValueError(
            f"SNP-distance matrix must be square; "
            f"found shape {matrix.shape}."
        )

    if matrix.index.duplicated().any():
        raise ValueError(
            "SNP-distance matrix contains duplicate row identifiers."
        )

    if matrix.columns.duplicated().any():
        raise ValueError(
            "SNP-distance matrix contains duplicate column identifiers."
        )

    row_accessions = set(matrix.index)
    column_accessions = set(matrix.columns)

    if row_accessions != column_accessions:
        raise ValueError(
            "SNP-distance row and column identifiers do not match."
        )

    matrix = matrix.loc[matrix.index, matrix.index]

    matrix = matrix.apply(
        pd.to_numeric,
        errors="raise",
    )

    values = matrix.to_numpy(dtype=float)

    if not np.isfinite(values).all():
        raise ValueError(
            "SNP-distance matrix contains missing or infinite values."
        )

    if (values < 0).any():
        raise ValueError(
            "SNP distances cannot be negative."
        )

    if not np.allclose(values, values.T):
        raise ValueError(
            "SNP-distance matrix is not symmetric."
        )

    if not np.allclose(np.diag(values), 0):
        raise ValueError(
            "SNP-distance matrix diagonal must contain only zeros."
        )

    if not np.allclose(values, np.round(values)):
        raise ValueError(
            "SNP-distance matrix must contain integer counts."
        )

    matrix = matrix.astype(int)
    matrix.index.name = "accession"
    matrix.columns.name = None

    return matrix


def closest_isolate_pairs(
    matrix: pd.DataFrame,
    limit: int = 10,
) -> pd.DataFrame:
    """Return the closest unique isolate pairs."""

    if limit < 1:
        raise ValueError("Limit must be at least one.")

    records: list[dict[str, object]] = []
    accessions = list(matrix.index)

    for row_index, accession_a in enumerate(accessions):
        for accession_b in accessions[row_index + 1:]:
            records.append(
                {
                    "accession_a": accession_a,
                    "accession_b": accession_b,
                    "snp_distance": int(
                        matrix.loc[accession_a, accession_b]
                    ),
                }
            )

    pairs = pd.DataFrame.from_records(records)

    return (
        pairs.sort_values(
            by=[
                "snp_distance",
                "accession_a",
                "accession_b",
            ]
        )
        .head(limit)
        .reset_index(drop=True)
    )


def save_distance_heatmap(
    matrix: pd.DataFrame,
    output_path: str | Path,
) -> Path:
    """Save a labeled SNP-distance heatmap."""

    destination = Path(output_path)
    destination.parent.mkdir(parents=True, exist_ok=True)

    sns.set_theme(
        context="notebook",
        style="white",
    )

    figure, axis = plt.subplots(
        figsize=(12, 10),
    )

    sns.heatmap(
        matrix,
        cmap="YlGnBu",
        annot=True,
        fmt=",d",
        linewidths=0.5,
        linecolor="white",
        square=True,
        cbar_kws={
            "label": "Pairwise core-SNP distance",
            "shrink": 0.75,
        },
        ax=axis,
    )

    axis.set_title(
        "Pairwise core-SNP distances",
        fontsize=15,
        pad=16,
        weight="bold",
    )

    axis.set_xlabel("Assembly accession")
    axis.set_ylabel("Assembly accession")

    axis.tick_params(
        axis="x",
        rotation=45,
        labelsize=8,
    )

    axis.tick_params(
        axis="y",
        rotation=0,
        labelsize=8,
    )

    figure.tight_layout()

    figure.savefig(
        destination,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(figure)

    return destination