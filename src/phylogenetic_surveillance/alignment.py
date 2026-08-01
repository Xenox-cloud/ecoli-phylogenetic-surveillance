"""Validate and summarize Snippy core-alignment statistics."""

from __future__ import annotations

from pathlib import Path

import pandas as pd


REQUIRED_CORE_COLUMNS = {
    "ID",
    "LENGTH",
    "ALIGNED",
    "UNALIGNED",
    "VARIANT",
    "HET",
    "MASKED",
    "LOWCOV",
}

NUMERIC_CORE_COLUMNS = [
    "LENGTH",
    "ALIGNED",
    "UNALIGNED",
    "VARIANT",
    "HET",
    "MASKED",
    "LOWCOV",
]


def load_core_statistics(
    path: str | Path,
    include_reference: bool = False,
) -> pd.DataFrame:
    """Load and validate the summary created by snippy-core."""

    statistics_path = Path(path)

    if not statistics_path.is_file():
        raise FileNotFoundError(
            f"Core statistics file does not exist: "
            f"{statistics_path}"
        )

    frame = pd.read_csv(
        statistics_path,
        sep=r"\s+",
        dtype={"ID": str},
    )

    missing_columns = REQUIRED_CORE_COLUMNS.difference(
        frame.columns
    )

    if missing_columns:
        raise ValueError(
            "Core statistics are missing columns: "
            f"{sorted(missing_columns)}"
        )

    if frame.empty:
        raise ValueError(
            "Core statistics file is empty."
        )

    if frame["ID"].duplicated().any():
        raise ValueError(
            "Core statistics contain duplicate identifiers."
        )

    for column in NUMERIC_CORE_COLUMNS:
        frame[column] = pd.to_numeric(
            frame[column],
            errors="raise",
        )

        if (frame[column] < 0).any():
            raise ValueError(
                f"Core statistics contain negative {column} values."
            )

    if (frame["ALIGNED"] > frame["LENGTH"]).any():
        raise ValueError(
            "Aligned length cannot exceed reference length."
        )

    frame["aligned_percent"] = (
        frame["ALIGNED"]
        / frame["LENGTH"]
        * 100
    )

    frame["unaligned_percent"] = (
        frame["UNALIGNED"]
        / frame["LENGTH"]
        * 100
    )

    frame["low_coverage_percent"] = (
        frame["LOWCOV"]
        / frame["LENGTH"]
        * 100
    )

    frame = frame.rename(
        columns={
            "ID": "accession",
            "LENGTH": "reference_length",
            "ALIGNED": "aligned_length",
            "UNALIGNED": "unaligned_length",
            "VARIANT": "variant_count",
            "HET": "heterogeneous_sites",
            "MASKED": "masked_length",
            "LOWCOV": "low_coverage_length",
        }
    )

    if not include_reference:
        frame = frame.loc[
            frame["accession"] != "Reference"
        ].copy()

    return frame.reset_index(drop=True)