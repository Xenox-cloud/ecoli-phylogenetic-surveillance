"""Load and normalize NCBI assembly metadata."""

from __future__ import annotations

from pathlib import Path

import pandas as pd


REQUIRED_COLUMNS = {
    "accession",
    "organism",
    "collection_date",
    "country",
    "source",
}

NCBI_COLUMN_ALIASES = {
    "Assembly Accession": "accession",
    "Organism Name": "organism",
    "Assembly BioSample Collection date": "collection_date",
    "Assembly BioSample Geographic location": "country",
    "Assembly BioSample Isolation source": "source",
}

MISSING_TOKENS = {
    "",
    "missing",
    "unknown",
    "not available",
    "not applicable",
    "not provided",
    "na",
    "n/a",
}


def _normalize_missing_value(value: object) -> object:
    """Convert common textual missing-value markers to pandas NA."""

    if pd.isna(value):
        return pd.NA

    text = str(value).strip()

    if text.lower() in MISSING_TOKENS:
        return pd.NA

    return text


def load_metadata(path: str | Path) -> pd.DataFrame:
    """Load, validate, and normalize an NCBI metadata TSV file.

    The returned table always contains stable internal column names,
    regardless of the longer display names produced by NCBI dataformat.
    """

    metadata_path = Path(path)

    if not metadata_path.is_file():
        raise FileNotFoundError(
            f"Metadata file does not exist: {metadata_path}"
        )

    frame = pd.read_csv(
        metadata_path,
        sep="\t",
        dtype=str,
        encoding="utf-8-sig",
    )

    frame = frame.rename(columns=NCBI_COLUMN_ALIASES)

    missing_columns = REQUIRED_COLUMNS.difference(frame.columns)

    if missing_columns:
        raise ValueError(
            f"Missing metadata columns: {sorted(missing_columns)}"
        )

    frame = frame[
        [
            "accession",
            "organism",
            "collection_date",
            "country",
            "source",
        ]
    ].copy()

    for column in frame.columns:
        frame[column] = frame[column].map(_normalize_missing_value)

    if frame["accession"].isna().any():
        raise ValueError("Metadata contains an empty accession.")

    if frame["accession"].duplicated().any():
        duplicates = sorted(
            frame.loc[
                frame["accession"].duplicated(keep=False),
                "accession",
            ].unique()
        )

        raise ValueError(
            f"Metadata contains duplicate accessions: {duplicates}"
        )

    frame["collection_date_parsed"] = pd.to_datetime(
        frame["collection_date"],
        format="mixed",
        errors="coerce",
    )

    return frame.reset_index(drop=True)