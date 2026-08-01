"""Resolve assembly accessions to genome FASTA files."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import pandas as pd


@dataclass(frozen=True, slots=True)
class GenomeRecord:
    """A validated link between an accession and its FASTA file."""

    accession: str
    fasta_path: Path
    size_bytes: int


def _find_genome(
    genome_directory: Path,
    accession: str,
) -> Path:
    """Locate exactly one genome FASTA for an assembly accession."""

    accession_directory = genome_directory / accession

    candidates: list[Path] = []

    if accession_directory.is_dir():
        candidates.extend(
            accession_directory.rglob("*_genomic.fna")
        )

    direct_file = genome_directory / f"{accession}.fna"

    if direct_file.is_file():
        candidates.append(direct_file)

    candidates = sorted(
        {
            candidate.resolve()
            for candidate in candidates
            if candidate.is_file()
        }
    )

    if not candidates:
        raise FileNotFoundError(
            f"No genome FASTA found for accession {accession} "
            f"inside {genome_directory}"
        )

    if len(candidates) > 1:
        paths = [str(candidate) for candidate in candidates]

        raise ValueError(
            f"Expected one genome FASTA for {accession}, "
            f"but found {len(candidates)}: {paths}"
        )

    genome_path = candidates[0]

    if genome_path.stat().st_size == 0:
        raise ValueError(
            f"Genome FASTA is empty for accession {accession}: "
            f"{genome_path}"
        )

    return genome_path


def build_genome_manifest(
    metadata: pd.DataFrame,
    genome_directory: str | Path,
) -> list[GenomeRecord]:
    """Build a validated accession-to-FASTA manifest."""

    if "accession" not in metadata.columns:
        raise ValueError(
            "Metadata must contain an accession column."
        )

    root = Path(genome_directory)

    if not root.is_dir():
        raise NotADirectoryError(
            f"Genome directory does not exist: {root}"
        )

    accessions = metadata["accession"].dropna().astype(str)

    if accessions.duplicated().any():
        raise ValueError(
            "Cannot build a manifest from duplicate accessions."
        )

    records: list[GenomeRecord] = []

    for accession in accessions:
        genome_path = _find_genome(root, accession)

        records.append(
            GenomeRecord(
                accession=accession,
                fasta_path=genome_path,
                size_bytes=genome_path.stat().st_size,
            )
        )

    return records