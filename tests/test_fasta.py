from pathlib import Path

import pandas as pd
import pytest

from phylogenetic_surveillance.fasta import (
    GenomeRecord,
    build_genome_manifest,
)


def test_build_genome_manifest_resolves_ncbi_layout(tmp_path):
    genome_root = tmp_path / "ncbi_dataset" / "data"
    accession = "GCF_000001.1"
    accession_directory = genome_root / accession

    accession_directory.mkdir(parents=True)

    genome_path = (
        accession_directory
        / "GCF_000001.1_ASM1v1_genomic.fna"
    )

    genome_path.write_text(
        ">chromosome\nACGTACGT\n",
        encoding="utf-8",
    )

    metadata = pd.DataFrame(
        {"accession": [accession]}
    )

    records = build_genome_manifest(
        metadata,
        genome_root,
    )

    assert len(records) == 1
    assert isinstance(records[0], GenomeRecord)
    assert records[0].accession == accession
    assert records[0].fasta_path == genome_path.resolve()
    assert records[0].size_bytes > 0


def test_build_genome_manifest_rejects_missing_genome(tmp_path):
    genome_root = tmp_path / "genomes"
    genome_root.mkdir()

    metadata = pd.DataFrame(
        {"accession": ["GCF_999999.1"]}
    )

    with pytest.raises(FileNotFoundError, match="No genome FASTA"):
        build_genome_manifest(
            metadata,
            genome_root,
        )


def test_build_genome_manifest_rejects_multiple_genomes(tmp_path):
    genome_root = tmp_path / "genomes"
    accession_directory = genome_root / "GCF_000001.1"

    accession_directory.mkdir(parents=True)

    (accession_directory / "first_genomic.fna").write_text(
        ">first\nACGT\n",
        encoding="utf-8",
    )

    (accession_directory / "second_genomic.fna").write_text(
        ">second\nACGT\n",
        encoding="utf-8",
    )

    metadata = pd.DataFrame(
        {"accession": ["GCF_000001.1"]}
    )

    with pytest.raises(ValueError, match="found 2"):
        build_genome_manifest(
            metadata,
            genome_root,
        )