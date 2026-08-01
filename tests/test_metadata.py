import pandas as pd
import pytest

from phylogenetic_surveillance.metadata import load_metadata


def test_load_metadata_normalizes_ncbi_columns(tmp_path):
    metadata_path = tmp_path / "metadata.tsv"

    metadata_path.write_text(
        "Assembly Accession\t"
        "Organism Name\t"
        "Assembly BioSample Collection date\t"
        "Assembly BioSample Geographic location\t"
        "Assembly BioSample Isolation source\n"
        "GCF_000001.1\t"
        "Escherichia coli\t"
        "2024-01-15\t"
        "Bangladesh: Dhaka\t"
        "human stool\n",
        encoding="utf-8",
    )

    frame = load_metadata(metadata_path)

    assert list(frame["accession"]) == ["GCF_000001.1"]
    assert frame.loc[0, "country"] == "Bangladesh: Dhaka"
    assert frame.loc[0, "source"] == "human stool"
    assert frame.loc[0, "collection_date_parsed"] == pd.Timestamp(
        "2024-01-15"
    )


def test_load_metadata_rejects_duplicate_accessions(tmp_path):
    metadata_path = tmp_path / "metadata.tsv"

    metadata_path.write_text(
        "accession\torganism\tcollection_date\tcountry\tsource\n"
        "GCF_000001.1\tEscherichia coli\t2024\tBangladesh\tstool\n"
        "GCF_000001.1\tEscherichia coli\t2024\tBangladesh\tstool\n",
        encoding="utf-8",
    )

    with pytest.raises(ValueError, match="duplicate accessions"):
        load_metadata(metadata_path)


def test_load_metadata_normalizes_missing_values(tmp_path):
    metadata_path = tmp_path / "metadata.tsv"

    metadata_path.write_text(
        "accession\torganism\tcollection_date\tcountry\tsource\n"
        "GCF_000001.1\tEscherichia coli\tmissing\tunknown\tNA\n",
        encoding="utf-8",
    )

    frame = load_metadata(metadata_path)

    assert pd.isna(frame.loc[0, "collection_date"])
    assert pd.isna(frame.loc[0, "country"])
    assert pd.isna(frame.loc[0, "source"])