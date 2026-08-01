import pytest

from phylogenetic_surveillance.alignment import (
    load_core_statistics,
)


def test_load_core_statistics(tmp_path):
    statistics_path = tmp_path / "core.txt"

    statistics_path.write_text(
        "ID LENGTH ALIGNED UNALIGNED VARIANT HET MASKED LOWCOV\n"
        "A 1000 900 80 40 2 0 20\n"
        "B 1000 850 100 50 3 0 50\n"
        "Reference 1000 1000 0 0 0 0 0\n",
        encoding="utf-8",
    )

    frame = load_core_statistics(
        statistics_path
    )

    assert list(frame["accession"]) == ["A", "B"]
    assert frame.loc[0, "aligned_percent"] == 90
    assert frame.loc[1, "aligned_percent"] == 85
    assert "Reference" not in set(frame["accession"])


def test_load_core_statistics_can_include_reference(tmp_path):
    statistics_path = tmp_path / "core.txt"

    statistics_path.write_text(
        "ID LENGTH ALIGNED UNALIGNED VARIANT HET MASKED LOWCOV\n"
        "A 1000 900 80 40 2 0 20\n"
        "Reference 1000 1000 0 0 0 0 0\n",
        encoding="utf-8",
    )

    frame = load_core_statistics(
        statistics_path,
        include_reference=True,
    )

    assert len(frame) == 2
    assert "Reference" in set(frame["accession"])


def test_rejects_aligned_length_above_reference(tmp_path):
    statistics_path = tmp_path / "core.txt"

    statistics_path.write_text(
        "ID LENGTH ALIGNED UNALIGNED VARIANT HET MASKED LOWCOV\n"
        "A 1000 1100 0 40 2 0 20\n",
        encoding="utf-8",
    )

    with pytest.raises(
        ValueError,
        match="cannot exceed",
    ):
        load_core_statistics(
            statistics_path
        )