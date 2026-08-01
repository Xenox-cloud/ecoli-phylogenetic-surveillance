import pandas as pd
import pytest

from phylogenetic_surveillance.distance import (
    closest_isolate_pairs,
    load_snp_distance_matrix,
    save_distance_heatmap,
)


def test_load_snp_distance_matrix(tmp_path):
    matrix_path = tmp_path / "distances.tsv"

    matrix_path.write_text(
        "snp-dists\tA\tB\tC\n"
        "A\t0\t5\t20\n"
        "B\t5\t0\t18\n"
        "C\t20\t18\t0\n",
        encoding="utf-8",
    )

    matrix = load_snp_distance_matrix(matrix_path)

    assert matrix.shape == (3, 3)
    assert matrix.loc["A", "B"] == 5
    assert matrix.loc["B", "A"] == 5


def test_rejects_asymmetric_matrix(tmp_path):
    matrix_path = tmp_path / "distances.tsv"

    matrix_path.write_text(
        "snp-dists\tA\tB\n"
        "A\t0\t5\n"
        "B\t7\t0\n",
        encoding="utf-8",
    )

    with pytest.raises(ValueError, match="not symmetric"):
        load_snp_distance_matrix(matrix_path)


def test_closest_isolate_pairs():
    matrix = pd.DataFrame(
        [
            [0, 5, 20],
            [5, 0, 18],
            [20, 18, 0],
        ],
        index=["A", "B", "C"],
        columns=["A", "B", "C"],
    )

    pairs = closest_isolate_pairs(
        matrix,
        limit=2,
    )

    assert list(pairs["snp_distance"]) == [5, 18]
    assert pairs.loc[0, "accession_a"] == "A"
    assert pairs.loc[0, "accession_b"] == "B"


def test_save_distance_heatmap(tmp_path):
    matrix = pd.DataFrame(
        [
            [0, 5],
            [5, 0],
        ],
        index=["A", "B"],
        columns=["A", "B"],
    )

    output_path = (
        tmp_path
        / "figures"
        / "distance_heatmap.png"
    )

    result = save_distance_heatmap(
        matrix,
        output_path,
    )

    assert result == output_path
    assert output_path.is_file()
    assert output_path.stat().st_size > 0