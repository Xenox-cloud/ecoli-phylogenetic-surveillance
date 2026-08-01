import pandas as pd
import pytest

from phylogenetic_surveillance.tree import (
    load_phylogenetic_tree,
    save_tree_figure,
)


def test_load_phylogenetic_tree(tmp_path):
    tree_path = tmp_path / "tree.newick"

    tree_path.write_text(
        "((A:0.1,B:0.1)100:0.2,C:0.3);\n",
        encoding="utf-8",
    )

    tree = load_phylogenetic_tree(
        tree_path,
        expected_accessions={"A", "B", "C"},
    )

    assert {
        terminal.name
        for terminal in tree.get_terminals()
    } == {"A", "B", "C"}


def test_tree_rejects_unexpected_accession(tmp_path):
    tree_path = tmp_path / "tree.newick"

    tree_path.write_text(
        "(A:0.1,B:0.2);\n",
        encoding="utf-8",
    )

    with pytest.raises(
        ValueError,
        match="do not match metadata",
    ):
        load_phylogenetic_tree(
            tree_path,
            expected_accessions={"A", "C"},
        )


def test_save_tree_figure(tmp_path):
    tree_path = tmp_path / "tree.newick"

    tree_path.write_text(
        "((A:0.1,B:0.1)100:0.2,C:0.3);\n",
        encoding="utf-8",
    )

    tree = load_phylogenetic_tree(tree_path)

    metadata = pd.DataFrame(
        {
            "accession": ["A", "B", "C"],
            "country": [
                "Bangladesh: Dhaka",
                "Bangladesh",
                "USA",
            ],
        }
    )

    output_path = (
        tmp_path
        / "figures"
        / "tree.png"
    )

    result = save_tree_figure(
        tree,
        metadata,
        output_path,
    )

    assert result == output_path
    assert output_path.is_file()
    assert output_path.stat().st_size > 0