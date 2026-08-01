"""Load, validate, root, and visualize phylogenetic trees."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from Bio import Phylo
from matplotlib.lines import Line2D


def load_phylogenetic_tree(
    path: str | Path,
    expected_accessions: set[str] | None = None,
    midpoint_root: bool = True,
):
    """Load a Newick tree and validate its terminal identifiers."""

    tree_path = Path(path)

    if not tree_path.is_file():
        raise FileNotFoundError(
            f"Tree file does not exist: {tree_path}"
        )

    tree = Phylo.read(
        tree_path,
        "newick",
    )

    terminal_names = [
        terminal.name
        for terminal in tree.get_terminals()
    ]

    if any(name is None for name in terminal_names):
        raise ValueError(
            "Every terminal tree node must have an identifier."
        )

    if len(terminal_names) != len(set(terminal_names)):
        raise ValueError(
            "Tree contains duplicate terminal identifiers."
        )

    if expected_accessions is not None:
        observed = set(terminal_names)

        missing = sorted(expected_accessions - observed)
        unexpected = sorted(observed - expected_accessions)

        if missing or unexpected:
            raise ValueError(
                "Tree terminal identifiers do not match metadata. "
                f"Missing: {missing}; unexpected: {unexpected}"
            )

    if midpoint_root:
        tree.root_at_midpoint()

    return tree


def _base_country(value: object) -> str:
    """Convert values such as 'USA: California' to 'USA'."""

    if pd.isna(value):
        return "Unknown"

    text = str(value).strip()

    if not text:
        return "Unknown"

    return text.split(":", maxsplit=1)[0].strip()


def save_tree_figure(
    tree,
    metadata: pd.DataFrame,
    output_path: str | Path,
) -> Path:
    """Save a midpoint-rooted tree colored by sample country."""

    required_columns = {"accession", "country"}
    missing_columns = required_columns.difference(
        metadata.columns
    )

    if missing_columns:
        raise ValueError(
            f"Missing metadata columns: {sorted(missing_columns)}"
        )

    destination = Path(output_path)
    destination.parent.mkdir(parents=True, exist_ok=True)

    country_by_accession = {
        str(row.accession): _base_country(row.country)
        for row in metadata.itertuples(index=False)
    }

    terminal_names = {
        terminal.name
        for terminal in tree.get_terminals()
    }

    missing_metadata = sorted(
        terminal_names.difference(country_by_accession)
    )

    if missing_metadata:
        raise ValueError(
            "Tree terminals are missing metadata: "
            f"{missing_metadata}"
        )

    countries = sorted(
        {
            country_by_accession[accession]
            for accession in terminal_names
        }
    )

    palette = sns.color_palette(
        "colorblind",
        n_colors=len(countries),
    )

    color_by_country = dict(
        zip(countries, palette)
    )

    figure, axis = plt.subplots(
        figsize=(13, 8),
    )

    def node_label(clade):
        if clade.is_terminal():
            return clade.name

        if clade.name:
            return clade.name

        if clade.confidence is not None:
            return f"{clade.confidence:g}"

        return None

    Phylo.draw(
        tree,
        axes=axis,
        do_show=False,
        label_func=node_label,
        show_confidence=False,
    )

    for text in axis.texts:
        label = text.get_text().strip()

        if label in country_by_accession:
            country = country_by_accession[label]

            text.set_color(
                color_by_country[country]
            )

            text.set_fontweight("bold")

    legend_handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            color="none",
            markerfacecolor=color_by_country[country],
            markeredgecolor=color_by_country[country],
            markersize=8,
            label=country,
        )
        for country in countries
    ]

    axis.legend(
        handles=legend_handles,
        title="Country",
        loc="upper left",
        bbox_to_anchor=(1.01, 1),
        frameon=False,
    )

    axis.set_title(
        "Core-SNP phylogeny of public E. coli assemblies",
        fontsize=15,
        weight="bold",
        pad=16,
    )

    axis.set_xlabel(
        "Substitutions per variable site"
    )

    axis.set_ylabel("")

    figure.tight_layout()

    figure.savefig(
        destination,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(figure)

    return destination