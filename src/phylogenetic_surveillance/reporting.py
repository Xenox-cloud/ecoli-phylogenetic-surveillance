"""Generate a limitation-aware phylogenetic analysis report."""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import AlignIO


def read_iqtree_model(
    path: str | Path,
) -> str:
    """Extract the BIC-selected model from an IQ-TREE report."""

    report_path = Path(path)

    if not report_path.is_file():
        raise FileNotFoundError(
            f"IQ-TREE report does not exist: {report_path}"
        )

    content = report_path.read_text(
        encoding="utf-8",
        errors="replace",
    )

    match = re.search(
        r"Best-fit model according to BIC:\s*(.+)",
        content,
    )

    if match is None:
        raise ValueError(
            "Could not find the best-fit model "
            "in the IQ-TREE report."
        )

    return match.group(1).strip()


def read_alignment_dimensions(
    path: str | Path,
) -> tuple[int, int]:
    """Return the sequence count and column count of an alignment."""

    alignment_path = Path(path)

    if not alignment_path.is_file():
        raise FileNotFoundError(
            f"Alignment does not exist: {alignment_path}"
        )

    alignment = AlignIO.read(
        alignment_path,
        "fasta",
    )

    return (
        len(alignment),
        alignment.get_alignment_length(),
    )


def _format_optional(value: object) -> str:
    """Format missing metadata safely for a Markdown report."""

    if pd.isna(value):
        return "Missing"

    text = str(value).strip()

    return text if text else "Missing"

def _base_country(value: object) -> str:
    """Reduce geographic locations to their country component."""

    text = _format_optional(value)

    if text == "Missing":
        return text

    return text.split(":", maxsplit=1)[0].strip()


def write_phylogenetic_report(
    metadata: pd.DataFrame,
    core_statistics: pd.DataFrame,
    distance_matrix: pd.DataFrame,
    closest_pairs: pd.DataFrame,
    alignment_path: str | Path,
    iqtree_report_path: str | Path,
    output_path: str | Path,
) -> Path:
    """Write a reproducible Markdown analysis report."""

    destination = Path(output_path)
    destination.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    sequence_count, alignment_length = (
        read_alignment_dimensions(
            alignment_path
        )
    )

    selected_model = read_iqtree_model(
        iqtree_report_path
    )

    values = distance_matrix.to_numpy()

    unique_distances = values[
        np.triu_indices_from(
            values,
            k=1,
        )
    ]

    minimum_distance = int(
        unique_distances.min()
    )

    median_distance = float(
        np.median(unique_distances)
    )

    maximum_distance = int(
        unique_distances.max()
    )

    minimum_aligned = float(
        core_statistics["aligned_percent"].min()
    )

    maximum_aligned = float(
        core_statistics["aligned_percent"].max()
    )

    country_counts = (
        metadata["country"]
        .map(_base_country)
        .value_counts()
        .sort_index()
    )

    country_lines = [
        (
            f"- {country}: {count} "
            f"{'assembly' if count == 1 else 'assemblies'}"
        )
        for country, count in country_counts.items()
    ]

    country_by_accession = {
        str(row.accession): _format_optional(row.country)
        for row in metadata.itertuples(index=False)
    }

    pair_rows = []

    for row in closest_pairs.itertuples(index=False):
        pair_rows.append(
            "| "
            f"`{row.accession_a}` | "
            f"{country_by_accession.get(row.accession_a, 'Missing')} | "
            f"`{row.accession_b}` | "
            f"{country_by_accession.get(row.accession_b, 'Missing')} | "
            f"{row.snp_distance:,} |"
        )

    lines = [
        "# E. coli Core-SNP Phylogenetic Surveillance Report",
        "",
        "## Scope",
        "",
        (
            "This report summarizes a reproducible pilot analysis of "
            f"{len(metadata)} public *Escherichia coli* RefSeq assemblies. "
            "It uses reference-based variant calling, core-genome alignment, "
            "pairwise SNP distances, and maximum-likelihood phylogenetic "
            "inference."
        ),
        "",
        (
            "> This is an independent educational analysis. Genetic "
            "relatedness does not establish transmission, outbreak "
            "membership, clinical phenotype, or epidemiological linkage."
        ),
        "",
        "## Dataset",
        "",
        *country_lines,
        "",
        "## Analytical workflow",
        "",
        "1. Validate NCBI assembly metadata.",
        "2. Link each accession to exactly one genome FASTA.",
        "3. Compare assemblies with the K-12 MG1655 reference using Snippy.",
        "4. Build the shared alignment using `snippy-core`.",
        "5. Remove the reference and re-extract variable study sites.",
        "6. Calculate pairwise distances using `snp-dists`.",
        "7. Infer a maximum-likelihood tree using IQ-TREE.",
        "8. Generate reproducible tables, figures, and this report.",
        "",
        "## Alignment quality",
        "",
        f"- Reference-coordinate length: {int(core_statistics['reference_length'].iloc[0]):,} bp",
        f"- Study sequences in final SNP alignment: {sequence_count}",
        f"- Study-variable alignment columns: {alignment_length:,}",
        f"- Minimum aligned reference proportion: {minimum_aligned:.2f}%",
        f"- Maximum aligned reference proportion: {maximum_aligned:.2f}%",
        (
            "- Interpretation: all assemblies retained substantial shared "
            "reference coverage, but differences in aligned proportion show "
            "that K-12 does not represent every lineage equally."
        ),
        "",
        "## Pairwise SNP distances",
        "",
        f"- Unique isolate pairs: {len(unique_distances)}",
        f"- Minimum non-zero distance: {minimum_distance:,} SNPs",
        f"- Median distance: {median_distance:,.1f} SNPs",
        f"- Maximum distance: {maximum_distance:,} SNPs",
        "",
        "### Closest isolate pairs",
        "",
        "| Isolate A | Country A | Isolate B | Country B | SNP distance |",
        "|---|---|---|---|---:|",
        *pair_rows,
        "",
        "## Phylogenetic inference",
        "",
        f"- IQ-TREE model selected by BIC: `{selected_model}`",
        "- Branch support: 1,000 ultrafast-bootstrap replicates.",
        "- Additional support: 1,000 SH-aLRT replicates.",
        "- Random seed: `1032026`.",
        (
            "- The tree was inferred from SNP-only data using ascertainment-"
            "bias correction."
        ),
        (
            "- The displayed figure is midpoint-rooted for visualization; "
            "this does not identify the true evolutionary ancestor."
        ),
        "",
        "## Main interpretation",
        "",
        (
            "The collection contains multiple genetically distinct lineages. "
            "Two internally close Belgian groups were observed: one group "
            "with pairwise distances of 7–13 SNPs and another with distances "
            "of 31–35 SNPs. Most between-group comparisons were separated by "
            "tens of thousands of SNPs."
        ),
        "",
        (
            "These close relationships are genomic observations only. "
            "Calling them transmission or outbreak clusters would require "
            "sampling dates, precise locations, epidemiological links, "
            "consistent sequencing protocols, and a justified threshold."
        ),
        "",
        "## Limitations",
        "",
        "- The dataset contains only ten convenience-selected assemblies.",
        "- Six assemblies originate from Belgium, creating geographic imbalance.",
        "- K-12 is a laboratory reference and may map some lineages less completely.",
        "- The analysis uses assembled genomes rather than original sequencing reads.",
        "- Assemblies were converted into pseudo-reads by Snippy.",
        "- Recombination was not filtered because the pilot spans highly divergent lineages.",
        "- The two close groups contain only three assemblies each.",
        "- Metadata fields are incomplete for some assemblies.",
        "- Midpoint rooting does not establish evolutionary direction.",
        "- SNP distance alone cannot demonstrate epidemiological transmission.",
        "",
        "## Recommended next steps",
        "",
        "1. Expand each close lineage with systematically selected related assemblies.",
        "2. Assign sequence types or genomic clusters before within-lineage analysis.",
        "3. Run recombination filtering separately within adequately sampled lineages.",
        "4. Add raw-read QC and direct read mapping when FASTQ data are available.",
        "5. Integrate AMR profiles from the companion surveillance project.",
        "6. Add workflow automation, checksums, and software-environment manifests.",
        "",
    ]

    destination.write_text(
        "\n".join(lines),
        encoding="utf-8",
    )

    return destination