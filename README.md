# E. coli Phylogenetic Surveillance Pipeline

[![Python 3.12](https://img.shields.io/badge/Python-3.12-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![Tests: 18 passed](https://img.shields.io/badge/tests-18%20passed-2EA44F)](#testing)
[![Snippy 4.6.0](https://img.shields.io/badge/Snippy-4.6.0-6F42C1)](https://github.com/tseemann/snippy)
[![IQ-TREE 3.1.3](https://img.shields.io/badge/IQ--TREE-3.1.3-1F6FEB)](https://iqtree.github.io/)

A reproducible core-SNP workflow for exploring genetic relatedness among public *Escherichia coli* genome assemblies.

The project validates NCBI metadata, links accessions to FASTA files, calls variants against K-12 MG1655, builds a shared core alignment, calculates pairwise SNP distances, infers a maximum-likelihood tree, stores linked results in SQLite, and generates figures and a limitation-aware report.

> [!IMPORTANT]
> This is an independent educational analysis. Genetic similarity does not establish transmission, outbreak membership, clinical phenotype, or epidemiological linkage.

## Research question

> What genetic relationships and close genomic groups can be identified among ten public *E. coli* RefSeq assemblies using a reproducible reference-based core-SNP workflow?

## Workflow

```mermaid
flowchart TD
    A["NCBI RefSeq assemblies"] --> B["Metadata and FASTA validation"]
    B --> C["Snippy variant calling"]
    C --> D["snippy-core alignment"]
    D --> E["Study-only variable sites"]
    E --> F["SNP distances"]
    E --> G["IQ-TREE phylogeny"]
    F --> H["SQLite, tables, heatmap"]
    G --> I["Metadata-colored tree"]
    H --> J["Automated report"]
    I --> J
```

The NCBI assembly accession is the primary identity connecting metadata, FASTA, Snippy results, alignment QC, pairwise distances, and tree terminals.

## Key results

| Measure | Result |
|---|---:|
| Study assemblies | 10 |
| Countries | Belgium (6), USA (3), Colombia (1) |
| Reference | K-12 MG1655, `GCF_000005845.2` |
| Reference-coordinate length | 4,641,652 bp |
| Aligned reference proportion | 85.38–91.34% |
| Study-variable alignment sites | 140,223 |
| Unique isolate pairs | 45 |
| Minimum SNP distance | 7 |
| Median SNP distance | 74,936 |
| Maximum SNP distance | 79,898 |
| IQ-TREE model selected by BIC | `TVM+F+ASC` |

Two internally close Belgian groups were detected:

- `GCF_000597845.1`, `GCF_000599625.1`, and `GCF_000599645.1`: 7–13 SNPs apart.
- `GCF_000599665.1`, `GCF_000599685.1`, and `GCF_000599705.1`: 31–35 SNPs apart.

Most between-group comparisons were separated by tens of thousands of SNPs, indicating multiple lineages rather than one genetically uniform population.

## Results preview

### Core-SNP distance heatmap

![Pairwise core-SNP distance heatmap](outputs/figures/core_snp_distance_heatmap.png)

### Maximum-likelihood phylogeny

![Metadata-colored core-SNP phylogenetic tree](outputs/figures/core_snp_phylogenetic_tree.png)

The displayed tree is midpoint-rooted for visualization only. Midpoint rooting does not identify the true ancestor or establish evolutionary direction.

## Implemented features

- NCBI metadata normalization and schema validation
- Strict one-accession-to-one-FASTA manifest validation
- Memory-controlled, restart-safe Snippy batch processing in WSL
- Core alignment construction with `snippy-core`
- Explicit reference removal and study-variable-site re-extraction
- Validated pairwise SNP-distance matrices
- SNP ascertainment-bias correction in IQ-TREE
- 1,000 ultrafast-bootstrap and 1,000 SH-aLRT replicates
- Metadata-colored phylogenetic visualization
- SQLite persistence with foreign keys and check constraints
- Automated report with interpretation boundaries
- Eighteen automated tests

## Technology stack

| Component | Purpose |
|---|---|
| Python 3.12 | Validation, analysis, storage, visualization, reporting |
| Biopython 1.85 | FASTA, alignment, and Newick handling |
| Pandas 2.3.1 | Tabular validation and aggregation |
| SQLite | Linked isolate, QC, and distance records |
| Matplotlib / Seaborn | Headless figures |
| NCBI Datasets 18.34.0 | Public genome acquisition |
| Snippy / snippy-core 4.6.0 | Variant calling and core alignment |
| snp-sites / snp-dists 0.8.2 | Variable sites and SNP distances |
| IQ-TREE 3.1.3 | Maximum-likelihood inference |
| pytest 8.4.1 | Automated testing |
| WSL2 / Ubuntu | Linux bioinformatics environment |

## Repository structure

```text
ecoli-phylogenetic-surveillance/
├── data/
│   ├── raw/                         # NCBI inputs; ignored
│   ├── interim/                     # Snippy/alignment files; ignored
│   └── processed/                   # IQ-TREE/SQLite files; ignored
├── outputs/
│   ├── figures/
│   ├── reports/
│   ├── tables/
│   └── trees/
├── scripts/
│   ├── generate_outputs.py
│   ├── generate_report.py
│   ├── run_pipeline.py
│   ├── run_phylogeny.sh
│   └── run_snippy.sh
├── src/phylogenetic_surveillance/
│   ├── alignment.py
│   ├── database.py
│   ├── distance.py
│   ├── fasta.py
│   ├── metadata.py
│   ├── reporting.py
│   └── tree.py
├── tests/
├── pyproject.toml
└── requirements.txt
```

## Installation

### Windows Python environment

```powershell
git clone https://github.com/Xenox-cloud/ecoli-phylogenetic-surveillance.git
cd ecoli-phylogenetic-surveillance

py -3.12 -m venv venv
.\venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
python -m pip install -e .
python -m pytest
```

### WSL bioinformatics environment

```bash
conda create -n phylogeny \
  -c conda-forge \
  -c bioconda \
  snippy iqtree snp-dists \
  -y

conda activate phylogeny
snippy --version
snippy-core --version
snp-dists -v
iqtree --version
```

## Data requirements

The workflow expects the NCBI Datasets directory layout:

```text
data/raw/ncbi_dataset/data/
└── GCF_.../
    └── ..._genomic.fna
```

Required metadata fields are assembly accession, organism, collection date, geographic location, and isolation source. The pilot reference is `GCF_000005845.2` (*E. coli* K-12 MG1655).

Large NCBI, Snippy, alignment, IQ-TREE, and database files are excluded from Git. Small final tables, figures, reports, and Newick trees are retained as portfolio evidence.

## Running the workflow

### 1. Variant calling in WSL

```bash
reference_path="data/raw/reference/ncbi_dataset/data/GCF_000005845.2/GCF_000005845.2_ASM584v2_genomic.fna"

bash scripts/run_snippy.sh \
  "$reference_path" \
  "data/raw/ncbi_dataset/data" \
  "data/interim/snippy" \
  1 \
  2
```

The conservative one-CPU, 2-GB setting supports the 3.8-GB WSL environment used for the completed run.

### 2. Core alignment, distances, and phylogeny

```bash
bash scripts/run_phylogeny.sh "$reference_path" 1
```

IQ-TREE uses `MFP+ASC`, 1,000 ultrafast-bootstrap replicates, 1,000 SH-aLRT replicates, and seed `1032026`. `+ASC` is required because the final input contains only variable SNP sites.

### 3. Windows analytical pipeline

```powershell
.\venv\Scripts\Activate.ps1
python -m pytest
python .\scripts\run_pipeline.py
```

This validates every accession, creates the SQLite database, writes tables, renders figures, and generates the Markdown report.

## Generated outputs

| Path | Description |
|---|---|
| `outputs/tables/core_snp_distances.tsv` | Complete 10 × 10 distance matrix |
| `outputs/tables/closest_isolate_pairs.csv` | Ten closest unique pairs |
| `outputs/tables/distance_summary.csv` | Minimum, median, maximum |
| `outputs/tables/alignment_quality.csv` | Per-isolate alignment QC |
| `outputs/figures/core_snp_distance_heatmap.png` | Distance heatmap |
| `outputs/figures/core_snp_phylogenetic_tree.png` | Metadata-colored tree |
| `outputs/trees/ecoli_core_snp_unfiltered.treefile` | Maximum-likelihood Newick tree |
| `outputs/trees/ecoli_core_snp_unfiltered.contree` | Consensus tree |
| `outputs/reports/phylogenetic_surveillance_report.md` | Automated report |

## Database design

```mermaid
erDiagram
    ISOLATES ||--|| ALIGNMENT_QUALITY : has
    ISOLATES ||--o{ SNP_DISTANCES : accession_a
    ISOLATES ||--o{ SNP_DISTANCES : accession_b
```

The completed database contains 10 isolate records, 10 alignment-QC records, and 45 unique pairwise distances.

## Testing

```powershell
python -m pytest
```

The 18 tests cover metadata normalization, FASTA resolution, alignment statistics, distance-matrix integrity, closest-pair extraction, heatmap generation, Newick validation, tree plotting, SQLite round trips, and foreign-key enforcement.

## Scientific limitations

- The ten assemblies are a convenience sample, not a representative population.
- Six assemblies originate from Belgium.
- K-12 MG1655 is a laboratory reference and does not represent every lineage equally.
- The project analyzes assemblies rather than original FASTQ reads.
- Snippy converts assemblies into pseudo-reads for mapping.
- The collection spans highly divergent lineages, so global recombination filtering was not applied.
- Each close group contains only three assemblies.
- SNP distance alone cannot demonstrate transmission or outbreak membership.
- Midpoint rooting does not identify the true ancestor.


## Project status

The pilot pipeline is complete, tested, and reproducible across Windows Python and WSL bioinformatics stages.

