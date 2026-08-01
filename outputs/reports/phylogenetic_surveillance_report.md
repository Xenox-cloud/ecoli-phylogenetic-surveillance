# E. coli Core-SNP Phylogenetic Surveillance Report

## Scope

This report summarizes a reproducible pilot analysis of 10 public *Escherichia coli* RefSeq assemblies. It uses reference-based variant calling, core-genome alignment, pairwise SNP distances, and maximum-likelihood phylogenetic inference.

> This is an independent educational analysis. Genetic relatedness does not establish transmission, outbreak membership, clinical phenotype, or epidemiological linkage.

## Dataset

- Belgium: 6 assemblies
- Colombia: 1 assembly
- USA: 3 assemblies

## Analytical workflow

1. Validate NCBI assembly metadata.
2. Link each accession to exactly one genome FASTA.
3. Compare assemblies with the K-12 MG1655 reference using Snippy.
4. Build the shared alignment using `snippy-core`.
5. Remove the reference and re-extract variable study sites.
6. Calculate pairwise distances using `snp-dists`.
7. Infer a maximum-likelihood tree using IQ-TREE.
8. Generate reproducible tables, figures, and this report.

## Alignment quality

- Reference-coordinate length: 4,641,652 bp
- Study sequences in final SNP alignment: 10
- Study-variable alignment columns: 140,223
- Minimum aligned reference proportion: 85.38%
- Maximum aligned reference proportion: 91.34%
- Interpretation: all assemblies retained substantial shared reference coverage, but differences in aligned proportion show that K-12 does not represent every lineage equally.

## Pairwise SNP distances

- Unique isolate pairs: 45
- Minimum non-zero distance: 7 SNPs
- Median distance: 74,936.0 SNPs
- Maximum distance: 79,898 SNPs

### Closest isolate pairs

| Isolate A | Country A | Isolate B | Country B | SNP distance |
|---|---|---|---|---:|
| `GCF_000597845.1` | Belgium | `GCF_000599645.1` | Belgium | 7 |
| `GCF_000597845.1` | Belgium | `GCF_000599625.1` | Belgium | 10 |
| `GCF_000599625.1` | Belgium | `GCF_000599645.1` | Belgium | 13 |
| `GCF_000599665.1` | Belgium | `GCF_000599685.1` | Belgium | 31 |
| `GCF_000599685.1` | Belgium | `GCF_000599705.1` | Belgium | 34 |
| `GCF_000599665.1` | Belgium | `GCF_000599705.1` | Belgium | 35 |
| `GCF_000801165.1` | USA: California | `GCF_000801185.2` | USA: Montana | 22,844 |
| `GCF_000597845.1` | Belgium | `GCF_000814145.2` | Colombia | 28,717 |
| `GCF_000599645.1` | Belgium | `GCF_000814145.2` | Colombia | 28,722 |
| `GCF_000599625.1` | Belgium | `GCF_000814145.2` | Colombia | 28,725 |

## Phylogenetic inference

- IQ-TREE model selected by BIC: `TVM+F+ASC`
- Branch support: 1,000 ultrafast-bootstrap replicates.
- Additional support: 1,000 SH-aLRT replicates.
- Random seed: `1032026`.
- The tree was inferred from SNP-only data using ascertainment-bias correction.
- The displayed figure is midpoint-rooted for visualization; this does not identify the true evolutionary ancestor.

## Main interpretation

The collection contains multiple genetically distinct lineages. Two internally close Belgian groups were observed: one group with pairwise distances of 7–13 SNPs and another with distances of 31–35 SNPs. Most between-group comparisons were separated by tens of thousands of SNPs.

These close relationships are genomic observations only. Calling them transmission or outbreak clusters would require sampling dates, precise locations, epidemiological links, consistent sequencing protocols, and a justified threshold.

## Limitations

- The dataset contains only ten convenience-selected assemblies.
- Six assemblies originate from Belgium, creating geographic imbalance.
- K-12 is a laboratory reference and may map some lineages less completely.
- The analysis uses assembled genomes rather than original sequencing reads.
- Assemblies were converted into pseudo-reads by Snippy.
- Recombination was not filtered because the pilot spans highly divergent lineages.
- The two close groups contain only three assemblies each.
- Metadata fields are incomplete for some assemblies.
- Midpoint rooting does not establish evolutionary direction.
- SNP distance alone cannot demonstrate epidemiological transmission.

## Recommended next steps

1. Expand each close lineage with systematically selected related assemblies.
2. Assign sequence types or genomic clusters before within-lineage analysis.
3. Run recombination filtering separately within adequately sampled lineages.
4. Add raw-read QC and direct read mapping when FASTQ data are available.
5. Integrate AMR profiles from the companion surveillance project.
6. Add workflow automation, checksums, and software-environment manifests.
